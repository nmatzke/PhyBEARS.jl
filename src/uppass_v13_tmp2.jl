#######################################################
# Uppass v13 - Flat Loops & BranchODEParamsV13
#######################################################

"""
Forward-in-time (uppass) flat-loop ODE right-hand side parameterized by node age `t`.
Because `t` decreases from ancestral age (`time_start`, e.g. 15.0 Ma) to descendant age
(`time_end`, e.g. 10.0 Ma), `dt < 0`, so `du/dt` has the opposite sign of `du/d(forward_time)`:
  - Diagonal loss: du[i] = +total_loss[i] * u[i]
  - Anagenetic transition i -> j: du[j] -= Q[i,j] * u[i]
  - Cladogenetic split i -> (j, k) with sibling k extinct: du[j] -= C[i,j,k] * u[i] * E(t)[k]
"""
function parameterized_ClaSSE_Ds_v13_simd_sums_FWD!(
    du::Vector{T}, u::Vector{T}, bp::BranchODEParamsV13{T, S}, t::T
		) where {T, S}
    # 1. Interpolate extinction probabilities E(t) at node age t directly in-place (0 allocations)
    uE = bp.uE_buffs[Threads.threadid()]
    bp.sol_Es(uE, t)

    # 2. Initialize du with diagonal loss (+total_loss because dt < 0 as age decreases)
    total_loss = bp.total_loss
    @inbounds @simd for i in eachindex(du, u, total_loss)
        du[i] = total_loss[i] * u[i]
    end

    # 3. Flat anagenetic forward loop: transition i -> j subtracts Q_ij * u[i] from du[j]
    Q_i = bp.Q_i
    Q_j = bp.Q_j
    Q_rates = bp.Q_rates
    @inbounds for idx in eachindex(Q_rates)
        du[Q_j[idx]] -= Q_rates[idx] * u[Q_i[idx]]
    end

    # 4. Flat cladogenetic forward loop: split i -> (j, k) with k extinct subtracts C_ijk * u[i] * E[k] from du[j]
    C_i = bp.C_i
    C_j = bp.C_j
    C_k = bp.C_k
    C_rates = bp.C_rates
    @inbounds for idx in eachindex(C_i)
        du[C_j[idx]] -= C_rates[idx] * u[C_i[idx]] * uE[C_k[idx]]
    end

    return nothing
end

"""
Integrates uppass state probabilities along a branch from ancestral age `tspan[1]`
to descendant age `tspan[2]` using `BranchODEParamsV13`.
"""
function branchOp_ClaSSE_Ds_v13_FWD(
    current_nodeIndex::Int,
    res;
    u0::Vector{Float64},
    tspan::Tuple{Float64, Float64},
    bp::BranchODEParamsV13,
    solver_options=solver_options
)
    calc_start_time = Dates.now()
    spawned_nodeIndex = current_nodeIndex
    tmp_threadID = Threads.threadid()

    prob_Ds_v13 = DifferentialEquations.ODEProblem(
        parameterized_ClaSSE_Ds_v13_simd_sums_FWD!, copy(u0), tspan, bp
    )

    sol_Ds = solve(
        prob_Ds_v13, solver_options.solver,
        save_everystep=solver_options.save_everystep,
        saveat=solver_options.saveat,
        abstol=solver_options.abstol,
        reltol=solver_options.reltol
    )

    return (tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)
end

function uppass_ancstates_v13!(res, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=false, min_branchlength=1.0e-6)
    # Build concretely typed parameter struct & ctable ONCE before traversing the tree
    bp = build_BranchODEParamsV13(p_Ds_v7)
    ctable = make_ctable_single_events(prtCp(p_Ds_v7))

    list_of_tuples = uppass_edgematrix_to_tuples(res.uppass_edgematrix)
    for item in list_of_tuples
        ancnode = item[1]
        nodeOp_Cmat_uppass_v13!(
            res, ancnode, trdf, p_Ds_v7, solver_options;
            bp=bp, ctable=ctable,
            use_Cijk_rates_t=use_Cijk_rates_t,
            min_branchlength=min_branchlength
        )
    end

    # Then go through tip nodes
    rownums = (1:Rnrow(trdf))
    tipnodes = rownums[trdf.nodeType .== "tip"]
    for ancnode in tipnodes
        nodeOp_Cmat_uppass_v13!(
            res, ancnode, trdf, p_Ds_v7, solver_options;
            bp=bp, ctable=ctable,
            use_Cijk_rates_t=use_Cijk_rates_t,
            min_branchlength=min_branchlength
        )
    end
end

function nodeOp_Cmat_uppass_v13!(
    res, current_nodeIndex, trdf, p_Ds_v7, solver_options;
    bp::BranchODEParamsV13=build_BranchODEParamsV13(p_Ds_v7),
    ctable=make_ctable_single_events(prtCp(p_Ds_v7)),
    use_Cijk_rates_t=false,
    min_branchlength=1.0e-6)
    n = length(res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex])

    # Is this a root node?
    if (current_nodeIndex == res.root_nodeIndex)
        uppass_probs_just_below_node = fill(1.0 / n, n)
        res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node
        res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]

    # Tip or internal nodes require passing probs up from branch bottom
    else
        u0 = res.uppass_probs_at_each_nodeIndex_branchBot[current_nodeIndex]
        time_start = trdf.node_age[trdf.ancNodeIndex[current_nodeIndex]] # Older age (e.g., 15.0)
        time_end   = trdf.node_age[current_nodeIndex]                    # Younger age (e.g., 10.0)
        tspan = (time_start, time_end)                                   # Immutable Tuple

        (tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v13_FWD(
            current_nodeIndex, res; u0=u0, tspan=tspan, bp=bp, solver_options=solver_options
        )

        uppass_probs_just_below_node = copy(sol_Ds.u[end])

        # Correct for any values slipping below 0.0
        if any(<=(0.0), uppass_probs_just_below_node)
            uppass_probs_just_below_node .-= minimum(uppass_probs_just_below_node)
        end

        # Normalize to sum to 1.0 if sum exceeds 1.0
        s = sum(uppass_probs_just_below_node)
        if s > 1.0
            uppass_probs_just_below_node ./= s
        end
    end

    # Combine info through node; pass probabilities up to daughter branch bottoms
    if (trdf.nodeType[current_nodeIndex] == "tip")
        res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node
        res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .* res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
        res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] ./= sum(res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex])

    elseif ((trdf.nodeType[current_nodeIndex] == "intern") || (trdf.nodeType[current_nodeIndex] == "root"))
        res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node

        if (trdf.nodeType[current_nodeIndex] == "root")
            res.uppass_probs_at_each_nodeIndex_branchBot[current_nodeIndex] .= NaN
            res.anc_estimates_at_each_nodeIndex_branchBot[current_nodeIndex] .= NaN
        else
            res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .* res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
        end

        res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] ./= sum(res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex])

        node_above_Left_corner  = trdf.leftNodeIndex[current_nodeIndex]
        node_above_Right_corner = trdf.rightNodeIndex[current_nodeIndex]
        brlen_above_Left_corner  = trdf.brlen[node_above_Left_corner]
        brlen_above_Right_corner = trdf.brlen[node_above_Right_corner]

        TF1 = ((brlen_above_Left_corner >= 0.0) && (brlen_above_Left_corner <= min_branchlength))
        TF2 = ((brlen_above_Right_corner >= 0.0) && (brlen_above_Right_corner <= min_branchlength))
        hookTF = (TF1 + TF2) > 0

        if hookTF
            Ldownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]
            Rdownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Right_corner]

            uppass_lprobs = uppass_probs_just_below_node .* Rdownpass_likes
            uppass_rprobs = uppass_probs_just_below_node .* Ldownpass_likes
            uppass_lprobs ./= sum(uppass_lprobs)
            uppass_rprobs ./= sum(uppass_rprobs)

            res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner]  .= uppass_lprobs
            res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Right_corner] .= uppass_rprobs
        else
            # LEFT NODE UPPASS
            Ldownpass_likes = ones(Float64, n)
            Rdownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Right_corner]
            relprob_each_split_scenario = nodeOp_Cmat_get_condprobs(
                uppass_probs_just_below_node, Ldownpass_likes, Rdownpass_likes, p_Ds_v7;
                use_Cijk_rates_t=use_Cijk_rates_t
            )

            uppass_lprobs = zeros(Float64, n)
            for statei in 1:n
                uppass_lprobs[statei] = sum(relprob_each_split_scenario[ctable.j .== statei])
            end
            uppass_lprobs ./= sum(uppass_lprobs)
            res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner] .= uppass_lprobs

            # RIGHT NODE UPPASS
            Rdownpass_likes = ones(Float64, n)
            Ldownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]
            relprob_each_split_scenario = nodeOp_Cmat_get_condprobs(
                uppass_probs_just_below_node, Ldownpass_likes, Rdownpass_likes, p_Ds_v7;
                use_Cijk_rates_t=use_Cijk_rates_t
            )

            uppass_rprobs = zeros(Float64, n)
            for statei in 1:n
                uppass_rprobs[statei] = sum(relprob_each_split_scenario[ctable.k .== statei])
            end
            uppass_rprobs ./= sum(uppass_rprobs)
            res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Right_corner] .= uppass_rprobs
        end

        res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] .= res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner] .* res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]

				res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] ./= sum(res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner])
				res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Right_corner] .= res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Right_corner] .* res.normlikes_at_each_nodeIndex_branchBot[node_above_Right_corner]
				res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Right_corner] ./= sum(res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Right_corner])
			elseif (trdf.nodeType[current_nodeIndex] == "direct")
				node_above_Left_corner = trdf.leftNodeIndex[current_nodeIndex]
				res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node
				res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .* res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
				res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] ./= sum(res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex])
				
				# Note: Also store uppass_probs at branchBot of the descendant edge above the direct node
				uppass_lprobs = uppass_probs_just_below_node ./ sum(uppass_probs_just_below_node)
				res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner] .= uppass_lprobs
				Ldownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]
				res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] .= Ldownpass_likes .* res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner]
				res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] ./= sum(res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner])
			end
		end