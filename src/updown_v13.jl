#######################################################
# downpass algorithms, v13 - flat arrays
# with Google AI recommendations
#######################################################

module TreePassV13
__precompile__(false)

print("PhyBEARS: loading TreePassV13.jl dependencies...")

using PhyloBits.PNtypes
using PhyloBits.TrUtils
using PhyloBits.TreeTable
using PhyBEARS.SSEs
using PhyBEARS.TimeDep
using PhyBEARS.TreePass # PERHAPS: get_nonrootnodes_trdf, nodeOp_singleton!, 
# nodeOp_ClaSSE_v6!, count_nodes_finished, get_num_speciation_nodesTips,
# get_num_tips_from_speciation, bd_liks_trdf, construct_SolverOpt
using Hwloc
using Distributed
using DataFrames
using PhyloBits
using Dates
using Base.Threads
using Random
using DifferentialEquations
using LSODA
using Sundials
using LinearAlgebra
using SpecialFunctions
using Base.Threads

print("...done.\n")

export iterative_downpass_nonparallel_ClaSSE_v13!,
			 iterative_downpass_nonparallel_ClaSSE_v13B!,
       branchOp_ClaSSE_Ds_v13, branchOp_ClaSSE_Ds_v13B,
       branchOp_ClaSSE_Ds_v13_retDs,
       parameterized_ClaSSE_Ds_v13_simd_sums,
       parameterized_ClaSSE_Ds_v13B_simd_sums,
       BranchODEParamsV13, build_BranchODEParamsV13, 
       update_total_loss_vec!, update_total_loss_vec_vB



# Concretely typed parameter struct passed directly to ODEProblem.
# T: Numeric element type (Float64)
# S: Concrete type of p_Ds_v7.sol_Es_v5 (avoids abstract-type runtime dispatch)
struct BranchODEParamsV13{T, S}
    total_loss::Vector{T}       # Precomputed diagonal loss: mu_i + psi_i + sum_j Q_ij + sum_jk C_ijk
    Q_i::Vector{Int}            # Direct reference to p_Ds_v7.p_indices.Qarray_ivals
    Q_j::Vector{Int}            # Direct reference to p_Ds_v7.p_indices.Qarray_jvals
    Q_rates::Vector{T}          # Direct reference to p_Ds_v7.params.Qij_vals
    C_i::Vector{Int}            # Direct reference to p_Ds_v7.p_indices.Carray_ivals
    C_j::Vector{Int}            # Direct reference to p_Ds_v7.p_indices.Carray_jvals
    C_k::Vector{Int}            # Direct reference to p_Ds_v7.p_indices.Carray_kvals
    C_rates::Vector{T}          # Direct reference to p_Ds_v7.params.Cijk_vals
    mu::Vector{T}               # Direct reference to p_Ds_v7.params.mu_vals
    psi::Vector{T}              # Direct reference to p_Ds_v7.params.psi_vals
    sol_Es::S                   # Concretely typed extinction interpolator (sol_Es_v5)
    uE_buffs::Vector{Vector{T}} # Thread-safe buffers: one per thread (length = Threads.maxthreadid())
end

"""
Construct `BranchODEParamsV13` from `p_Ds_v7`.
Because all vectors are stored by reference, updating `p_Ds_v7.params` in-place
automatically updates `bp`—just call `update_total_loss_vec!(bp)` before each downpass.
"""
function build_BranchODEParamsV13(p_Ds_v7)
    n = p_Ds_v7.n
    T = eltype(p_Ds_v7.params.Qij_vals)

    total_loss = hasproperty(p_Ds_v7.p_TFs, :total_loss_vec) ?
        p_Ds_v7.p_TFs.total_loss_vec : zeros(T, n)

    uE_buffs = [zeros(T, n) for _ in 1:Threads.maxthreadid()]

    bp = BranchODEParamsV13(
        total_loss,
        p_Ds_v7.p_indices.Qarray_ivals,
        p_Ds_v7.p_indices.Qarray_jvals,
        p_Ds_v7.params.Qij_vals,
        p_Ds_v7.p_indices.Carray_ivals,
        p_Ds_v7.p_indices.Carray_jvals,
        p_Ds_v7.p_indices.Carray_kvals,
        p_Ds_v7.params.Cijk_vals,
        p_Ds_v7.params.mu_vals,
        p_Ds_v7.params.psi_vals,
        p_Ds_v7.sol_Es_v5,
        uE_buffs
    )
    update_total_loss_vec_vB!(bp)
    return bp
end

# Zero-allocation update of diagonal loss vector from bp's referenced rate arrays
function update_total_loss_vec_vB!(bp::BranchODEParamsV13{T, S}) where {T, S}
    total_loss = bp.total_loss
    mu = bp.mu
    psi = bp.psi
    @inbounds @simd for i in eachindex(total_loss, mu, psi)
        total_loss[i] = mu[i] + psi[i]
    end

    Q_i = bp.Q_i
    Q_rates = bp.Q_rates
    @inbounds for idx in eachindex(Q_i, Q_rates)
        total_loss[Q_i[idx]] += Q_rates[idx]
    end

    C_i = bp.C_i
    C_rates = bp.C_rates
    @inbounds for idx in eachindex(C_i, C_rates)
        total_loss[C_i[idx]] += C_rates[idx]
    end

    return total_loss
end





"""
Precomputes total diagonal loss rate per state:
    total_loss[i] = mu[i] + psi[i] + sum_j Q[i,j] + sum_{j,k} C[i,j,k]
Called once at the start of `iterative_downpass_nonparallel_ClaSSE_v13!` so
each branch solve has zero setup overhead.

# To re-source() with Revise:
include(expanduser("~/GitHub/PhyBEARS.jl/src/updown_v13.jl"))
"""
function update_total_loss_vec!(total_loss_vec::Vector{Float64}, p)
    mu = p.params.mu_vals
    psi = p.params.psi_vals
    @inbounds @simd for i in eachindex(total_loss_vec, mu, psi)
        total_loss_vec[i] = mu[i] + psi[i]
    end

    Q_i = p.p_indices.Qarray_ivals
    Q_rates = p.params.Qij_vals
    @inbounds for idx in eachindex(Q_i, Q_rates)
        total_loss_vec[Q_i[idx]] += Q_rates[idx]
    end

    C_i = p.p_indices.Carray_ivals
    C_rates = p.params.Cijk_vals
    @inbounds for idx in eachindex(C_i, C_rates)
        total_loss_vec[C_i[idx]] += C_rates[idx]
    end

    return total_loss_vec
end



function parameterized_ClaSSE_Ds_v13_simd_sumsB!(
    du::Vector{T}, u::Vector{T}, bp::BranchODEParamsV13{T, S}, t::T
) where {T, S}
    # 1. Thread-safe, in-place interpolation of E(t) (0 allocations)
    uE = bp.uE_buffs[Threads.threadid()]
    bp.sol_Es(uE, t)

    # 2. Initialize du with precomputed diagonal loss
    total_loss = bp.total_loss
    @inbounds @simd for i in eachindex(du, u, total_loss)
        du[i] = -total_loss[i] * u[i]
    end

    # 3. Flat anagenetic loop
    Q_i = bp.Q_i
    Q_j = bp.Q_j
    Q_rates = bp.Q_rates
    @inbounds for idx in eachindex(Q_rates)
        du[Q_i[idx]] += Q_rates[idx] * u[Q_j[idx]]
    end

    # 4. Flat cladogenetic loop
    C_i = bp.C_i
    C_j = bp.C_j
    C_k = bp.C_k
    C_rates = bp.C_rates
    @inbounds for idx in eachindex(C_i)
        du[C_i[idx]] += C_rates[idx] * u[C_j[idx]] * uE[C_k[idx]]
    end

    return nothing
end


parameterized_ClaSSE_Ds_v13_simd_sums = (du, u, p, t) -> begin
    # 1. Fill pre-allocated uE_buff directly in-place (zero allocation)
    p.sol_Es_v5(p.p_TFs.uE_buff, t)
    uE = p.p_TFs.uE_buff

    # 2. Initialize du with precomputed diagonal loss: du[i] = -total_loss[i] * u[i]
    total_loss_vec = p.p_TFs.total_loss_vec
    @inbounds @simd for i in eachindex(du, u, total_loss_vec)
        du[i] = -total_loss_vec[i] * u[i]
    end

    # 3. Flat anagenetic loop (sorted by i -> du[i] stays in CPU register)
    Q_ivals = p.p_indices.Qarray_ivals
    Q_jvals = p.p_indices.Qarray_jvals
    Q_rates = p.params.Qij_vals
    @inbounds for idx in eachindex(Q_rates)
        du[Q_ivals[idx]] += Q_rates[idx] * u[Q_jvals[idx]]
    end

    # 4. Flat cladogenetic loop (sorted by i -> du[i] stays in CPU register)
    C_i = p.p_indices.Carray_ivals
    C_j = p.p_indices.Carray_jvals
    C_k = p.p_indices.Carray_kvals
    C_rates = p.params.Cijk_vals
    @inbounds for idx in eachindex(C_i)
        du[C_i[idx]] += C_rates[idx] * u[C_j[idx]] * uE[C_k[idx]]
    end

    return nothing
end # END parameterized_ClaSSE_Ds_v13_simd_sums

function branchOp_ClaSSE_Ds_v13_retDs(u0, tspan, p_Ds_v7, solver_options)
    calc_start_time = Dates.now()
    tmp_threadID = Hwloc.getinfo()[:Core]
		u0_buff = p_Ds_v7.p_TFs.u0_buff
		copyto!(u0_buff, u0) # speedup, allegedly
    prob_Ds_v13 = DifferentialEquations.ODEProblem(
        parameterized_ClaSSE_Ds_v13_simd_sums, u0_buff, tspan, p_Ds_v7
    )
    sol_Ds = solve(
        prob_Ds_v13, solver_options.solver,
        dense=false, save_start=false, save_end=true,
        save_everystep=solver_options.save_everystep,
        abstol=solver_options.abstol, reltol=solver_options.reltol
    )

    Ds = sol_Ds[end]
    return (tmp_threadID, Ds, calc_start_time)
end





# Calculate Ds down a branch - no-heap version
function branchOp_ClaSSE_Ds_v13B(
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
        parameterized_ClaSSE_Ds_v13_simd_sumsB!, copy(u0), tspan, bp
    )

    sol_Ds = solve(
        prob_Ds_v13, solver_options.solver,
        dense=false, save_start=false, save_end=true,
        save_everystep=solver_options.save_everystep,
        abstol=solver_options.abstol, reltol=solver_options.reltol
    )

    return (tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)
end

# Calculate Ds down a branch
function branchOp_ClaSSE_Ds_v13(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options)
    calc_start_time = Dates.now()
    spawned_nodeIndex = current_nodeIndex
    tmp_threadID = Threads.threadid()

    # copy(u0) prevents ODEProblem from mutating res.normlikes_at_each_nodeIndex_branchTop;
    # tspan is an immutable Tuple so no copy is needed.
    prob_Ds_v13 = DifferentialEquations.ODEProblem(
        parameterized_ClaSSE_Ds_v13_simd_sums, copy(u0), tspan, p_Ds_v7
    )

    sol_Ds = solve(
        prob_Ds_v13, solver_options.solver,
        save_everystep=false,
        save_start=false,
        dense=false,
        saveat=solver_options.saveat,
        abstol=solver_options.abstol,
        reltol=solver_options.reltol
    )

    return (tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)
end

"""
Iterate through the "res" object to complete the downpass using flat-loop v13 ODE RHS.
Non-parallel version.
"""
function iterative_downpass_nonparallel_ClaSSE_v13!(
    res; trdf, p_Ds_v7, solver_options=construct_SolverOpt(),
    max_iterations=10^10, return_lnLs=false, include_null_range=true, printlevel=0
)
    diagnostics = collect(repeat([Dates.now()], 3))
    diagnostics[1] = Dates.now()

    # Ensure p_TFs has total_loss_vec and uE_buff initialized and updated for current rates
    if !hasproperty(p_Ds_v7.p_TFs, :total_loss_vec)
        error("p_Ds_v7.p_TFs must contain `total_loss_vec::Vector{Float64}` of length p_Ds_v7.n")
    end
    if !hasproperty(p_Ds_v7.p_TFs, :uE_buff)
        error("p_Ds_v7.p_TFs must contain `uE_buff::Vector{Float64}` of length p_Ds_v7.n")
    end
    update_total_loss_vec!(p_Ds_v7.p_TFs.total_loss_vec, p_Ds_v7)

    # Re-set the node states for new downpass
    TF = trdf[:, :nodeType] .== "tip"
    res.node_state[TF] .= "ready_for_branchOp"
    res.node_state[TF .== false] .= "not_ready"
    res.node_Lparent_state[TF] .= "NA"
    res.node_Lparent_state[TF .== false] .= "not_ready"
    res.node_Rparent_state[TF] .= "NA"
    res.node_Rparent_state[TF .== false] .= "not_ready"

    tasks = Any[]
    tasks_fetched_TF = Bool[]
    are_we_done = false

    iteration_number = 0
    while (are_we_done == false)
        iteration_number = iteration_number + 1

        indexes_ready = findall(res.node_state .== "ready_for_branchOp")
        for current_nodeIndex in indexes_ready
            res.node_state[current_nodeIndex] = "calculating_branchOp"
            if current_nodeIndex == res.root_nodeIndex
                res.node_state[current_nodeIndex] = "not_ready"
                break
            end

            u0 = res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
            brlen = trdf[current_nodeIndex, :brlen]
            age_branchtop = trdf[current_nodeIndex, :node_age]
            age_branchbot = age_branchtop + brlen
            tspan = (age_branchtop, age_branchbot)

            res.calc_spawn_start[current_nodeIndex] = Dates.now()
            tmp_results = branchOp_ClaSSE_Ds_v13(
                current_nodeIndex, res; u0=u0, tspan=tspan,
                p_Ds_v7=p_Ds_v7, solver_options=solver_options
            )
            push!(tasks, tmp_results)
            push!(tasks_fetched_TF, false)
        end # END for current_nodeIndex in indexes_ready

        # Fetch completed branch operations and update node states
        num_tasks = length(tasks)
        for i in 1:num_tasks
            if (tasks_fetched_TF[i] == false)
                calc_end_time = Dates.now()
                (tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = tasks[i]

                nodeData_at_bottom = sol_Ds.u[end] .* res.fixNodesMult_at_each_nodeIndex_branchBot[spawned_nodeIndex]

                # Guard against slight numerical negatives
                TF = nodeData_at_bottom .< 0.0
                if any(TF)
                    nodeData_at_bottom[TF] .= 1e-15
                end

                res.calc_start_time[spawned_nodeIndex] = calc_start_time
                res.calc_end_time[spawned_nodeIndex] = calc_end_time
                res.calc_duration[spawned_nodeIndex] = (calc_end_time - calc_start_time).value / 1000.0
                tasks_fetched_TF[i] = true
                res.thread_for_each_branchOp[spawned_nodeIndex] = tmp_threadID

                sum_nodeData_at_bottom = sum(nodeData_at_bottom)
                res.likes_at_each_nodeIndex_branchBot[spawned_nodeIndex] = copy(nodeData_at_bottom)
                res.normlikes_at_each_nodeIndex_branchBot[spawned_nodeIndex] = nodeData_at_bottom ./ sum_nodeData_at_bottom
                res.lq_at_branchBot[spawned_nodeIndex] = log(sum_nodeData_at_bottom)
                res.like_at_branchBot[spawned_nodeIndex] = sum_nodeData_at_bottom

                # Update ancestor node readiness
                uppass_edgematrix = res.uppass_edgematrix
                TF = uppass_edgematrix[:, 2] .== spawned_nodeIndex
                parent_nodeIndex = uppass_edgematrix[TF, 1][1]
                edge_rows_TF = uppass_edgematrix[:, 1] .== parent_nodeIndex

                if (sum(edge_rows_TF) > 3)
                    error("STOP error in: iterative_downpass_nonparallel_ClaSSE_v13!() - node has more than 2 edges")
                end

                if (sum(edge_rows_TF) == 2)
                    left_nodeIndex = uppass_edgematrix[edge_rows_TF, 2][1]
                    right_nodeIndex = uppass_edgematrix[edge_rows_TF, 2][2]
                    if (spawned_nodeIndex == left_nodeIndex)
                        res.node_Lparent_state[parent_nodeIndex] = "ready"
                    end
                    if (spawned_nodeIndex == right_nodeIndex)
                        res.node_Rparent_state[parent_nodeIndex] = "ready"
                    end
                end

                if (sum(edge_rows_TF) == 1)
                    res.node_Lparent_state[parent_nodeIndex] = "ready"
                end

                res.node_state[spawned_nodeIndex] = "done"
            end
        end # END for i in 1:num_tasks

        # Process ready singleton (direct-ancestor) nodes
        TF1 = res.node_state .== "not_ready"
        TF2 = res.node_Lparent_state .== "ready"
        TF3 = trdf.nodeType .== "direct"
				TF = (TF1 .+ TF2 .+ TF3) .== 3
				res.node_state[TF] .= "ready_for_nodeOp"
				indexes_ready = findall(res.node_state .== "ready_for_nodeOp")
				
				for current_nodeIndex in indexes_ready
					res = nodeOp_singleton!(current_nodeIndex, res, p_Ds_v5=p_Ds_v7)
				end
				
				# Process ready bifurcating internal nodes
				TF1 = res.node_state .== "not_ready"
				TF2 = res.node_Lparent_state .== "ready"
				TF3 = res.node_Rparent_state .== "ready"
				TF = (TF1 .+ TF2 .+ TF3) .== 3
				res.node_state[TF] .= "ready_for_nodeOp"
				indexes_ready = findall(res.node_state .== "ready_for_nodeOp")
				
				for current_nodeIndex in indexes_ready
					res = nodeOp_ClaSSE_v6!(current_nodeIndex, res, trdf, p_Ds_v5=p_Ds_v7)
				end
				are_we_done = count_nodes_finished(res.node_state) >= res.numNodes
				
				if (iteration_number >= max_iterations)
					error("Error in iterative_downpass_nonparallel_ClaSSE_v13!(): iteration_number $(iteration_number) exceeded max_iterations.")
				end
				
				are_we_done && break
			end # END while
			
			diagnostics[2] = Dates.now()
			diagnostics[3] = diagnostics[2] - diagnostics[1]
			total_calctime_in_sec = (diagnostics[2] - diagnostics[1]).value / 1000
			res.calctime_iterations[1] = total_calctime_in_sec
			res.calctime_iterations[2] = iteration_number / 1.0

			Julia_sum_lq_old = sum(res.lq_at_branchBot[1:(length(res.lq_at_branchBot)-1)])
			nonroot_nodes = get_nonrootnodes_trdf(trdf)
			sum_likes_internal_branch_tops = sum(log.(sum.(res.likes_at_each_nodeIndex_branchTop))[nonroot_nodes])
			Julia_sum_lq = Julia_sum_lq_old + sum_likes_internal_branch_tops
			d_root_orig = res.likes_at_each_nodeIndex_branchTop[end]
			root_stateprobs = d_root_orig / sum(d_root_orig)
			rootstates_lnL = log(sum(root_stateprobs .* d_root_orig))
			Julia_total_lnLs1 = Julia_sum_lq + rootstates_lnL
			
			ttl_tree_length = sum(trdf.brlen[trdf.brlen .> 0.0])
			num_speciation_nodesTips = get_num_speciation_nodesTips(trdf)
			num_tips_from_speciation = get_num_tips_from_speciation(trdf)
			yuleBirthRate = (num_speciation_nodesTips - num_tips_from_speciation - 1) / ttl_tree_length
			yuleDeathRate = 0.0
			bd = bd_liks_trdf(trdf, yuleBirthRate, yuleDeathRate)
			bd_lnL_noTopo = bd.lnl_numBirths + bd.lnl_Births_above_root + bd.lnl_numtips_wOneMinusDeathRate + bd.lnl_branching_times
			bgb_lnL = Julia_sum_lq + log(sum(d_root_orig)) + log(1 / yuleBirthRate) - bd_lnL_noTopo

			if return_lnLs == true
				return (total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL)
			else
				return (total_calctime_in_sec, iteration_number)
			end
		end # END iterative_downpass_nonparallel_ClaSSE_v13!







"""
Iterate through the "res" object to complete the downpass using flat-loop v13 ODE RHS.
Non-parallel version.
"""
function iterative_downpass_nonparallel_ClaSSE_v13B!(
    res; trdf, p_Ds_v7, solver_options=construct_SolverOpt(),
    max_iterations=10^10, return_lnLs=false, include_null_range=true, printlevel=0
)
    diagnostics = collect(repeat([Dates.now()], 3))
    diagnostics[1] = Dates.now()

		# Inside iterative_downpass_nonparallel_ClaSSE_v13!:
		bp = build_BranchODEParamsV13(p_Ds_v7) # Automatically calls update_total_loss_vec!(bp)


    # Ensure p_TFs has total_loss_vec and uE_buff initialized and updated for current rates
    if !hasproperty(p_Ds_v7.p_TFs, :total_loss_vec)
        error("p_Ds_v7.p_TFs must contain `total_loss_vec::Vector{Float64}` of length p_Ds_v7.n")
    end
    if !hasproperty(p_Ds_v7.p_TFs, :uE_buff)
        error("p_Ds_v7.p_TFs must contain `uE_buff::Vector{Float64}` of length p_Ds_v7.n")
    end
    update_total_loss_vec!(p_Ds_v7.p_TFs.total_loss_vec, p_Ds_v7)

    # Re-set the node states for new downpass
    TF = trdf[:, :nodeType] .== "tip"
    res.node_state[TF] .= "ready_for_branchOp"
    res.node_state[TF .== false] .= "not_ready"
    res.node_Lparent_state[TF] .= "NA"
    res.node_Lparent_state[TF .== false] .= "not_ready"
    res.node_Rparent_state[TF] .= "NA"
    res.node_Rparent_state[TF .== false] .= "not_ready"

    tasks = Any[]
    tasks_fetched_TF = Bool[]
    are_we_done = false

    iteration_number = 0
    while (are_we_done == false)
        iteration_number = iteration_number + 1

        indexes_ready = findall(res.node_state .== "ready_for_branchOp")
        for current_nodeIndex in indexes_ready
            res.node_state[current_nodeIndex] = "calculating_branchOp"
            if current_nodeIndex == res.root_nodeIndex
                res.node_state[current_nodeIndex] = "not_ready"
                break
            end

            u0 = res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
            brlen = trdf[current_nodeIndex, :brlen]
            age_branchtop = trdf[current_nodeIndex, :node_age]
            age_branchbot = age_branchtop + brlen
            tspan = (age_branchtop, age_branchbot)

            res.calc_spawn_start[current_nodeIndex] = Dates.now()
            #tmp_results = branchOp_ClaSSE_Ds_v13B(
            #    current_nodeIndex, res; u0=u0, tspan=tspan,
            #    p_Ds_v7=p_Ds_v7, solver_options=solver_options
            #)
            tmp_results = branchOp_ClaSSE_Ds_v13B(current_nodeIndex, res; u0=u0, tspan=tspan, bp=bp, solver_options=solver_options)
            push!(tasks, tmp_results)
            push!(tasks_fetched_TF, false)
        end # END for current_nodeIndex in indexes_ready

        # Fetch completed branch operations and update node states
        num_tasks = length(tasks)
        for i in 1:num_tasks
            if (tasks_fetched_TF[i] == false)
                calc_end_time = Dates.now()
                (tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = tasks[i]

                nodeData_at_bottom = sol_Ds.u[end] .* res.fixNodesMult_at_each_nodeIndex_branchBot[spawned_nodeIndex]

                # Guard against slight numerical negatives
                TF = nodeData_at_bottom .< 0.0
                if any(TF)
                    nodeData_at_bottom[TF] .= 1e-15
                end

                res.calc_start_time[spawned_nodeIndex] = calc_start_time
                res.calc_end_time[spawned_nodeIndex] = calc_end_time
                res.calc_duration[spawned_nodeIndex] = (calc_end_time - calc_start_time).value / 1000.0
                tasks_fetched_TF[i] = true
                res.thread_for_each_branchOp[spawned_nodeIndex] = tmp_threadID

                sum_nodeData_at_bottom = sum(nodeData_at_bottom)
                res.likes_at_each_nodeIndex_branchBot[spawned_nodeIndex] = copy(nodeData_at_bottom)
                res.normlikes_at_each_nodeIndex_branchBot[spawned_nodeIndex] = nodeData_at_bottom ./ sum_nodeData_at_bottom
                res.lq_at_branchBot[spawned_nodeIndex] = log(sum_nodeData_at_bottom)
                res.like_at_branchBot[spawned_nodeIndex] = sum_nodeData_at_bottom

                # Update ancestor node readiness
                uppass_edgematrix = res.uppass_edgematrix
                TF = uppass_edgematrix[:, 2] .== spawned_nodeIndex
                parent_nodeIndex = uppass_edgematrix[TF, 1][1]
                edge_rows_TF = uppass_edgematrix[:, 1] .== parent_nodeIndex

                if (sum(edge_rows_TF) > 3)
                    error("STOP error in: iterative_downpass_nonparallel_ClaSSE_v13!() - node has more than 2 edges")
                end

                if (sum(edge_rows_TF) == 2)
                    left_nodeIndex = uppass_edgematrix[edge_rows_TF, 2][1]
                    right_nodeIndex = uppass_edgematrix[edge_rows_TF, 2][2]
                    if (spawned_nodeIndex == left_nodeIndex)
                        res.node_Lparent_state[parent_nodeIndex] = "ready"
                    end
                    if (spawned_nodeIndex == right_nodeIndex)
                        res.node_Rparent_state[parent_nodeIndex] = "ready"
                    end
                end

                if (sum(edge_rows_TF) == 1)
                    res.node_Lparent_state[parent_nodeIndex] = "ready"
                end

                res.node_state[spawned_nodeIndex] = "done"
            end
        end # END for i in 1:num_tasks

        # Process ready singleton (direct-ancestor) nodes
        TF1 = res.node_state .== "not_ready"
        TF2 = res.node_Lparent_state .== "ready"
        TF3 = trdf.nodeType .== "direct"
				TF = (TF1 .+ TF2 .+ TF3) .== 3
				res.node_state[TF] .= "ready_for_nodeOp"
				indexes_ready = findall(res.node_state .== "ready_for_nodeOp")
				
				for current_nodeIndex in indexes_ready
					res = nodeOp_singleton!(current_nodeIndex, res, p_Ds_v5=p_Ds_v7)
				end
				
				# Process ready bifurcating internal nodes
				TF1 = res.node_state .== "not_ready"
				TF2 = res.node_Lparent_state .== "ready"
				TF3 = res.node_Rparent_state .== "ready"
				TF = (TF1 .+ TF2 .+ TF3) .== 3
				res.node_state[TF] .= "ready_for_nodeOp"
				indexes_ready = findall(res.node_state .== "ready_for_nodeOp")
				
				for current_nodeIndex in indexes_ready
					res = nodeOp_ClaSSE_v6!(current_nodeIndex, res, trdf, p_Ds_v5=p_Ds_v7)
				end
				are_we_done = count_nodes_finished(res.node_state) >= res.numNodes
				
				if (iteration_number >= max_iterations)
					error("Error in iterative_downpass_nonparallel_ClaSSE_v13!(): iteration_number $(iteration_number) exceeded max_iterations.")
				end
				
				are_we_done && break
			end # END while
			
			diagnostics[2] = Dates.now()
			diagnostics[3] = diagnostics[2] - diagnostics[1]
			total_calctime_in_sec = (diagnostics[2] - diagnostics[1]).value / 1000
			res.calctime_iterations[1] = total_calctime_in_sec
			res.calctime_iterations[2] = iteration_number / 1.0

			Julia_sum_lq_old = sum(res.lq_at_branchBot[1:(length(res.lq_at_branchBot)-1)])
			nonroot_nodes = get_nonrootnodes_trdf(trdf)
			sum_likes_internal_branch_tops = sum(log.(sum.(res.likes_at_each_nodeIndex_branchTop))[nonroot_nodes])
			Julia_sum_lq = Julia_sum_lq_old + sum_likes_internal_branch_tops
			d_root_orig = res.likes_at_each_nodeIndex_branchTop[end]
			root_stateprobs = d_root_orig / sum(d_root_orig)
			rootstates_lnL = log(sum(root_stateprobs .* d_root_orig))
			Julia_total_lnLs1 = Julia_sum_lq + rootstates_lnL
			
			ttl_tree_length = sum(trdf.brlen[trdf.brlen .> 0.0])
			num_speciation_nodesTips = get_num_speciation_nodesTips(trdf)
			num_tips_from_speciation = get_num_tips_from_speciation(trdf)
			yuleBirthRate = (num_speciation_nodesTips - num_tips_from_speciation - 1) / ttl_tree_length
			yuleDeathRate = 0.0
			bd = bd_liks_trdf(trdf, yuleBirthRate, yuleDeathRate)
			bd_lnL_noTopo = bd.lnl_numBirths + bd.lnl_Births_above_root + bd.lnl_numtips_wOneMinusDeathRate + bd.lnl_branching_times
			bgb_lnL = Julia_sum_lq + log(sum(d_root_orig)) + log(1 / yuleBirthRate) - bd_lnL_noTopo

			if return_lnLs == true
				return (total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL)
			else
				return (total_calctime_in_sec, iteration_number)
			end
		end # END iterative_downpass_nonparallel_ClaSSE_v13B!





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
        du[Q_j[idx]] -= Q_rates[idx] * u[Q_i[idx]] # NOTE minus-equals (time flowing bkwd)
    end

    # 4. Flat cladogenetic forward loop: split i -> (j, k) with k extinct subtracts C_ijk * u[i] * E[k] from du[j]
    C_i = bp.C_i
    C_j = bp.C_j
    C_k = bp.C_k
    C_rates = bp.C_rates
    @inbounds for idx in eachindex(C_i)
        du[C_j[idx]] -= C_rates[idx] * u[C_i[idx]] * uE[C_k[idx]] # NOTE minus-equals (time flowing bkwd)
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



	end # END module TreePassV13






