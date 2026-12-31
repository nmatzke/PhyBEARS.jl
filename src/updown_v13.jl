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

print("...done.\n")

export iterative_downpass_nonparallel_ClaSSE_v13!,
       branchOp_ClaSSE_Ds_v13,
       branchOp_ClaSSE_Ds_v13_retDs,
       parameterized_ClaSSE_Ds_v13_simd_sums,
       update_total_loss_vec!

"""
Precomputes total diagonal loss rate per state:
    total_loss[i] = mu[i] + psi[i] + sum_j Q[i,j] + sum_{j,k} C[i,j,k]
Called once at the start of `iterative_downpass_nonparallel_ClaSSE_v13!` so
each branch solve has zero setup overhead.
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

    prob_Ds_v13 = DifferentialEquations.ODEProblem(
        parameterized_ClaSSE_Ds_v13_simd_sums, copy(u0), tspan, p_Ds_v7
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
        save_everystep=solver_options.save_everystep,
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
	end # END module TreePassV13
