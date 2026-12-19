# 2026-12-19_SUMMARY: THIS SEEMS TO HAVE THE CORRECT VERSION

function branchOp_ClaSSE_Ds_v7_FWD_tmp5(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options)
	calc_start_time = Dates.now()
	spawned_nodeIndex = current_nodeIndex
	tmp_threadID = Threads.threadid()
	
	prob_Ds_v7 = DifferentialEquations.ODEProblem(parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD_tmp5, deepcopy(u0), tspan, p_Ds_v7)

	sol_Ds = solve(prob_Ds_v7, solver_options.solver, save_everystep=solver_options.save_everystep, saveat=solver_options.saveat, abstol=solver_options.abstol, reltol=solver_options.reltol)
		
	return(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)
end



parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD_tmp5 = (du,u,p,t) -> begin

  # Possibly varying parameters
  n = p.n
  mu = p.params.mu_vals
  psi = p.params.psi_vals

	uE = p.sol_Es_v5(t)
	terms = p.terms
	terms .= 0.0
	
	# Update terms1_vec, terms4_vec, each has length n states
	# Single flat pass over the 65,253 Cijk rows
	calc_Cijk_terms_FWD_tmp5!(p, u, uE)
	term1_vec = p.p_TFs.term1_vec
	term4_vec = p.p_TFs.term4_vec

# 2. Single flat pass over the sparse Qij table
	term2_vec = zeros(p.n)
	term3_vec = zeros(p.n)
  calc_Qij_terms_FWD_tmp5!(
        term2_vec, term3_vec,
        p.p_indices.Qarray_ivals,
        p.p_indices.Qarray_jvals,
        p.params.Qij_vals,
        u
    )	

    # 3. Pure contiguous vector update (now 100% safe and fast with @inbounds @simd)
    @inbounds @simd for i in 1:n
    	# We need the minus in the front, as our uppass timesteps are 
    	# negative
      du[i] = -(-(term1_vec[i] + term2_vec[i] + mu[i] + psi[i]) * u[i] + term3_vec[i] + term4_vec[i])
    end
end


# Single flat pass over the 65,253 Cijk rows
# (called by parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD)
function calc_Cijk_terms_FWD_tmp5!(p, u, uE)
	p.p_TFs.term1_vec .= 0.0
	p.p_TFs.term4_vec .= 0.0
	term1_vec = p.p_TFs.term1_vec
	term4_vec = p.p_TFs.term4_vec
	@inbounds for Crow in eachindex(p.params.Cijk_vals)
		i = p.p_indices.Carray_ivals[Crow]
		j = p.p_indices.Carray_jvals[Crow]
		k = p.p_indices.Carray_kvals[Crow]
		# rate = p.params.Cijk_vals[Crow]
		
		# Outgoing cladogenetic loss rate for state i
		term1_vec[i] += p.params.Cijk_vals[Crow]
		
		# Incoming cladogenetic flux into daughter states j and k
		#r_ui = rate * u[i]
		p.p_TFs.r_ui[1] = p.params.Cijk_vals[Crow] * u[i]
		term4_vec[j] += p.p_TFs.r_ui[1] * uE[k]
		term4_vec[k] += p.p_TFs.r_ui[1] * uE[j]
	end
	return nothing
end


function calc_Qij_terms_FWD_tmp5!(
    term2_vec::Vector{Float64},
    term3_vec::Vector{Float64},
    Qivals::Vector{Int64},
    Qjvals::Vector{Int64},
    Qrates::Vector{Float64},
    u::Vector{Float64}
)
    fill!(term2_vec, 0.0)
    fill!(term3_vec, 0.0)

    @inbounds for r in eachindex(Qrates)
        i = Qivals[r]
        j = Qjvals[r]
        q = Qrates[r]

        # Outgoing anagenetic loss rate from state i
        term2_vec[i] += q

        # Incoming anagenetic flux from i -> j
        term3_vec[j] += q * u[i]
    end
    return nothing
end

 