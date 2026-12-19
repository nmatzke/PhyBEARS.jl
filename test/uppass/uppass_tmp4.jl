function branchOp_ClaSSE_Ds_v7_FWD_tmp4(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options)
	calc_start_time = Dates.now()
	spawned_nodeIndex = current_nodeIndex
	tmp_threadID = Threads.threadid()
	
	prob_Ds_v7 = DifferentialEquations.ODEProblem(parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD_tmp4, deepcopy(u0), tspan, p_Ds_v7)

	sol_Ds = solve(prob_Ds_v7, solver_options.solver, save_everystep=solver_options.save_everystep, saveat=solver_options.saveat, abstol=solver_options.abstol, reltol=solver_options.reltol)
		
	return(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)
end



parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD_tmp4 = (du,u,p,t) -> begin

  # Possibly varying parameters
  n = p.n
  mu = p.params.mu_vals
  psi = p.params.psi_vals

	uE = p.sol_Es_v5(t)
	terms = p.terms
	terms .= 0.0
	
	# Update terms1_vec, terms4_vec, each has length n states
	# Single flat pass over the 65,253 Cijk rows
	calc_Cijk_terms_FWD_tmp4!(p, u, uE)
	term1_vec = p.p_TFs.term1_vec
	term4_vec = p.p_TFs.term4_vec
	
	# THEN go through the nstates states once to update du
  @inbounds for i in 1:n  # Really, you are going through ancestral states "j" here, 
  															# as you are moving fwd in time from j to i
		terms .= 0.0
		terms[2], terms[3] = sum_Qij_vals_inbounds_simd_FWD(p.p_TFs.Qij_vals_sub_i[i], p.p_TFs.Qji_vals_sub_j[i], u, p.p_TFs.Qi_sub_j[i]; term2=terms[2], term3=terms[3])
		
		du[i] = -(term1_vec[i] + terms[2] + mu[i] + psi[i])*u[i] + terms[3] + term4_vec[i]
  end
end


# Single flat pass over the 65,253 Cijk rows
# (called by parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD)
function calc_Cijk_terms_FWD_tmp4!(p, u, uE)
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
 