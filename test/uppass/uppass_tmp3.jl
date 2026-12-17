function branchOp_ClaSSE_Ds_v7_FWD_tmp3(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options)
	calc_start_time = Dates.now()
	spawned_nodeIndex = current_nodeIndex
	tmp_threadID = Threads.threadid()
	
	prob_Ds_v7 = DifferentialEquations.ODEProblem(parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD_tmp3, deepcopy(u0), tspan, p_Ds_v7)

	sol_Ds = solve(prob_Ds_v7, solver_options.solver, save_everystep=solver_options.save_everystep, saveat=solver_options.saveat, abstol=solver_options.abstol, reltol=solver_options.reltol)
		
	return(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)
end

parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD_tmp3 = (du,u,p,t) -> begin

  # Possibly varying parameters
  n = p.n
  mu = p.params.mu_vals
	uE = p.sol_Es_v5(t)
	terms = Vector{Float64}(undef, 4)
  @inbounds @simd for i in 1:n  # Really, you are going through ancestral states "j" here, 
  															# as you are moving fwd in time from j to i
		terms .= 0.0

		terms[1], terms[4] = sum_Cijk_rates_Ds_inbounds_simd_FWD_tmp3(p.p_TFs.Cijk_rates_sub_i[i], p.p_TFs.Cjik_rates_sub_j[i], u, uE, p.p_TFs.Ci_sub_j[i], p.p_TFs.Ck_sub_j[i]; term1=terms[1], term4=terms[4])
	
		terms[2], terms[3] = sum_Qij_vals_inbounds_simd_FWD(p.p_TFs.Qij_vals_sub_i[i], p.p_TFs.Qji_vals_sub_j[i], u, p.p_TFs.Qi_sub_j[i]; term2=terms[2], term3=terms[3])
		
		du[i] = -(terms[1] + terms[2] + mu[i])*u[i] + terms[3] + terms[4]
  end
end


function sum_Cijk_rates_Ds_inbounds_simd_FWD_tmp3(Cijk_rates_sub_i, Cjik_rates_sub_j, tmp_u, tmp_uE, Ci_sub_j, Ck_sub_j; term1=Float64(0.0), term4=Float64(0.0))
		""" # Original:
    @inbounds @simd for it=1:length(Cijk_rates_sub_i)
    	term1 += Cijk_rates_sub_i[it]
    	term4 += Cijk_rates_sub_i[it] * (tmp_u[Ck_sub_i[it]] * tmp_uE[Cj_sub_i[it]] + tmp_u[Cj_sub_i[it]] * tmp_uE[Ck_sub_i[it]])
    end
		"""
    @inbounds @simd for it=1:length(Cijk_rates_sub_i)
    	term1 += Cijk_rates_sub_i[it]
    end

		# For a given "j", "it" goes through all the hits
    @inbounds @simd for it=1:length(Cjik_rates_sub_j)
#    	term4 += Cijk_rates_sub_i[it] * (tmp_u[Ck_sub_i[it]] * tmp_uE[Cj_sub_i[it]] + tmp_u[Cj_sub_i[it]] * tmp_uE[Ck_sub_i[it]])
    	#term4 += Cjik_rates_sub_j[it] * (tmp_u[Ci_sub_j[it]] * tmp_uE[Ck_sub_j[it]] + tmp_u[Ck_sub_j[it]] * tmp_uE[Ck_sub_j[it]])
    	# Claude guesses
    	#term4 += Cjik_rates_sub_j[it] * (tmp_u[Ci_sub_j[it]] * tmp_uE[Ck_sub_j[it]])
    	term4 += Cjik_rates_sub_j[it] * (tmp_u[Ci_sub_j[it]] * tmp_uE[Ck_sub_j[it]] + tmp_u[Ck_sub_j[it]] * tmp_uE[Ci_sub_j[it]])
    	# Translation:
    	# (see calling function)    	
      end
    return term1, term4
end;
