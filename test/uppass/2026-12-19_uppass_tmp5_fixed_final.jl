parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD = (du,u,p,t) -> begin

  # Possibly varying parameters
  n = p.n
  mu = p.params.mu_vals
  psi = p.params.psi_vals

	uE = p.sol_Es_v5(t)
	terms = p.terms
	terms .= 0.0
	
	# Update terms1_vec, terms4_vec, each has length n states
	# Single flat pass over the 65,253 Cijk rows
	calc_Cijk_terms_FWD!(p, u, uE)
	term1_vec = p.p_TFs.term1_vec
	term4_vec = p.p_TFs.term4_vec
	
	# THEN go through the nstates states once to update du
  @inbounds for i in 1:n  # Really, you are going through ancestral states "j" here, 
  															# as you are moving fwd in time from j to i
		terms .= 0.0
		terms[2], terms[3] = sum_Qij_vals_inbounds_simd_FWD(p.p_TFs.Qij_vals_sub_i[i], p.p_TFs.Qji_vals_sub_j[i], u, p.p_TFs.Qi_sub_j[i]; term2=terms[2], term3=terms[3])
		
		du[i] = -(term1_vec[1] + terms[2] + mu[i] + psi[i])*u[i] + terms[3] + term4_vec[4]
  end
end

# 1385 nodeOp_Cmat_uppass_v7
#	tspan = [time_start, time_end]
	#time_start = tree_height - trdf.node_age[trdf.ancNodeIndex[current_nodeIndex]]
	#time_end = tree_height - trdf.node_age[current_nodeIndex]
#	time_start = trdf.node_age[trdf.ancNodeIndex[current_nodeIndex]]
#	time_end = trdf.node_age[current_nodeIndex]
#	tspan = [time_start, time_end]

		

function calc_Qij_terms_FWD!(p, u)
    # Declaring variables
    #term2_vec::Vector{Float64},
    #term3_vec::Vector{Float64},
    #Qivals::Vector{Int64},
    #Qjvals::Vector{Int64},
    #Qrates::Vector{Float64},
    #u::Vector{Float64}
    
    Q_ivals = p.p_indices.Qarray_ivals
    Q_jvals = p.p_indices.Qarray_jvals
    Q_rates = p.params.Qij_vals
    # zero out the terms
    fill!(p.p_TFs.term2_vec, 0.0)
    fill!(p.p_TFs.term3_vec, 0.0)
		
		# Don't simd
    @inbounds for Qrow in eachindex(Qrates)
        i = Q_ivals[Qrow]
        j = Q_jvals[Qrow]
        q = Q_rates[Qrow]

        # Outgoing anagenetic loss rate from state i
        p.p_TFs.term2_vec[i] += q

        # Incoming anagenetic flux from i -> j
        p.p_TFs.term3_vec[j] += q * u[i]
    end
    return nothing
end



# Single flat pass over the 65,253 Cijk rows
# (called by parameterized_ClaSSE_Ds_v7_simd_sums_2D_FWD)
function calc_Cijk_terms_FWD!(p, u, uE)
	# zero out the terms
	fill!(p.p_TFs.term1_vec, 0.0)
	fill!(p.p_TFs.term4_vec, 0.0)
	@inbounds for Crow in eachindex(p.params.Cijk_rates)
		j = p.p_indices.Carray_jvals[Crow]
		k = p.p_indices.Carray_kvals[Crow]
		# rate = p.params.Cijk_vals[Crow]
		
		# Outgoing cladogenetic loss rate for state i
		p.p_TFs.term1_vec[i] += p.params.Cijk_rates[Crow]
		
		# Incoming cladogenetic flux into daughter states j and k
		#r_ui = rate * u[i]
		p.p_TFs.r_ui[1] = p.params.Cijk_rates[Crow] * u[i]
		p.p_TFs.term4_vec[j] += p.p_TFs.r_ui[1] * uE[k]
		p.p_TFs.term4_vec[k] += p.p_TFs.r_ui[1] * uE[j]
	end
	return nothing
end
 