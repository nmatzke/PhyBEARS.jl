
#######################################################
# Uppass v13
#######################################################

function uppass_ancstates_v13!(res, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=false, min_branchlength=1.0e-6)
	uppass_edgematrix = res.uppass_edgematrix
	
	# Iterate through rows of the edge matrix, like in R
	# Do it in pairs (left branch, then right branch)
	# uppass_edgematrix: column 1 is ancestral node numbers (i.e. rows of trdf)
	#                    column 2 is descendant node numbers (i.e. rows of trdf)

	list_of_tuples = uppass_edgematrix_to_tuples(res.uppass_edgematrix)
	for item in list_of_tuples
		#print(i)
		if (length(item) == 3)
			# Error check: Check the uppass edge matrix; 
			#ancnode1 = uppass_edgematrix[i,1]
			#ancnode2 = uppass_edgematrix[j,1]
			ancnode = item[1]
			Lnode = item[2]
			Rnode = item[3]
		end

		if (length(item) == 2)
			# Error check: Check the uppass edge matrix; 
			ancnode = item[1]
			Lnode = item[2]
			Rnode = -999
		end
		
		# Work up through the nodes, starting from the root
		current_nodeIndex = ancnode
		
	  # use_Cijk_rates_t=false for v13	
		nodeOp_Cmat_uppass_v13!(res, current_nodeIndex, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=use_Cijk_rates_t, min_branchlength=min_branchlength)
	end # END for (i in odds(1:nrow(trdf))

	# Then go through tip nodes
	rownums = (1:Rnrow(trdf))
	tipnodes = rownums[trdf.nodeType .== "tip"]
	for ancnode in tipnodes
		# Work up through the nodes, starting from the root
		current_nodeIndex = ancnode
		current_node_time = trdf.node_age[current_nodeIndex]
		nodeOp_Cmat_uppass_v13!(res, current_nodeIndex, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=use_Cijk_rates_t, min_branchlength=min_branchlength)
	end

end # END function uppass_ancstates_v13!(res, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=false)





function nodeOp_Cmat_uppass_v13!(res, current_nodeIndex, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=false, min_branchlength=1.0e-6)
	p = p_Ds_v7;
	n = numstates = length(res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex])
	tree_height = trdf.node_age[trdf.nodeType .== "root"][1]

	# Is this a root node?
	if (current_nodeIndex == res.root_nodeIndex)
		#uppass_probs_just_below_node = res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex] .+ 0.0
		# Wrong: this incorporates downpass information from both branches above the root; 
		# using information too many times!
		#uppass_probs_just_below_node = res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex] .+ 0.0
		
		uppass_probs_just_below_node = repeat([1/n], n)

		res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .+ 0.0
		res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex] .+ 0.0
	
	# Tip or internal nodes require passing probs up from branch bottom
	else
		# The uppass ancestral state probs will have been previously 
		# calculated at the branch bottom
		# BGB's "relative_probs_of_each_state_at_branch_bottom_below_node_UPPASS"
		# Multiply by saved likelihood at the node to make very small (may avoid scaling issues)
		u0 = probs_at_branch_bottom = res.uppass_probs_at_each_nodeIndex_branchBot[current_nodeIndex] .+ 0.0
		time_start = trdf.node_age[trdf.ancNodeIndex[current_nodeIndex]]
		time_end = trdf.node_age[current_nodeIndex]
		tspan = [time_start, time_end]
		
		# Uses parameterized_ClaSSE_Ds_v13
		# u0 = [8.322405e-13, 0.1129853, 0.677912, 0.2091026]
		(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)= branchOp_ClaSSE_Ds_v13_FWD(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
		
		"""
		u0 = [8.322405e-13, 0.1129853, 0.677912, 0.2091026]
		solver_options.solver
		solver_options.save_everystep = true
		solver_options.saveat = seq(2.0, 3.0, 0.1)
		tspan = (2.0, 3.0)
		(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)= branchOp_ClaSSE_Ds_v7(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
		
		sol_Ds(1.0)
		sol_Ds(2.1)
		sol_Ds(2.0)
		sol_Ds(2.1)
		"""
		
		# These are really conditional probabilities upwards, they don't 
		# have to add up to 1.0, unless normalized
		uppass_probs_just_below_node = sol_Ds.u[length(sol_Ds.u)]
		
		# Correct for any values slipping below 0.0
		TF = uppass_probs_just_below_node .<= 0.0
		if (any(TF))
			# Round to zero
			#uppass_probs_just_below_node[TF] .= 0.0
			# versus add the minimum (may preserve magnitude better)
			uppass_probs_just_below_node .= uppass_probs_just_below_node .- minimum(uppass_probs_just_below_node)
		end
		
		# Normalize to sum to 1.0, *IF* sum is greater than 1
		if (sum(uppass_probs_just_below_node) > 1.0)		
			txt = paste0(["\nCorrection imposed at Node #", current_nodeIndex])
			#print("\n")
			#print(txt)
			#print("\nStarting probs at branch bottom:")
			#print(u0)

			#print("\nuppass_probs_just_below_node, pre-correction:")
			#print(uppass_probs_just_below_node)

			uppass_probs_just_below_node .= uppass_probs_just_below_node ./ sum(uppass_probs_just_below_node)

			#print("\nuppass_probs_just_below_node, post-correction:")
			#print(uppass_probs_just_below_node)
			#print("\n")
		end
	end # END if (current_nodeIndex == res.root_nodeIndex)
			# END uppass from branch below
	
	# Combine info through node; pass the probabilities up to the branch bottoms
	# Check if its a tip node
	if (trdf.nodeType[current_nodeIndex] == "tip")
		res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .+ 0.0
		res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .* res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
		res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] = res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] ./ sum(res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex])

	# INTERNAL NODES (not root)
	elseif ((trdf.nodeType[current_nodeIndex] == "intern") || (trdf.nodeType[current_nodeIndex] == "root") )
		# (Ignore direct ancestors for now)
		res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .+ 0.0

		# For a root node, the branchBot uppass and ancestral estimates are undefined
		# (you have no data below the root node)
		if (trdf.nodeType[current_nodeIndex] == "root")
			res.uppass_probs_at_each_nodeIndex_branchBot[current_nodeIndex] .= repeat([NaN], n)
			res.anc_estimates_at_each_nodeIndex_branchBot[current_nodeIndex] .= repeat([NaN], n)
		end
		
		# The root node does NOT need to be multiplied; this would produce anc_estimates.^2
		if (trdf.nodeType[current_nodeIndex] != "root")
			res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .* res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
		end # END if (trdf.nodeType[current_nodeIndex] != "root")
		
		res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] = res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] ./ sum(res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex])
		
		# Get uppass probs for Left and Right daughter branches
		node_above_Left_corner = trdf.leftNodeIndex[current_nodeIndex]  # it doesn't seem to matter which, it all propagates through
		node_above_Right_corner = trdf.rightNodeIndex[current_nodeIndex]	# it doesn't seem to matter which, it all propagates through
		brlen_above_Left_corner = trdf.brlen[node_above_Left_corner]
		brlen_above_Right_corner = trdf.brlen[node_above_Right_corner]
		
		TF1 = ((brlen_above_Left_corner >= 0.0) && (brlen_above_Left_corner <= min_branchlength))
		TF2 = ((brlen_above_Right_corner >= 0.0) && (brlen_above_Right_corner <= min_branchlength))
		hookTF = (TF1 + TF2) > 0
		
		# If it's a tip node on a super-short branch, treat as a direct ancestor, 
		# rather than going through the nodeOp_Cmat_get_condprobs(), just
		# calculate the uppass probabilities directly
		if (hookTF == true)
			Ldownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]
			Rdownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Right_corner]
			
			uppass_lprobs = repeat([0.0], n)
			uppass_rprobs = repeat([0.0], n)
			for statei in 1:n
				# Calculating uppass probs for the branch-bottom of the hook, 
				# and the branch bottom of the other branch
				# ...so just...
				# multiply by the downpass likelihoods from the non-target branch (brings in that info)
				uppass_lprobs[statei] = uppass_probs_just_below_node[statei] * Rdownpass_likes[statei]
				uppass_rprobs[statei] = uppass_probs_just_below_node[statei] * Ldownpass_likes[statei]
			end
			uppass_lprobs = uppass_lprobs ./ sum(uppass_lprobs)
			uppass_rprobs = uppass_rprobs ./ sum(uppass_rprobs)
			res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner] .= uppass_lprobs
			res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Right_corner] .= uppass_rprobs
	
		else # hookTF == true
			# LEFT NODE UPPASS
			# Calculate the post-cladogenesis uppass probabilities for the Left node
			ctable = make_ctable_single_events(prtCp(p))
			Ldownpass_likes = collect(repeat([1.0], n))
			Rdownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Right_corner]
			relprob_each_split_scenario = nodeOp_Cmat_get_condprobs(uppass_probs_just_below_node, Ldownpass_likes, Rdownpass_likes, p_Ds_v7; use_Cijk_rates_t=use_Cijk_rates_t) # use_Cijk_rates_t=false for v5


			uppass_lprobs = repeat([0.0], n)
			uppass_rprobs = repeat([0.0], n)
			for statei in 1:n
				uppass_lprobs[statei] = sum(relprob_each_split_scenario[ctable.j .== statei])
				#uppass_rprobs[statei] = sum(relprob_each_split_scenario[ctable.k .== statei]) # discarded, non-target corner
			end

			uppass_lprobs = uppass_lprobs ./ sum(uppass_lprobs)
			#uppass_rprobs = uppass_rprobs ./ sum(uppass_rprobs) # discarded, non-target corner
		
			res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner] .= uppass_lprobs

		
			# RIGHT NODE UPPASS
			# Calculate the post-cladogenesis uppass probabilities for the Left node
			Rdownpass_likes = collect(repeat([1.0], n))
			Ldownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]
			relprob_each_split_scenario = nodeOp_Cmat_get_condprobs(uppass_probs_just_below_node, Ldownpass_likes, Rdownpass_likes, p_Ds_v7; use_Cijk_rates_t=use_Cijk_rates_t) # use_Cijk_rates_t=false for v5

			uppass_lprobs = repeat([0.0], n)
			uppass_rprobs = repeat([0.0], n)
			for statei in 1:n
				#uppass_lprobs[statei] = sum(relprob_each_split_scenario[ctable.j .== statei]) # discarded, non-target corner
				uppass_rprobs[statei] = sum(relprob_each_split_scenario[ctable.k .== statei])
			end

			#uppass_lprobs = uppass_lprobs ./ sum(uppass_lprobs) # discarded, non-target corner
			uppass_rprobs = uppass_rprobs ./ sum(uppass_rprobs)
			res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Right_corner] .= uppass_rprobs
		end # END if (hookTF == true)
		
		# Get ancestral range estimates for Left and Right daughter branches
		# Combine uppass and downpass at this corner
		res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] .= res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner] .* res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]
		# Normalize
		res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] .= res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] ./ sum(res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner])

		# Combine uppass and downpass at this corner
		res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Right_corner] .= res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Right_corner] .* res.normlikes_at_each_nodeIndex_branchBot[node_above_Right_corner]
		# Normalize
		res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Right_corner] .= res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Right_corner] ./ sum(res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Right_corner])
	
	# res.uppass_probs_at_each_nodeIndex_branchBot[R_order]
	elseif (trdf.nodeType[current_nodeIndex] == "direct")
		# Get uppass probs for Left and Right daughter branches
		node_above_Left_corner = trdf.leftNodeIndex[current_nodeIndex]  # it doesn't seem to matter which, it all propagates through

		res.uppass_probs_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .+ 0.0
		res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] .= uppass_probs_just_below_node .* res.normlikes_at_each_nodeIndex_branchTop[current_nodeIndex]
		res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] = res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex] ./ sum(res.anc_estimates_at_each_nodeIndex_branchTop[current_nodeIndex])

		# If it's LITERALLY A DIRECT NODE (no side branch), just pass up the likelihoods
		# leftNodeIndex is the one that is used
		Ldownpass_likes = res.normlikes_at_each_nodeIndex_branchBot[node_above_Left_corner]
		uppass_lprobs = repeat([0.0], n)
		for statei in 1:n
			uppass_lprobs[statei] = uppass_probs_just_below_node[statei] # * Rdownpass_likes[statei] # No other branch feeding in
		end
		uppass_lprobs = uppass_lprobs ./ sum(uppass_lprobs)
		res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] .= Ldownpass_likes .* res.uppass_probs_at_each_nodeIndex_branchBot[node_above_Left_corner]
		res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] .= res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner] ./ sum(res.anc_estimates_at_each_nodeIndex_branchBot[node_above_Left_corner])
				
	end # END elseif internal / direct nodes
end # END nodeOp_Cmat_uppass_v13!(res, current_nodeIndex, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=false)



# Calculate Ds UP a branch
#
# Modifies branchOp to do Ds calculation down a branch
#
# This function can read from res, but writing to res is VERY BAD as 
# it created conflicts apparently when there were more @spawns than cores
# Do all the writing to res in the while() loop
function branchOp_ClaSSE_Ds_v13_FWD(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options)
	calc_start_time = Dates.now()
	spawned_nodeIndex = current_nodeIndex
	tmp_threadID = Threads.threadid()
	
	# Example slow operation
	#y = countloop(num_iterations, current_nodeIndex)
# 	print("\n")
# 	print("branchOp_ClaSSE_Ds_v5: d: ")
# 	print(p_Ds_v5.params.Qij_vals[1])
# 	print("branchOp_ClaSSE_Ds_v5: e: ")
# 	print(p_Ds_v5.params.Qij_vals[length(p_Ds_v5.params.Qij_vals)])
# 	print("\n")
	
#	prob_Ds_v7 = DifferentialEquations.ODEProblem(parameterized_ClaSSE_Ds_v7_simd_sums_FWD, deepcopy(u0), tspan, p_Ds_v7)
#	prob_Ds_v7 = DifferentialEquations.ODEProblem(calcDs_4states2D, deepcopy(u0), tspan, p_Ds_v7)
	prob_Ds_v13 = DifferentialEquations.ODEProblem(parameterized_ClaSSE_Ds_v13_simd_sums_2D_FWD, deepcopy(u0), tspan, p_Ds_v7)

	#sol_Ds = solve(prob_Ds_v7, solver_options.solver, dense=false, save_start=false, save_end=true, save_everystep=false, abstol=solver_options.abstol, reltol=solver_options.reltol)
	
	sol_Ds = solve(prob_Ds_v13, solver_options.solver, save_everystep=solver_options.save_everystep, saveat=solver_options.saveat, abstol=solver_options.abstol, reltol=solver_options.reltol)
	
	
	# Error catch seems to slow it down!!
	"""
	try
		sol_Ds = solve(prob_Ds_v5, solver_options.solver, save_everystep=solver_options.save_everystep, abstol=solver_options.abstol, reltol=solver_options.reltol)
	catch e
		txt = paste0(["\nError in branchOp_ClaSSE_Ds_v5(): solve(prob_Ds_v5, ", SubString(string(solver_options.solver), 1:15), "..., save_everystep=", string(solver_options.save_everystep), ", abstol=", string(solver_options.abstol), ", reltol=", string(solver_options.reltol), "): this error may indicate an impossible parameter combination (e.g. all rates are 0.0). Returning 1e-15 for all Ds."])
		print(txt)
		# Return a fake sol_Ds function
		nan_val = 1e-15
		function sol_Ds_tmp(t, tmp_n)
			res = collect(repeat([nan_val], tmp_n))
		end
		sol_Ds = t -> sol_Ds_tmp(t, length(u0)) # returns a array of nan_val, regardless of time t input
	end
	"""
# 	print(sol_Ds[length(sol_Ds)])
# 	print("\n")
	
	#nodeData_at_top = res.likes_at_each_nodeIndex_branchTop[current_nodeIndex]
	#nodeData_at_bottom = nodeData_at_top / 2.0
	#nodeData_at_bottom = sol_Ds.u
	
	return(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time)
end


parameterized_ClaSSE_Ds_v13_simd_sums_2D_FWD = (du,u,p,t) -> begin

  # Possibly varying parameters
  n = p.n
  mu = p.params.mu_vals
	uE = p.sol_Es_v5(t)
	terms = Vector{Float64}(undef, 4)
  @inbounds @simd for i in 1:n  # Really, you are going through ancestral states "j" here, 
  															# as you are moving fwd in time from j to i
		terms .= 0.0

		terms[1], terms[4] = sum_Cijk_rates_Ds_inbounds_simd_FWD_v13(p.p_TFs.Cijk_rates_sub_i[i], p.p_TFs.Cjik_rates_sub_j[i], u, uE, p.p_TFs.Ci_sub_j[i], p.p_TFs.Ck_sub_j[i]; term1=terms[1], term4=terms[4])
	
		terms[2], terms[3] = sum_Qij_vals_inbounds_simd_FWD_v13(p.p_TFs.Qij_vals_sub_i[i], p.p_TFs.Qji_vals_sub_j[i], u, p.p_TFs.Qi_sub_j[i]; term2=terms[2], term3=terms[3])
		
		du[i] = -(terms[1] + terms[2] + mu[i])*u[i] + terms[3] + terms[4]
  end
end



# THIS ONE IS DIFFERENT, as i->j and j->i can have different probabilities
function sum_Qij_vals_inbounds_simd_FWD_v13(Qij_vals_sub_i, Qji_vals_sub_j, tmp_u, Qi_sub_j; term2=Float64(0.0), term3=Float64(0.0))
		""" # Original
    @inbounds @simd for it=1:length(Qij_vals_sub_i)
    	term2 += Qij_vals_sub_i[it]
    	term3 += Qij_vals_sub_i[it] * tmp_u[Qj_sub_i[it]]
    end
		"""
		# These should sum to the same: Qij_vals_sub_i, Qji_vals_sub_j, across all i or j
#    @inbounds @simd for it=1:length(Qij_vals_sub_i)
#    	term2 += Qij_vals_sub_i[it]
#    end

    @inbounds @simd for it=1:length(Qij_vals_sub_i)
	    term2 += Qij_vals_sub_i[it]
    end

    @inbounds @simd for it=1:length(Qji_vals_sub_j)
    	term3 += Qji_vals_sub_j[it] * tmp_u[Qi_sub_j[it]] # Different on uppass; Freyman paper
    end

    return term2, term3
end;




# THIS ONE IS DIFFERENT, as Cjik starts from j, leads to i and k
# XXX old: THIS ONE IS THE SAME FORMULA, JUST ADD IN "j" instead of "i" as the thing to iterate over
# (even putting in i 
function sum_Cijk_rates_Ds_inbounds_simd_FWD_v13(Cijk_rates_sub_i, Cjik_rates_sub_j, tmp_u, tmp_uE, Ci_sub_j, Ck_sub_j; term1=Float64(0.0), term4=Float64(0.0))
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
    	term4 += Cjik_rates_sub_j[it] * (tmp_u[Ci_sub_j[it]] * tmp_uE[Ck_sub_j[it]] + tmp_u[Ck_sub_j[it]] * tmp_uE[Ck_sub_j[it]])
    end
    return term1, term4
end;


