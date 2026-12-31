#######################################################
# Likelihood calculations: input tree, tipdata, model,
#                          get likelihood back
#######################################################

module ModelLikes
__precompile__(false)  # will cause using / import to load it directly into the 
                       # current process and skip the precompile and caching. 
                       # This also thereby prevents the module from being 
                       # imported by any other precompiled module.
                       # https://docs.julialang.org/en/v1/manual/modules/

print("PhyBEARS: loading ModelLikes dependencies...")
#using BenchmarkTools # for @time
using InvertedIndices # for Not
using LSODA           # for lsoda()
using Sundials        # for CVODE_BDF(linear_solver=:GMRES)
using DifferentialEquations
using Base.Threads  # <-- this is good for @spawn, Distributed.@spawn is BAD, it produces Futures that have to be scheduled etc]
using Random					# for MersenneTwister()
using Dates						# for e.g. DateTime, Dates.now()
using Threads					# for Threads.maxthreadid()
using PhyloBits
using PhyloBits.TrUtils # for flat2() (similar to unlist), LETTERS, isnan2, and 
                        # pair_of_indices_to_single_index_column_first()
using PhyloBits.PNtypes
#using Plots						# for plot
using DataFrames          # for DataFrame()
using PhyBEARS.MaxentInterp # for discrete_maxent_distrib_of_smaller_daughter_ranges
using PhyBEARS.StateSpace	# for states_list_to_txt()
using PhyloBits.TreeTable
using PhyBEARS.TreePass
using PhyBEARS.SSEs
using PhyBEARS.Parsers		# Parsers to read e.g. geography file
using PhyBEARS.MaxentInterp # for relative_probabilities_of_vicariants(), etc.
using PhyBEARS.Optimizers		# for p_Ds_v5_updater_v1!()



print("...done.\n")

# (1) List all function names here:
export setup_MuSSE_biogeo, get_bmo_rows, workprecision, setup_DEC_SSE2, setup_DEC_SSE, calclike_DEC_SSE, setup_DEC_Cmat2_OLD

#######################################################
# Temporary file to store functions under development
#
# Start with:
# 
# Setup:

"""
cd("/GitHub/PhyBEARS.jl/notes/")
include("tst2.jl")
"""
#######################################################

"""
# Set up a DEC-like model for numareas areas
# (numstates = (2^numareas)-1
# Will calculate Es over 120% of root depth.

include("/GitHub/PhyBEARS.jl/notes/ModelLikes.jl")
import .ModelLikes
inputs = ModelLikes.setup_MuSSE_biogeo()
prtQi(inputs)
prtCi(inputs)


"""

function setup_MuSSE_biogeo(numstates=2, tr=readTopology("((chimp:1,human:1):1,gorilla:2);"); root_age_mult=1.5, in_params=NaN, area_names=LETTERS(1:numstates))
	#numareas=2
	#tr=readTopology("((chimp:1,human:1):1,gorilla:2);")
	tree_height = get_tree_height(tr)
	areas_list = collect(1:numstates)
	total_numareas = length(areas_list)
	numareas = length(areas_list)
	
	type_string = string(typeof(in_params))
	if (startswith(type_string, "NamedTuple") == false) && (PhyloBits.TrUtils.isnan2(in_params) == true)
		in_params = (birthRate=0.2, deathRate=0.0, d_val=0.0, e_val=0.0, a_val=0.0, j_val=0.0)
	end
	
	states_list = collect(1:numstates)
	n = length(states_list)
 	max_extinction_rate = 100.0
	# Make a list of text labels for the ranges
	txt_states_list = states_list_to_txt(states_list, area_names)	
	
	# These are hard-coded for MuSSE / BiSSE
	max_range_size = 1
	include_null_range=false
	root_age_mult - 1.5


	# Minimum step size for interpolation
	# (We will eventually run the interpolators at all node dates; but probably we 
	#  should have a minimum step size as well, especially for long branches etc.
	min_stepsize = 1.0


	res = construct_Res(tr, n)
	rootnodenum = tr.root
	trdf = prt(tr; rootnodenum=rootnodenum)
	tipnodes = trdf[!,1][trdf[!,10].=="tip"]
	
	birthRate = in_params.birthRate
	deathRate = in_params.deathRate
	
	d_val = in_params.d_val
	e_val = in_params.e_val
	a_val = in_params.a_val
	j_val = in_params.j_val
	
	dmat=reshape(repeat([1.0], (length(areas_list)^2)), (length(areas_list),length(areas_list)))
	amat=reshape(repeat([1.0], (length(areas_list)^2)), (length(areas_list),length(areas_list)))
	elist = repeat([1.0], length(areas_list))
	
	# Set up a pure-"a" Qmat
	# (a = anagenetic range-switching between single areas)
	Qmat = setup_DEC_DEmat(areas_list, states_list, dmat, elist, amat; allowed_event_types=["a"])
	Qarray_event_types = Qmat.Qarray_event_types
	Qarray_ivals = Qmat.Qarray_ivals
	Qarray_jvals = Qmat.Qarray_jvals
	Qij_vals = Qmat.Qij_vals
	Qij_vals_t = Qmat.Qij_vals_t
	
	# Update Qij parameters, manually
	dTF = Qarray_event_types .== "d"
	Qmat.Qij_vals[dTF] = Qmat.Qij_vals[dTF] .* in_params.d_val
	eTF = Qarray_event_types .== "e"
	Qmat.Qij_vals[eTF] = Qmat.Qij_vals[eTF] .* in_params.e_val
	aTF = Qarray_event_types .== "a"
	Qmat.Qij_vals[aTF] = Qmat.Qij_vals[aTF] .* in_params.a_val
	
	Qmat = (Qarray_event_types=Qarray_event_types, Qarray_ivals=Qarray_ivals, Qarray_jvals=Qarray_jvals, Qij_vals=Qij_vals, Qij_vals_t=Qij_vals_t)
	
	# Default values of y, s, v, and j
	Cparams = default_Cparams()
# 	maxent_constraint_01 = 0.0
# 	maxent01symp = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
# 	maxent01sub = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
# 	maxent01jump = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
# 	maxent_constraint_01 = 0.0
# 	maxent01vic = relative_probabilities_of_vicariants(total_numareas, maxent_constraint_01)
# 	maxent01 = (maxent01symp=maxent01symp, maxent01sub=maxent01sub, maxent01vic=maxent01vic, maxent01jump=maxent01jump)
# 	Carray = setup_DEC_Cmat(areas_list, states_list, maxent01, Cparams)
	
	# Set up a sympatry-only Cmat, manually
	Carray_ivals = collect(1:n)
	Carray_jvals = collect(1:n)
	Carray_kvals = collect(1:n)
	Carray_pair = repeat([1], n)
	Cijk_weights = repeat([1.0], n)
	Cijk_vals = repeat([birthRate], n)
	Cijk_probs = repeat([1.0], n)
	Carray_event_types = repeat(["y"], n) # y=sYmpatric speciation (for MuSSE)
	row_weightvals = repeat([1.0], n)
	
	Carray = (Carray_ivals=Carray_ivals, Carray_jvals=Carray_jvals, Carray_kvals=Carray_kvals, Carray_pair=Carray_pair, Cijk_weights=Cijk_weights, Cijk_vals=Cijk_vals, Cijk_rates=birthRate.*Cijk_probs, Carray_event_types=Carray_event_types, row_weightvals=row_weightvals)
	
	# Set up mu (extinction) rates, manually
	mu_vals = repeat([deathRate], n)
	# Sampling rates
	psi_vals = repeat([0.0], n)

	params = (mu_vals=mu_vals, psi_vals=psi_vals, Qij_vals=Qmat.Qij_vals, Qij_vals_t=deepcopy(Qmat.Qij_vals), Cijk_weights=Cijk_weights, Cijk_probs=Cijk_probs, Cijk_vals=Carray.Cijk_vals, Cijk_rates=deepcopy(Carray.Cijk_vals), Cijk_rates_t=deepcopy(Carray.Cijk_vals), row_weightvals=Carray.row_weightvals)

	# Indices for the parameters (events in a sparse anagenetic or cladogenetic matrix)
	p_indices = (Qarray_ivals=Qmat.Qarray_ivals, Qarray_jvals=Qmat.Qarray_jvals, Qarray_event_types=Qmat.Qarray_event_types, Carray_ivals=Carray.Carray_ivals, Carray_jvals=Carray.Carray_jvals, Carray_kvals=Carray.Carray_kvals, Carray_pair=Carray.Carray_pair, Carray_event_types=Carray.Carray_event_types)

	# True/False statements by index
	# The calculation of dEi and dDi for state i involves many
	# ==i and !=i operations across Q and C. These only need to be 
	# done once per problem (may or may not save time to 
	# pre-calculate).
	# 
	# Pre-allocating the Carray_ivals .== i, Qarray_jvals[Qarray_ivals .== i
	# Reduces GC (Garbage Collection) from 40% to ~5%
	# 10+ times speed improvement (!)
# 	Qi_eq_i = Any[]
# 	Ci_eq_i = Any[]
# 
# 	Qi_sub_i = Any[]
# 	Qj_sub_i = Any[]
# 
# 	# These are the (e.g.) j state-indices (left descendant) when the ancestor==state i
# 	Ci_sub_i = Any[]
# 	Cj_sub_i = Any[]
# 	Ck_sub_i = Any[]
# 	
# 	Ci_sub_j = Any[] # uppass		Carray_ivals[Carray_jvals .== j]
# 	Cj_sub_j = Any[] # uppass		Carray_jvals[Carray_jvals .== j]
# 	Ck_sub_j = Any[] # uppass		Carray_kvals[Carray_jvals .== j]



	# These are lists of TFs for anc==i
	Qi_eq_i = [Vector{Bool}(undef, n) for _ = 1:n]
	Qj_eq_j = [Vector{Bool}(undef, n) for _ = 1:n]
	Ci_eq_i = [Vector{Bool}(undef, n) for _ = 1:n]
	Cj_eq_j = [Vector{Bool}(undef, n) for _ = 1:n]
	
	# These are the indices (the rows of Qarray and Carray) corresponding to the above
	Qi_eq_i_index = [Vector{Int}(undef, n) for _ = 1:n]
	Ci_eq_i_index = [Vector{Int}(undef, n) for _ = 1:n]
	
	# These are the (e.g.) j state-indices (left descendant) when the ancestor==state i
	Qi_sub_i = Vector{Vector{Int64}}(undef, n)
	Qj_sub_i = Vector{Vector{Int64}}(undef, n)
	Qi_sub_j = Vector{Vector{Int64}}(undef, n)	# uppass

	Qij_vals_sub_i = Vector{Vector{Float64}}(undef, n)
	Qij_vals_sub_i_t = Vector{Vector{Float64}}(undef, n)

	Qji_vals_sub_j = Vector{Vector{Float64}}(undef, n)
	Qji_vals_sub_j_t = Vector{Vector{Float64}}(undef, n)


	Ci_sub_i = Vector{Vector{Int64}}(undef, n)
	Cj_sub_i = Vector{Vector{Int64}}(undef, n)
	Ck_sub_i = Vector{Vector{Int64}}(undef, n)

	Ci_sub_j = Vector{Vector{Int64}}(undef, n)	# uppass		Carray_ivals[Carray_jvals .== j]
	Cj_sub_j = Vector{Vector{Int64}}(undef, n)	# uppass		Carray_jvals[Carray_jvals .== j]
	Ck_sub_j = Vector{Vector{Int64}}(undef, n)	# uppass		Carray_kvals[Carray_jvals .== j]


	Cijk_not_y_sub_i = Vector{Vector{Bool}}(undef, n)
	Cijk_pair_sub_i = Vector{Vector{Int64}}(undef, n)
	Cijk_rates_sub_i = Vector{Vector{Float64}}(undef, n)
	Cijk_rates_sub_i_t = Vector{Vector{Float64}}(undef, n)

	# Preallocate vectors of vectors (length n)
	Cjik_rates_sub_j = Vector{Vector{Float64}}(undef, n)
	Cjik_rates_sub_j_t = Vector{Vector{Float64}}(undef, n)
	
	# AI suggests 2026-12-17
	Ckij_rates_sub_k = Vector{Vector{Float64}}(undef, n)
	Ckij_rates_sub_k_t = Vector{Vector{Float64}}(undef, n)
	Ci_sub_k         = Vector{Vector{Int64}}(undef, n)
	Cj_sub_k         = Vector{Vector{Int64}}(undef, n)
	Ck_sub_k         = Vector{Vector{Int64}}(undef, n)


	
	# Set up the p_TFs & subs (where anc==i)
	# The push! operation may get slow at huge n
	# This will have to change for non-Mk models
# 	for i in 1:n
# 		push!(Qi_eq_i, Qmat.Qarray_ivals .== i)
# 		push!(Qi_sub_i, Qmat.Qarray_ivals[Qarray_ivals .== i])
# 		push!(Qj_sub_i, Qmat.Qarray_jvals[Qarray_ivals .== i])
# 
# 		push!(Ci_eq_i, Carray.Carray_ivals .== i)
# 		push!(Ci_sub_i, Carray.Carray_ivals[Carray.Carray_ivals .== i])
# 		push!(Cj_sub_i, Carray.Carray_jvals[Carray.Carray_ivals .== i])
# 		push!(Ck_sub_i, Carray.Carray_kvals[Carray.Carray_ivals .== i])
# 
# 		push!(Ci_sub_j, Carray.Carray_jvals[Carray.Carray_jvals .== i]) # uppass
# 		push!(Cj_sub_j, Carray.Carray_jvals[Carray.Carray_jvals .== i]) # uppass
# 		push!(Ck_sub_j, Carray.Carray_kvals[Carray.Carray_kvals .== i]) # uppass
# 	end


	# Set up the p_TFs & subs (where anc==i)
	# The push! operation may get slow at huge n
	for i in 1:n
		Qi_eq_i[i] = Qmat.Qarray_ivals .== i											# list of TF lists for anc==i
		Qj_eq_j[i] = Qmat.Qarray_jvals .== i											# list of TF lists for anc==j
		Qi_eq_i_index[i] = (1:length(Qi_eq_i[i]))[Qi_eq_i[i]]
		Qi_sub_i[i] = Qmat.Qarray_ivals[Qarray_ivals .== i]		# list of i's lists for anc==i
		Qj_sub_i[i] = Qmat.Qarray_jvals[Qarray_ivals .== i]		# list of j's lists for anc==i
		Qi_sub_j[i] = Qmat.Qarray_ivals[Qarray_jvals .== i]		# list of i's lists for anc==j

		Qij_vals_sub_i[i] = Qmat.Qij_vals[Qarray_ivals .== i]	# list of Qij rates lists for anc==i
		Qij_vals_sub_i_t[i] = Qmat.Qij_vals[Qarray_ivals .== i]
		Qji_vals_sub_j[i] = Qmat.Qij_vals[Qarray_jvals .== i]	# list of Qij rates lists for anc==i
		Qji_vals_sub_j_t[i] = Qmat.Qij_vals[Qarray_jvals .== i]
		
		Ci_eq_i[i] = Carray.Carray_ivals .== i													# list of TF lists for anc==i
		Ci_eq_i_index[i] = (1:length(Ci_eq_i[i]))[Ci_eq_i[i]]
		Cj_eq_j[i] = Carray.Carray_jvals .== i													# list of TF lists for anc==j

		Ci_sub_i[i] = Carray.Carray_ivals[Carray.Carray_ivals .== i]		# list of i's lists for anc==i
		Cj_sub_i[i] = Carray.Carray_jvals[Carray.Carray_ivals .== i]		# list of j's lists for anc==i
		Ck_sub_i[i] = Carray.Carray_kvals[Carray.Carray_ivals .== i]		# list of k's lists for anc==i

		Ci_sub_j[i] = Carray.Carray_ivals[Carray.Carray_jvals .== i]		# list of i's lists for anc==j
		Cj_sub_j[i] = Carray.Carray_jvals[Carray.Carray_jvals .== i]		# list of j's lists for anc==j
		Ck_sub_j[i] = Carray.Carray_kvals[Carray.Carray_jvals .== i]		# list of k's lists for anc==j
		
		# 2026-12-17 AI suggests
    Ci_sub_k[i] = Carray.Carray_ivals[Carray.Carray_kvals .== i]      
    Cj_sub_k[i] = Carray.Carray_jvals[Carray.Carray_kvals .== i]
    Ck_sub_k[i] = Carray.Carray_kvals[Carray.Carray_kvals .== i]

		Cijk_not_y_sub_i[i] = Carray.Carray_event_types[Carray.Carray_ivals .== i] .!= "y"	# gives true if not "y"
		Cijk_pair_sub_i[i] = Carray.Carray_pair[Carray.Carray_ivals .== i]		# list of Cijk rates lists for anc==i
		Cijk_rates_sub_i[i] = Carray.Cijk_rates[Carray.Carray_ivals .== i]	# list of Cijk rates lists for anc==i
		Cijk_rates_sub_i_t[i] = Carray.Cijk_rates[Carray.Carray_ivals .== i]	# list of Cijk rates lists for anc==i
		
		# uppass
		Cjik_rates_sub_j[i] = Carray.Cijk_rates[Carray.Carray_jvals .== i]	# list of Cijk rates lists for anc==j
		Cjik_rates_sub_j_t[i] = Carray.Cijk_rates[Carray.Carray_jvals .== i]	# list of Cijk rates lists for anc==j
		Cjik_rates_sub_j[i] = Carray.Cijk_rates[Carray.Carray_jvals .== i]	# list of Cijk rates lists for anc==j
		# 2026-12-17_AI suggests:
		Ckij_rates_sub_k[i] = Carray.Cijk_rates[Carray.Carray_kvals .== i]
		Ckij_rates_sub_k_t[i] = Carray.Cijk_rates[Carray.Carray_kvals .== i]

	end


	# Inputs to the Es calculation
#	p_TFs = (Qi_eq_i=Qi_eq_i, Ci_eq_i=Ci_eq_i, Qi_sub_i=Qi_sub_i, Qj_sub_i=Qj_sub_i, Ci_sub_i=Ci_sub_i, Cj_sub_i=Cj_sub_i, Ck_sub_i=Ck_sub_i, Ci_sub_j=Ci_sub_j, Cj_sub_j=Cj_sub_j, Ck_sub_j=Ck_sub_j)

	# Convert the pair of indices into single-number indices of matrix A
	# Matrix indexes go down the columns first, then rows
	Qij_singleNum_sub_i = convert_is_js_to_single_index(Qi_sub_i, Qj_sub_i, n)
	Cij_singleNum_sub_i = convert_is_js_to_single_index(Ci_sub_i, Cj_sub_i, n)
	Cik_singleNum_sub_i = convert_is_js_to_single_index(Ci_sub_i, Ck_sub_i, n)


	p_TFs = (Qi_eq_i=Qi_eq_i, Qj_eq_j=Qj_eq_j, Qi_eq_i_index=Qi_eq_i_index, Ci_eq_i=Ci_eq_i, Ci_eq_i_index=Ci_eq_i_index, Cj_eq_j=Cj_eq_j, Qi_sub_i=Qi_sub_i, Qj_sub_i=Qj_sub_i, Qi_sub_j=Qi_sub_j, Qij_vals_sub_i=Qij_vals_sub_i, Qij_vals_sub_i_t=Qij_vals_sub_i_t, Qji_vals_sub_j=Qji_vals_sub_j, Qji_vals_sub_j_t=Qji_vals_sub_j_t, Ci_sub_i=Ci_sub_i, Cj_sub_i=Cj_sub_i, Ck_sub_i=Ck_sub_i, Ci_sub_j=Ci_sub_j, Cj_sub_j=Cj_sub_j, Ck_sub_j=Ck_sub_j, Ci_sub_k=Ci_sub_k, Cj_sub_k=Cj_sub_k, Ck_sub_k=Ck_sub_k, Qij_singleNum_sub_i=Qij_singleNum_sub_i, Cij_singleNum_sub_i=Cij_singleNum_sub_i, Cik_singleNum_sub_i=Cik_singleNum_sub_i, Cijk_not_y_sub_i=Cijk_not_y_sub_i, Cijk_pair_sub_i=Cijk_pair_sub_i, Cijk_rates_sub_i=Cijk_rates_sub_i, Cijk_rates_sub_i_t=Cijk_rates_sub_i_t, Cjik_rates_sub_j=Cjik_rates_sub_j, Cjik_rates_sub_j_t=Cjik_rates_sub_j_t, Ckij_rates_sub_k=Ckij_rates_sub_k, Ckij_rates_sub_k_t=Ckij_rates_sub_k_t)

	p_orig = (n=n, params=params, p_indices=p_indices)
	p = p_orig
	
	# Setup the E vector
	uE = repeat([0.0], n)
	max_t = root_age_mult*trdf[tr.root,:node_age]
	Es_tspan = (0.0, max_t) # 110% of tree root age
	#by_t = max_t / 10.0
	#Es_tspan = collect(0.0:by_t:max_t)
	#p_Es_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, uE=uE)


	#######################################################
	# Downpass with ClaSSE
	#######################################################
	# Solve for the Ds
	du = repeat([0.0], n)
	u0 = repeat([0.0], n)
	u0[2] = 1.0  # Starting likelihood
	#tspan = (0.0, 2.0*trdf[tr.root,:node_age]) # 110% of tree root age
	current_nodeIndex = 1
	res = construct_Res(tr, n)
	
	res.likes_at_each_nodeIndex_branchTop
	for i in 1:tr.numTaxa
		# [:] avoids creating a linked reference
		res.likes_at_each_nodeIndex_branchTop[tipnodes[i]] = u0[:];
		res.normlikes_at_each_nodeIndex_branchTop[tipnodes[i]] = u0[:] / sum(u0[:]);
		res.Es_at_each_nodeIndex_branchTop[tipnodes[i]] = uE[:];
		res.Es_at_each_nodeIndex_branchBot[tipnodes[i]] = uE[:];
	end
	#res.likes_at_each_nodeIndex_branchTop[6] = u0;
	res.likes_at_each_nodeIndex_branchTop[current_nodeIndex]

	# Updates res
	res_orig = res
	res_orig.likes_at_each_nodeIndex_branchTop

	solver_options = construct_SolverOpt()
	solver_options.solver=CVODE_BDF(linear_solver=:GMRES) # requires Sundials
	solver_options.save_everystep = true		# false produced pathological interpolation 
																					# for lsoda, Tsit5; GMRES worked either way
	solver_options.abstol = 1.0e-6
	solver_options.reltol = 1.0e-6

	# Save some basic inputs
	numtips = sum(trdf[!,:nodeType] .== "tip")
	numstates = length(states_list)
	statenums = collect(1:numstates)
	observed_statenums = collect(repeat([0], numtips))
	setup = (tree_height=tree_height, area_names=area_names, areas_list=areas_list, states_list=states_list, txt_states_list=txt_states_list, max_range_size=max_range_size, include_null_range=include_null_range, root_age_mult=root_age_mult, statenums=statenums, observed_statenums=observed_statenums, numtips=numtips, numstates=numstates, numareas=total_numareas)
		
	#p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, prob=prob_Es_v5, sol_Es_v5=sol_Es_v5, uE=uE)
	p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, uE=uE)
	"""
	res = inputs.res
	trdf = inputs.trdf
	solver_options = inputs.solver_options
	p_Ds_v5 = inputs.p_Ds_v5
	"""
	
	inputs = (setup=setup, res=res, trdf=trdf, solver_options=solver_options, p_Ds_v5=p_Ds_v5, Es_tspan=Es_tspan)
	
	return inputs
end # End function setup_MuSSE_biogeo



# Temp 2022-03-08, may not use
function update_DEC_SSE!(p_Ds_v5, inputs, in_params)
	runtxt="""
	# DEC
	in_params = (birthRate=0.3288164, deathRate=0.0, d_val=0.03505038, e_val=0.02832370, a_val=0.0, j_val=0.0)
	# DEC+J
	in_params = (birthRate=0.3288164, deathRate=0.0, d_val=1e-12, e_val=1e-12, a_val=0.0, j_val=0.1142057)
	"""
	birthRate = in_params.birthRate
	deathRate = in_params.deathRate

	d_val = in_params.d_val
	e_val = in_params.e_val
	a_val = in_params.a_val
	j_val = in_params.j_val
	
	Qdf_orig1 = prtQp(p_Ds_v5)
	Cdf_orig1 = prtCp(p_Ds_v5)
	Qdf_orig2 = prtQi(inputs)
	Cdf_orig2 = prtCi(inputs)
	
	
end # END function update_DEC_SSE(p_Ds_v5, inputs)


# Get a NamedTuple with programmatically-determined symbol names,
# from bmo, the BioGeoBEARS model object
function get_bmo_rows(bmo)
	keys = Symbol.(bmo.rownames)
	values = (collect(1:length(bmo.rownames)))
	bmo_rows = (; zip(keys, values)...)
	return(bmo_rows)
end




# Set up a DEC-like model for numareas areas
# (numstates = (2^numareas)-1
# Will calculate Es over 150% of root depth.

"""
numareas = 2
max_range_size=2
include_null_range=true
root_age_mult=1.5
bmo = construct_BioGeoBEARS_model_object()
manual_states_list=NaN
area_names=LETTERS(1:numareas)
fossils_older_than=1e-5 # tips older than this are treated as fossils
allow_null_cladogenesis = true

great_ape_newick_string = "((((human:2.5,Lucy:0.1):3.5,chimpanzee:6):1,gorilla:7):5,orangutan:12);";
tr = readTopology(great_ape_newick_string);
trtable = prt(tr);
trtable

# Geography data: geog_df
# A=Africa, B=nonAfrica
tipnames=["chimp","human","gorilla"]
A=[1,1,1]
B=[1,0,1]
geog_df = DataFrame(tipnames=tipnames, A=A, B=B)

inputs = ModelLikes.setup_DEC_SSE2(numareas, tr, geog_df; root_age_mult=1.5, max_range_size=NaN, include_null_range=true, bmo=bmo)
(setup, res, trdf, bmo, solver_options, p_Ds_v5, Es_tspan) = inputs
"""
function setup_DEC_SSE2(numareas=2, tr=readTopology("((chimp:1,human:1):1,gorilla:2);"), geog_df=DataFrame(tipnames=["chimp","human","gorilla"],A=[1,1,1],B=[1,0,1]); root_age_mult=1.5, max_range_size=NaN, include_null_range=false, bmo=NaN, manual_states_list=NaN, area_names=LETTERS(1:numareas), fossils_older_than=1e-5, allow_null_cladogenesis=false)
	#numareas=2
	#tr=readTopology("((chimp:1,human:1):1,gorilla:2);")
	
	# Check that tree tips match 
	
	# For time-varying analyses
	areas_list = collect(1:numareas)
	total_numareas = length(areas_list)
	tree_height = get_tree_height(tr)

	#################################################
	# Extinction rate controls
	#################################################
	mu_func = ["mu"]
	# the extinction rate for a range could be:
	# mu:   bmo.deathRate, perhaps multiplied by area^u_mu
	# mu+e: bmo.deathRate, plus the rate of e^u_e for single-area ranges
	# If you set mu+e, and set mu=0.0, then the single-area deathRate is e
	
 	max_extinction_rate = [100.0]
	
	# Alternative way to set extinction to 0.0 for multi-area ranges
	multi_area_ranges_have_zero_mu = [false]
	#################################################
	
	# Create a default BioGeoBEARS_model_object
	type_string = string(typeof(bmo))
	if startswith(type_string, "DataFrame") == false
		bmo = construct_BioGeoBEARS_model_object()
	end
	
	# Fixed constants
	# The row of bmo that refers to "u", the effect of area on extinction rate
 	# u_row = (1:Rnrow(bmo))[bmo.rownames .== "u"][]
 	# u_row = 8
 	# u_e_row = 9
 	# u_mu_row = 10
	bmo_rows = get_bmo_rows(bmo)

	# Create a list of files
	files = construct_files_list()
	
	
#	type_string = string(typeof(in_params))
#	if (startswith(type_string, "NamedTuple") == false) && (PhyloBits.TrUtils.isnan2(in_params) == true)
#		in_params = (birthRate=0.2, deathRate=0.0, d_val=0.0, e_val=0.0, a_val=0.0, j_val=0.0)
#	end
	
	# Check if max_range_size=NaN
	type_string = string(typeof(max_range_size))
	if (startswith(type_string, "NamedTuple") == false) && (isnan(max_range_size) == true)
		max_range_size = numareas
	end
	
	# Manual states list if desired
	# Note: changing states_lists should be dealt with by setting superhigh
	# extinction rates in the mus, and setting speciation rates to 0 in the 
	# Carray (and 0 for the relevant transitions in the Q matrix as well)
	use_manual_states_list = false
	if (length(manual_states_list) == 1)
		if (PhyloBits.TrUtils.isnan2(manual_states_list) == true)
			use_manual_states_list = false
		else
			use_manual_states_list = true
		end
	else
		use_manual_states_list = true
	end
	
	
	if (use_manual_states_list == false)
		states_list = areas_list_to_states_list(areas_list, max_range_size, include_null_range)
		n = length(states_list)
	else
		states_list = manual_states_list
		n = length(states_list)
	end # END if (use_manual_states_list == false)

	# Make a list of text labels for the ranges
	txt_states_list = states_list_to_txt(states_list, area_names)	
	
	res = construct_Res(tr, n)
	rootnodenum = tr.root
	trdf = prt(tr; rootnodenum=rootnodenum)
	tipnodes = trdf[!,1][trdf[!,10].=="tip"]
	
	# Determine fossils and direct ancestors, store in setup
	
	# Initially: just tip fossils
	# direct ancestors have to be manually identified as fossils
	# (because you could have direct ancestors e.g. for visualization,
	#  hypothesis-testing, or regime purposes)
	fossil_TF = ((trdf.node_age .>= fossils_older_than) .+ (trdf.nodeType .== "tip")) .== 2
	direct_TF = trdf.nodeType .== "direct"
	
	birthRate = bmo.est[bmo.rownames .== "birthRate"][1]
	deathRate = bmo.est[bmo.rownames .== "deathRate"][1]
	d_val = bmo.est[bmo.rownames .== "d"][1]
	e_val = bmo.est[bmo.rownames .== "e"][1]
	a_val = bmo.est[bmo.rownames .== "a"][1]
	y_val = bmo.est[bmo.rownames .== "y"][1]
	s_val = bmo.est[bmo.rownames .== "s"][1]
	v_val = bmo.est[bmo.rownames .== "v"][1]
	j_wt = j_val = bmo.est[bmo.rownames .== "j"][1]

	# Update
	ysv_func = bmo.type[bmo.rownames .== "ysv"][1]
	if ysv_func == "3-j"
		ysv = 3.0-j_wt
		ys = ysv*2/3
		y_val = ysv*1/3
		s_val = ysv*1/3
		v_val = ysv*1/3
	end
	if ysv_func == "2-j" # assumes "s" is 0.0
		ysv = 2.0-j_wt
		ys = ysv*1/2
		y_val = ysv*1/2
		v_val = ysv*1/2
		s_val = 0.0
	end
	if ysv_func == "1-j"
		ysv = 1-j_wt
		ys = ysv*1.0
		y_val = ysv*1.0
		v_val = 0.0
		s_val = 0.0
	end
	
	bmo.est[bmo.rownames .== "ysv"] .= ysv
	bmo.est[bmo.rownames .== "ys"] .= ys
	bmo.est[bmo.rownames .== "y"] .= y_val
	bmo.est[bmo.rownames .== "s"] .= s_val
	bmo.est[bmo.rownames .== "v"] .= v_val


	
	# Make list of allowed_event_types
	allowed_event_types = []
	if (d_val > 0.0)
		push!(allowed_event_types, "d")
	end
	if (e_val > 0.0)
		push!(allowed_event_types, "e")
	end
	if (a_val > 0.0)
		push!(allowed_event_types, "a")
	end
	allowed_event_types
	
	
	dmat_base = reshape(repeat([d_val], (total_numareas^2)), (total_numareas,total_numareas))
	dmat = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	dmat_t = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	jmat_base = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	jmat = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	jmat_t = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	amat_base = reshape(repeat([a_val], (total_numareas^2)), (total_numareas,total_numareas))
	amat = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	amat_t = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	elist_base = repeat([e_val], total_numareas)
	elist = repeat([1.0], total_numareas)
	elist_t = repeat([1.0], total_numareas)
	area_of_areas = repeat([1.0], total_numareas)
	
	amat = a_val .* amat
	dmat = d_val .* dmat
	#dmat_ = d_val .* dmat
	jmat = jmat .* dmat
	#jmat_t = jmat .* dmat
	elist = e_val .* elist
	elist_t = 1.0 .* elist
	dispersal_multipliers_mat = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	distmat = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	envdistmat = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas)) 
	distmat2 = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	distmat3 = reshape(repeat([1.0], (total_numareas^2)), (total_numareas,total_numareas))
	
	
	
	
	Qmat = setup_DEC_DEmat(areas_list, states_list, dmat, elist, amat; allowed_event_types=allowed_event_types)
	Qarray_ivals = Qmat.Qarray_ivals
	Qarray_jvals = Qmat.Qarray_jvals
	Qij_vals = Qmat.Qij_vals
	Qij_vals_t = Qmat.Qij_vals_t
	Qarray_event_types = Qmat.Qarray_event_types
	
	# prtQ(Qmat)
	
	d_rows = (1:length(Qarray_event_types))[Qarray_event_types .== "d"]
	a_rows = (1:length(Qarray_event_types))[Qarray_event_types .== "a"]
	e_rows = (1:length(Qarray_event_types))[Qarray_event_types .== "e"]
	
	# Pre-allocate area gained/lost
	gains = repeat([[]], length(Qarray_event_types))
	losses = repeat([[]], length(Qarray_event_types))
	for i in 1:length(d_rows)
		gains[d_rows[i]] = symdiff(states_list[Qarray_ivals[d_rows[i]]], states_list[Qarray_jvals[d_rows[i]]])
	end
	for i in 1:length(e_rows)
		losses[e_rows[i]] = symdiff(states_list[Qarray_ivals[e_rows[i]]], states_list[Qarray_jvals[e_rows[i]]])
	end
	# Events "a" are e.g. moving from area A to area B ("range-switching")
	for i in 1:length(a_rows)
		losses[a_rows[i]] = states_list[Qarray_ivals[a_rows[i]]]	# from = i
		gains[a_rows[i]] = states_list[Qarray_jvals[a_rows[i]]]		# to = j
	end

	Cparams = default_Cparams()
	
	Cparams.j = j_val
	Cparams.y = y_val
	Cparams.s = s_val
	Cparams.v = v_val
	Cparams

	
	maxent_constraint_01 = bmo.est[bmo.rownames .== "mx01y"][1]
	maxent01symp = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)

	maxent_constraint_01 = bmo.est[bmo.rownames .== "mx01s"][1]
	maxent01sub = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
	maxent_constraint_01 = bmo.est[bmo.rownames .== "mx01j"][1]
	maxent01jump = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
	maxent_constraint_01 = 	maxent_constraint_01 = bmo.est[bmo.rownames .== "mx01v"][1]
	maxent01vic = relative_probabilities_of_vicariants(total_numareas, maxent_constraint_01)
	maxent01 = (maxent01symp=maxent01symp, maxent01sub=maxent01sub, maxent01vic=maxent01vic, maxent01jump=maxent01jump)
	
	# Each event individually listed: 2020-2021
	#Carray = setup_DEC_Cmat(areas_list, states_list, maxent01, Cparams)
	# Paired events lumped (e.g. i,j,k = i,k,j : 2022-03-15
	Carray = setup_DEC_Cmat3(areas_list, states_list, maxent01, Cparams; birthRate=birthRate, allow_null_cladogenesis=allow_null_cladogenesis)

	j_rows = (1:length(Carray.Carray_event_types))[Carray.Carray_event_types .== "j"]
	s_rows = (1:length(Carray.Carray_event_types))[Carray.Carray_event_types .== "s"]
	v_rows = (1:length(Carray.Carray_event_types))[Carray.Carray_event_types .== "v"]

	# setup.vicdist_base  # a list of distances between ranges (e.g. minimum distance), 
	# corresponding to v_rows of the Carray
	vicdist_base = repeat([1.0], length(v_rows))
	vicdist = repeat([1.0], length(v_rows))
	vicdist_t = repeat([1.0], length(v_rows))
	
	Cijk_rates_t = similar(Carray.Cijk_vals)
	Cijk_rates_t .= 0.0
	
	# Possibly varying parameters
	# Set up mu (extinction) rates, manually
	mu_vals = repeat([deathRate], n)
	
	# Time-varying extinction rates
	mu_vals_t = repeat([0.0], n)
	
	# Sampling rates
	psi_vals = repeat([0.0], n)
	psi_vals_t = repeat([0.0], n)
	
	# Get the DEC weights and per-event weights, then multiply per-event weights by birthRate
	#params = (mu_vals=mu_vals, Qij_vals=Qmat.Qij_vals, Cijk_weights=Carray.Cijk_weights, Cijk_vals=birthRate .* Carray.Cijk_vals, row_weightvals=Carray.row_weightvals)
	params = (mu_vals=mu_vals, mu_vals_t=mu_vals_t, psi_vals=psi_vals, psi_vals_t=psi_vals_t, Qij_vals=Qmat.Qij_vals, Qij_vals_t=Qmat.Qij_vals_t, Cijk_weights=Carray.Cijk_weights, Cijk_probs=Carray.Cijk_probs, Cijk_rates=Carray.Cijk_rates, Cijk_vals=Carray.Cijk_vals, Cijk_rates_t=Cijk_rates_t, row_weightvals=Carray.row_weightvals)
	
	# Indices for the parameters (events in a sparse anagenetic or cladogenetic matrix)
	p_indices = (Qarray_ivals=Qmat.Qarray_ivals, Qarray_jvals=Qmat.Qarray_jvals, Qarray_event_types=Qmat.Qarray_event_types, Carray_ivals=Carray.Carray_ivals, Carray_jvals=Carray.Carray_jvals, Carray_kvals=Carray.Carray_kvals, Carray_pair=Carray.Carray_pair, Carray_event_types=Carray.Carray_event_types)

	# True/False statements by index
	# The calculation of dEi and dDi for state i involves many
	# ==i and !=i operations across Q and C. These only need to be 
	# done once per problem (may or may not save time to 
	# pre-calculate).
	# 
	# Pre-allocating the Carray_ivals .== i, Qarray_jvals[Qarray_ivals .== i
	# Reduces GC (Garbage Collection) from 40% to ~5%
	# 10+ times speed improvement (!)

	# These are lists of TFs for anc==i
# 	Qi_eq_i = Any[] 
# 	Ci_eq_i = Any[]

	# These are the (e.g.) j state-indices (left descendant) when the ancestor==state i
# 	Qi_sub_i = Any[]
# 	Qj_sub_i = Any[]
# 	Qij_vals_sub_i = Any[]
# 
# 	Ci_sub_i = Any[]
# 	Cj_sub_i = Any[]
# 	Ck_sub_i = Any[]
# 	Cijk_not_y_sub_i = Any[]
# 	Cijk_pair_sub_i = Any[]
# 	Cijk_rates_sub_i = Any[]
# 	

	# Set up the p_TFs & subs (where anc==i)
	# The push! operation may get slow at huge n
# 	for i in 1:n
# 		push!(Qi_eq_i, Qmat.Qarray_ivals .== i)									# list of TF lists for anc==i
# 		push!(Qi_sub_i, Qmat.Qarray_ivals[Qarray_ivals .== i])	# list of i's lists for anc==i
# 		push!(Qj_sub_i, Qmat.Qarray_jvals[Qarray_ivals .== i])	# list of j's lists for anc==i
# 		push!(Qij_vals_sub_i, Qmat.Qij_vals[Qarray_ivals .== i])	# list of Qij rates lists for anc==i
# 
# 		push!(Ci_eq_i, Carray.Carray_ivals .== i)								# list of TF lists for anc==i
# 		push!(Ci_sub_i, Carray.Carray_ivals[Carray.Carray_ivals .== i]) # list of i's lists for anc==i
# 		push!(Cj_sub_i, Carray.Carray_jvals[Carray.Carray_ivals .== i]) # list of j's lists for anc==i
# 		push!(Ck_sub_i, Carray.Carray_kvals[Carray.Carray_ivals .== i]) # list of k's lists for anc==i
# 		push!(Cijk_not_y_sub_i, Carray.Carray_event_types[Carray.Carray_ivals .== i] .!= "y")	# gives true if not "y"
# 		push!(Cijk_pair_sub_i, Carray.Carray_pair[Carray.Carray_ivals .== i])	# list of Cijk rates lists for anc==i
# 		push!(Cijk_rates_sub_i, Carray.Cijk_rates[Carray.Carray_ivals .== i])	# list of Cijk rates lists for anc==i
# 	end



	# These are lists of TFs for anc==i
	Qi_eq_i = [Vector{Bool}(undef, n) for _ = 1:n]
	Qj_eq_j = [Vector{Bool}(undef, n) for _ = 1:n]
	Ci_eq_i = [Vector{Bool}(undef, n) for _ = 1:n]
	Cj_eq_j = [Vector{Bool}(undef, n) for _ = 1:n]
	
	# These are the indices (the rows of Qarray and Carray) corresponding to the above
	Qi_eq_i_index = [Vector{Int}(undef, n) for _ = 1:n]
	Ci_eq_i_index = [Vector{Int}(undef, n) for _ = 1:n]
	
	# These are the (e.g.) j state-indices (left descendant) when the ancestor==state i
	Qi_sub_i = Vector{Vector{Int64}}(undef, n)
	Qj_sub_i = Vector{Vector{Int64}}(undef, n)
	Qi_sub_j = Vector{Vector{Int64}}(undef, n)

	Qij_vals_sub_i = Vector{Vector{Float64}}(undef, n)
	Qij_vals_sub_i_t = Vector{Vector{Float64}}(undef, n)

	Qji_vals_sub_j = Vector{Vector{Float64}}(undef, n)
	Qji_vals_sub_j_t = Vector{Vector{Float64}}(undef, n)


	Ci_sub_i = Vector{Vector{Int64}}(undef, n)
	Cj_sub_i = Vector{Vector{Int64}}(undef, n)
	Ck_sub_i = Vector{Vector{Int64}}(undef, n)

	Ci_sub_j = Vector{Vector{Int64}}(undef, n)	# uppass		Carray_ivals[Carray_jvals .== j]
	Cj_sub_j = Vector{Vector{Int64}}(undef, n)	# uppass		Carray_jvals[Carray_jvals .== j]
	Ck_sub_j = Vector{Vector{Int64}}(undef, n)	# uppass		Carray_kvals[Carray_jvals .== j]


	Cijk_not_y_sub_i = Vector{Vector{Bool}}(undef, n)
	Cijk_pair_sub_i = Vector{Vector{Int64}}(undef, n)
	Cijk_rates_sub_i = Vector{Vector{Float64}}(undef, n)
	Cijk_rates_sub_i_t = Vector{Vector{Float64}}(undef, n)

	Cjik_rates_sub_j = Vector{Vector{Float64}}(undef, n)
	Cjik_rates_sub_j_t = Vector{Vector{Float64}}(undef, n)
	# AI suggests 2026-12-17
	Ckij_rates_sub_k = Vector{Vector{Float64}}(undef, n)
	Ckij_rates_sub_k_t = Vector{Vector{Float64}}(undef, n)
	Ci_sub_k         = Vector{Vector{Int64}}(undef, n)
	Cj_sub_k         = Vector{Vector{Int64}}(undef, n)
	Ck_sub_k         = Vector{Vector{Int64}}(undef, n)

	# Intermediate calculations for term1, term4 of ClaSSE Ds
	uE_buff						    = Vector{Float64}(undef, n)
	uE_buffs = [zeros(Float64, n) for _ in 1:Threads.maxthreadid()]
	numNodes = dim(trdf)[1]
	u0_buff						    = Vector{Float64}(undef, n)
	u0_buffs = [zeros(Float64, n) for _ in 1:numNodes]
	total_loss_vec    = Vector{Float64}(undef, n)
	term1_vec         = Vector{Float64}(undef, n)
	term2_vec         = Vector{Float64}(undef, n)
	term3_vec         = Vector{Float64}(undef, n)
	term4_vec         = Vector{Float64}(undef, n)
	r_ui         = Vector{Float64}(undef, 1) # holder for u (Ds) * rate
	uE_buff .= 0.0
	u0_buff .= 0.0
	total_loss_vec .= 0.0
	term1_vec .= 0.0
	term2_vec .= 0.0
	term3_vec .= 0.0
	term4_vec .= 0.0
	r_ui .= 0.0


	# Set up the p_TFs & subs (where anc==i)
	# The push! operation may get slow at huge n
	for i in 1:n
		Qi_eq_i[i] = Qmat.Qarray_ivals .== i											# list of TF lists for anc==i
		Qj_eq_j[i] = Qmat.Qarray_jvals .== i											# list of TF lists for anc==j
		Qi_eq_i_index[i] = (1:length(Qi_eq_i[i]))[Qi_eq_i[i]]
		Qi_sub_i[i] = Qmat.Qarray_ivals[Qarray_ivals .== i]		# list of i's lists for anc==i
		Qj_sub_i[i] = Qmat.Qarray_jvals[Qarray_ivals .== i]		# list of j's lists for anc==i
		Qi_sub_j[i] = Qmat.Qarray_ivals[Qarray_jvals .== i]		# list of i's lists for anc==i # uppass

		Qij_vals_sub_i[i] = Qmat.Qij_vals[Qarray_ivals .== i]	# list of Qij rates lists for anc==i
		Qij_vals_sub_i_t[i] = Qmat.Qij_vals[Qarray_ivals .== i]
		Qji_vals_sub_j[i] = Qmat.Qij_vals[Qarray_jvals .== i]	# list of Qij rates lists for anc==i
		Qji_vals_sub_j_t[i] = Qmat.Qij_vals[Qarray_jvals .== i]
		
		Ci_eq_i[i] = Carray.Carray_ivals .== i													# list of TF lists for anc==i
		Ci_eq_i_index[i] = (1:length(Ci_eq_i[i]))[Ci_eq_i[i]]
		Cj_eq_j[i] = Carray.Carray_jvals .== i													# list of TF lists for anc==i

		Ci_sub_i[i] = Carray.Carray_ivals[Carray.Carray_ivals .== i]		# list of i's lists for anc==i
		Cj_sub_i[i] = Carray.Carray_jvals[Carray.Carray_ivals .== i]		# list of j's lists for anc==i
		Ck_sub_i[i] = Carray.Carray_kvals[Carray.Carray_ivals .== i]		# list of k's lists for anc==i

		Ci_sub_j[i] = Carray.Carray_ivals[Carray.Carray_jvals .== i]		# list of i's lists for anc==j
		Cj_sub_j[i] = Carray.Carray_jvals[Carray.Carray_jvals .== i]		# list of j's lists for anc==j
		Ck_sub_j[i] = Carray.Carray_kvals[Carray.Carray_jvals .== i]		# list of k's lists for anc==j

		# 2026-12-17 AI suggests
    Ci_sub_k[i] = Carray.Carray_ivals[Carray.Carray_kvals .== i]      
    Cj_sub_k[i] = Carray.Carray_jvals[Carray.Carray_kvals .== i]
    Ck_sub_k[i] = Carray.Carray_kvals[Carray.Carray_kvals .== i]


		Cijk_not_y_sub_i[i] = Carray.Carray_event_types[Carray.Carray_ivals .== i] .!= "y"	# gives true if not "y"
		Cijk_pair_sub_i[i] = Carray.Carray_pair[Carray.Carray_ivals .== i]		# list of Cijk rates lists for anc==i
		Cijk_rates_sub_i[i] = Carray.Cijk_rates[Carray.Carray_ivals .== i]	# list of Cijk rates lists for anc==i
		Cijk_rates_sub_i_t[i] = Carray.Cijk_rates[Carray.Carray_ivals .== i]	# list of Cijk rates lists for anc==i
		
		# uppass
		Cjik_rates_sub_j[i] = Carray.Cijk_rates[Carray.Carray_jvals .== i]	# list of Cijk rates lists for anc==i
		Cjik_rates_sub_j_t[i] = Carray.Cijk_rates[Carray.Carray_jvals .== i]	# list of Cijk rates lists for anc==i

		# 2026-12-17_AI suggests:
		Ckij_rates_sub_k[i] = Carray.Cijk_rates[Carray.Carray_kvals .== i]
		Ckij_rates_sub_k_t[i] = Carray.Cijk_rates[Carray.Carray_kvals .== i]


	end


	
	# Convert the pair of indices into single-number indices of matrix A
	# Matrix indexes go down the columns first, then rows
	Qij_singleNum_sub_i = convert_is_js_to_single_index(Qi_sub_i, Qj_sub_i, n)
	Cij_singleNum_sub_i = convert_is_js_to_single_index(Ci_sub_i, Cj_sub_i, n)
	Cik_singleNum_sub_i = convert_is_js_to_single_index(Ci_sub_i, Ck_sub_i, n)
	
	
	# Inputs to the Es calculation
	p_TFs = (Qi_eq_i=Qi_eq_i, Qj_eq_j=Qj_eq_j, Qi_eq_i_index=Qi_eq_i_index, Ci_eq_i=Ci_eq_i, Ci_eq_i_index=Ci_eq_i_index, Cj_eq_j=Cj_eq_j, Qi_sub_i=Qi_sub_i, Qj_sub_i=Qj_sub_i, Qi_sub_j=Qi_sub_j, Qij_vals_sub_i=Qij_vals_sub_i, Qij_vals_sub_i_t=Qij_vals_sub_i_t, Qji_vals_sub_j=Qji_vals_sub_j, Qji_vals_sub_j_t=Qji_vals_sub_j_t, Ci_sub_i=Ci_sub_i, Cj_sub_i=Cj_sub_i, Ck_sub_i=Ck_sub_i, Ci_sub_j=Ci_sub_j, Cj_sub_j=Cj_sub_j, Ck_sub_j=Ck_sub_j, Ci_sub_k=Ci_sub_k, Cj_sub_k=Cj_sub_k, Ck_sub_k=Ck_sub_k, Qij_singleNum_sub_i=Qij_singleNum_sub_i, Cij_singleNum_sub_i=Cij_singleNum_sub_i, Cik_singleNum_sub_i=Cik_singleNum_sub_i, Cijk_not_y_sub_i=Cijk_not_y_sub_i, Cijk_pair_sub_i=Cijk_pair_sub_i, Cijk_rates_sub_i=Cijk_rates_sub_i, Cijk_rates_sub_i_t=Cijk_rates_sub_i_t, Cjik_rates_sub_j=Cjik_rates_sub_j, Cjik_rates_sub_j_t=Cjik_rates_sub_j_t, Ckij_rates_sub_k=Ckij_rates_sub_k, Ckij_rates_sub_k_t=Ckij_rates_sub_k_t, uE_buff=uE_buff, uE_buffs=uE_buffs, u0_buff=u0_buff, u0_buffs=u0_buffs, total_loss_vec=total_loss_vec, term1_vec=term1_vec, term2_vec=term2_vec, term3_vec=term3_vec, term4_vec=term4_vec, r_ui=r_ui)
	buff = (uE_buff=uE_buff, uE_buffs=uE_buffs, u0_buff=u0_buff, u0_buffs=u0_buffs, total_loss_vec=total_loss_vec, term1_vec=term1_vec, term2_vec=term2_vec, term3_vec=term3_vec, term4_vec=term4_vec, r_ui=r_ui)
	#p_orig = (n=n, params=params, p_indices=p_indices, buff=buff)
	p_orig = (n=n, params=params, p_indices=p_indices)
	p = p_orig
	
	# Setup the E vector
	uE = repeat([0.0], n)
	max_t = root_age_mult*trdf[tr.root,:node_age]
	Es_tspan = (0.0, max_t) # 110% of tree root age
	#by_t = max_t / 10.0
	#Es_tspan = collect(0.0:by_t:max_t)
	#p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, uE=uE)

	#######################################################
	# Downpass with ClaSSE
	#######################################################
	# Solve for the Ds
	du = repeat([0.0], n)
	u0 = repeat([0.0], n)
	u0[2] = 1.0  # Starting likelihood
	#tspan = (0.0, 2.0*trdf[tr.root,:node_age]) # 110% of tree root age
	current_nodeIndex = 1
	res = construct_Res(tr, n)
	
	res.likes_at_each_nodeIndex_branchTop
	for i in 1:tr.numTaxa
		# [:] avoids creating a linked reference
		res.likes_at_each_nodeIndex_branchTop[tipnodes[i]] = u0[:];
		res.normlikes_at_each_nodeIndex_branchTop[tipnodes[i]] = u0[:] / sum(u0[:]);
	end
	#res.likes_at_each_nodeIndex_branchTop[6] = u0;
	res.likes_at_each_nodeIndex_branchTop[current_nodeIndex]

	# Updates res
	res_orig = res
	res_orig.likes_at_each_nodeIndex_branchTop

	solver_options = construct_SolverOpt()
	solver_options.solver=CVODE_BDF(linear_solver=:GMRES) # requires Sundials
	solver_options.save_everystep = true		# false produced pathological interpolation 
																					# for lsoda, Tsit5; GMRES worked either way
	solver_options.abstol = 1.0e-6
	solver_options.reltol = 1.0e-6
	
	# Save some basic inputs
	numtips = sum(trdf[!,:nodeType] .== "tip")
	numstates = length(states_list)
	statenums = collect(1:numstates)
	observed_statenums = collect(repeat([0], numtips))

	# The _froms and _tos are Vectors of Ints, i.e. starting and ending area numbers
	# (they are NOT in lists; this is to avoid loops-within-loops)
	d_froms = Vector{Int64}(undef, 0)
	d_tos = Vector{Int64}(undef, 0)
	d_drows = Vector{Int64}(undef, 0)
	for i in 1:length(d_rows)
		starting_areas = states_list[Qarray_ivals[d_rows[i]]]
		ending_area = gains[d_rows[i]]
		for j in 1:length(starting_areas)
			push!(d_froms, starting_areas[j])
			push!(d_tos, ending_area[1])
			push!(d_drows, d_rows[i])
		end
	end
	
	# The _froms and _tos are Vectors of Ints, i.e. starting and ending area numbers
	# (they are NOT in lists; this is to avoid loops-within-loops)
	a_froms = Vector{Int64}(undef, 0)
	a_tos = Vector{Int64}(undef, 0)
	a_arows = Vector{Int64}(undef, 0)
	for i in 1:length(a_rows)
		starting_areas = states_list[Qarray_ivals[a_rows[i]]]
		ending_area = gains[a_rows[i]]
		for j in 1:length(starting_areas)
			push!(a_froms, starting_areas[j])
			push!(a_tos, ending_area[1])
			push!(a_arows, a_rows[i])
		end
	end
	
	j_froms = Vector{Int64}(undef, 0)
	j_tos = Vector{Int64}(undef, 0)
	j_jrows = Vector{Int64}(undef, 0)  # repeats of j_rows, for when there are multiple starting areas
	j_numdispersals = Vector{Float64}(undef, 0)
	for i in 1:length(j_rows)
		starting_areas = states_list[Carray.Carray_ivals[j_rows[i]]]
		#ending_area = gains[j_rows[i]]
		ending_area = states_list[Carray.Carray_kvals[j_rows[i]]][1] # NOTE that we are taking only the 1st area, if there are 2
		for j in 1:length(starting_areas)
			push!(j_froms, starting_areas[j])
			push!(j_tos, ending_area)
			push!(j_jrows, j_rows[i])
			# Add the number of possible dispersals
			push!(j_numdispersals, 1.0*length(starting_areas)*length(ending_area))
		end
	end
	
	# Minimum step size for interpolation
	# (We will eventually run the interpolators at all node dates; but probably we 
	#  should have a minimum step size as well, especially for long branches etc.
	min_stepsize = 1.0
	
	
	setup = (tree_height=tree_height, area_names=area_names, areas_list=areas_list, states_list=states_list, txt_states_list=txt_states_list, max_range_size=max_range_size, include_null_range=include_null_range, root_age_mult=root_age_mult, statenums=statenums, observed_statenums=observed_statenums, numtips=numtips, fossil_TF=fossil_TF, direct_TF=direct_TF, numstates=numstates, numareas=total_numareas, area_of_areas=area_of_areas, dmat_base=dmat_base, dmat=dmat, dmat_t=dmat_t, jmat_base=jmat_base, jmat=jmat, jmat_t=jmat_t, amat_base=amat_base, amat=amat, amat_t=amat_t, elist=elist, elist_base=elist_base, elist_t=elist_t,  dispersal_multipliers_mat=dispersal_multipliers_mat, distmat=distmat, envdistmat=envdistmat, distmat2=distmat2, distmat3=distmat3, maxent01=maxent01, bmo_rows=bmo_rows, d_rows=d_rows, d_froms=d_froms, d_tos=d_tos, d_drows=d_drows, a_rows=a_rows, a_froms=a_froms, a_tos=a_tos, a_arows=a_arows, e_rows=e_rows, gains=gains, losses=losses, j_rows=j_rows, j_froms=j_froms, j_tos=j_tos, j_jrows=j_jrows, j_numdispersals=j_numdispersals, v_rows=v_rows, vicdist_base=vicdist_base, vicdist=vicdist, vicdist_t=vicdist_t, s_rows=s_rows, mu_func=mu_func, max_extinction_rate=max_extinction_rate, multi_area_ranges_have_zero_mu=multi_area_ranges_have_zero_mu, min_stepsize=min_stepsize)
	
	# Scratch spaces for the 4 sums of the SSE calculations
	terms = repeat([0.0], 4)
	
	#p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, prob=prob_Es_v5, sol_Es_v5=sol_Es_v5, uE=uE)
	p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, buff=buff, uE=uE, terms=terms)
	
	
	
	inputs = (setup=setup, res=res, trdf=trdf, bmo=bmo, files=files, solver_options=solver_options, p_Ds_v5=p_Ds_v5, Es_tspan=Es_tspan)
	# Parse the geography as well!  This updates inputs.res
	inputs = Parsers.tipranges_to_tiplikes(inputs, geog_df; fossils_older_than=fossils_older_than);

	# Update the p_Ds_v5, based on the bmo
	p_Ds_v5_updater_v1!(p_Ds_v5, inputs);
	# Update the inputs, based on the inputs.bmo-updated p_Ds_v5
	inputs = (setup=setup, res=res, trdf=trdf, bmo=bmo, files=files, solver_options=solver_options, p_Ds_v5=p_Ds_v5, Es_tspan=Es_tspan)


	"""
	res = inputs.res
	trdf = inputs.trdf
	solver_options = inputs.solver_options
	p_Ds_v5 = inputs.p_Ds_v5
	
	(setup, res, trdf, bmo, files, solver_options, p_Ds_v5, Es_tspan) = inputs
	"""
	
	return inputs
end # End function setup_DEC_SSE2







# Set up a DEC-like model for numareas areas
# (numstates = (2^numareas)-1
# Will calculate Es over 120% of root depth.

"""
numareas = 2
max_range_size=2
include_null_range=false

Qmat = setup_DEC_DEmat(areas_list, states_list, dmat, elist, amat; allowed_event_types=["d","e"])
"""
function setup_DEC_SSE(numareas=2, tr=readTopology("((chimp:1,human:1):1,gorilla:2);"); root_age_mult=1.5, max_range_size=NaN, include_null_range=false, in_params=NaN)
	#numareas=2
	#tr=readTopology("((chimp:1,human:1):1,gorilla:2);")
	areas_list = collect(1:numareas)
	total_numareas = length(areas_list)
	
	type_string = string(typeof(in_params))
	if (startswith(type_string, "NamedTuple") == false) && (PhyloBits.TrUtils.isnan2(in_params) == true)
		in_params = (birthRate=0.2, deathRate=0.0, d_val=0.0, e_val=0.0, a_val=0.0, j_val=0.0)
	end
	
	# Check if max_range_size=NaN
	type_string = string(typeof(max_range_size))
	if (startswith(type_string, "NamedTuple") == false) && (isnan(max_range_size) == true)
		max_range_size = numareas
	end
	
	states_list = areas_list_to_states_list(areas_list, max_range_size, include_null_range)
	n = length(states_list)

	
	res = construct_Res(tr, n)
	rootnodenum = tr.root
	trdf = prt(tr; rootnodenum=rootnodenum)
	tipnodes = trdf[!,1][trdf[!,10].=="tip"]
	
	birthRate = in_params.birthRate
	deathRate = in_params.deathRate
	
	d_val = in_params.d_val
	e_val = in_params.e_val
	a_val = in_params.a_val
	j_val = in_params.j_val
	
	dmat=reshape(repeat([1.0], (length(areas_list)^2)), (length(areas_list),length(areas_list)))
	amat=reshape(repeat([1.0], (length(areas_list)^2)), (length(areas_list),length(areas_list)))
	elist = repeat([1.0], length(areas_list))
	
	dmat = d_val .* dmat
	elist = e_val .* elist
	amat = a_val .* amat
	
	
	Qmat = setup_DEC_DEmat(areas_list, states_list, dmat, elist, amat; allowed_event_types=["d","e"])
	Qarray_ivals = Qmat.Qarray_ivals
	Qarray_jvals = Qmat.Qarray_jvals
	Qij_vals = Qmat.Qij_vals
	Qij_vals_t = Qmat.Qij_vals_t
	Qarray_event_types = Qmat.Qarray_event_types
	
	prtQ(Qmat)

	Cparams = default_Cparams()
	
	Cparams.j = j_val
	wt = (3.0 - j_val) / 3.0
	Cparams.y = wt
	Cparams.s = wt
	Cparams.v = wt
	Cparams
	
	maxent_constraint_01 = 0.0
	maxent01symp = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
	maxent01sub = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
	maxent01jump = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
	maxent_constraint_01 = 0.0
	maxent01vic = relative_probabilities_of_vicariants(total_numareas, maxent_constraint_01)
	maxent01 = (maxent01symp=maxent01symp, maxent01sub=maxent01sub, maxent01vic=maxent01vic, maxent01jump=maxent01jump)
	Carray = setup_DEC_Cmat(areas_list, states_list, maxent01, Cparams)

	# Possibly varying parameters
	# Set up mu (extinction) rates, manually
	mu_vals = repeat([deathRate], n)
	# Sampling rates
	psi_vals = repeat([0.0], n)
	
	# Get the DEC weights and per-event weights, then multiply per-event weights by birthRate
	params = (mu_vals=mu_vals, psi_vals=psi_vals, Qij_vals=Qmat.Qij_vals, Cijk_weights=Carray.Cijk_weights, Cijk_probs=Carray.Cijk_probs, Cijk_rates=birthRate .* Carray.Cijk_probs, Cijk_vals=birthRate .* Carray.Cijk_vals, row_weightvals=Carray.row_weightvals)
	
	# Indices for the parameters (events in a sparse anagenetic or cladogenetic matrix)
	p_indices = (Qarray_ivals=Qmat.Qarray_ivals, Qarray_jvals=Qmat.Qarray_jvals, Qarray_event_types=Qmat.Qarray_event_types, Carray_ivals=Carray.Carray_ivals, Carray_jvals=Carray.Carray_jvals, Carray_kvals=Carray.Carray_kvals, Carray_pair=Carray.Carray_pair, Carray_event_types=Carray.Carray_event_types)

	# True/False statements by index
	# The calculation of dEi and dDi for state i involves many
	# ==i and !=i operations across Q and C. These only need to be 
	# done once per problem (may or may not save time to 
	# pre-calculate).
	# 
	# Pre-allocating the Carray_ivals .== i, Qarray_jvals[Qarray_ivals .== i
	# Reduces GC (Garbage Collection) from 40% to ~5%
	# 10+ times speed improvement (!)
	Qi_eq_i = Any[]
	Qj_eq_j = Any[]
	Ci_eq_i = Any[]
	Cj_eq_j = Any[]

	Qi_sub_i = Any[]
	Qj_sub_i = Any[]
	Qi_sub_j = Any[]

	Qij_vals_sub_i = Any[]
	Qij_vals_sub_i_t = Any[]
	Qji_vals_sub_j = Any[]
	Qji_vals_sub_j_t = Any[]
	
	# These are the (e.g.) j state-indices (left descendant) when the ancestor==state i
	Ci_sub_i = Any[]
	Cj_sub_i = Any[]
	Ck_sub_i = Any[]

	Ci_sub_j = Any[] # uppass		Carray_ivals[Carray_jvals .== j]
	Cj_sub_j = Any[] # uppass		Carray_jvals[Carray_jvals .== j]
	Ck_sub_j = Any[] # uppass		Carray_kvals[Carray_jvals .== j]

	Cijk_not_y_sub_i = Any[]
	Cijk_pair_sub_i = Any[]
	Cijk_rates_sub_i = Any[]

	Cjik_rates_sub_j = Any[] # uppass
	#Cjik_rates_sub_k = Any[] # uppass; not needed as we reverse i,k

	
	# Set up the p_TFs & subs (where anc==i)
	# The push! operation may get slow at huge n
	for i in 1:n
		push!(Qi_eq_i, Qmat.Qarray_ivals .== i)									# list of TF lists for anc==i
		push!(Qj_eq_j, Qmat.Qarray_jvals .== i)									# list of TF lists for anc==i
		push!(Qi_sub_i, Qmat.Qarray_ivals[Qarray_ivals .== i])	# list of i's lists for anc==i
		push!(Qj_sub_i, Qmat.Qarray_jvals[Qarray_ivals .== i])	# list of j's lists for anc==i
		push!(Qi_sub_j, Qmat.Qarray_ivals[Qarray_jvals .== i])	# list of i's lists for anc==j # uppass

		push!(Qij_vals_sub_i, Qmat.Qij_vals[Qarray_ivals .== i])	# list of Qij rates lists for anc==i
		push!(Qij_vals_sub_i_t, Qmat.Qij_vals[Qarray_ivals .== i])	# list of Qij rates lists for anc==i
		push!(Qji_vals_sub_j, Qmat.Qij_vals[Qarray_jvals .== i])	# list of Qij rates lists for anc==i
		push!(Qji_vals_sub_j_t, Qmat.Qij_vals[Qarray_jvals .== i])	# list of Qij rates lists for anc==i

		push!(Ci_eq_i, Carray.Carray_ivals .== i)								# list of TF lists for anc==i
		push!(Cj_eq_j, Carray.Carray_jvals .== i)								# list of TF lists for anc==i
		push!(Ci_sub_i, Carray.Carray_ivals[Carray.Carray_ivals .== i]) # list of i's lists for anc==i
		push!(Cj_sub_i, Carray.Carray_jvals[Carray.Carray_ivals .== i]) # list of j's lists for anc==i
		push!(Ck_sub_i, Carray.Carray_kvals[Carray.Carray_ivals .== i]) # list of k's lists for anc==i
		
		# uppass
		push!(Ci_sub_j, Carray.Carray_ivals[Carray.Carray_jvals .== i]) # list of j's lists for anc==j
		push!(Cj_sub_j, Carray.Carray_jvals[Carray.Carray_jvals .== i]) # list of j's lists for anc==j
		push!(Ck_sub_j, Carray.Carray_kvals[Carray.Carray_jvals .== i]) # list of k's lists for anc==j

		push!(Cijk_not_y_sub_i, Carray.Carray_event_types[Carray.Carray_ivals .== i] .!= "y")	# gives true if not "y"
		push!(Cijk_pair_sub_i, Carray.Carray_pair[Carray.Carray_ivals .== i])	# list of Cijk rates lists for anc==i
		push!(Cijk_rates_sub_i, Carray.Cijk_rates[Carray.Carray_ivals .== i])	# list of Cijk rates lists for anc==i
		push!(Cjik_rates_sub_j, Carray.Cijk_rates[Carray.Carray_jvals .== i])	# list of Cijk rates lists for anc==j # Uppass
	end

	# Convert the pair of indices into single-number indices of matrix A
	# Matrix indexes go down the columns first, then rows
	Qij_singleNum_sub_i = convert_is_js_to_single_index(Qi_sub_i, Qj_sub_i, n)
	Cij_singleNum_sub_i = convert_is_js_to_single_index(Ci_sub_i, Cj_sub_i, n)
	Cik_singleNum_sub_i = convert_is_js_to_single_index(Ci_sub_i, Ck_sub_i, n)
	

	
	# Inputs to the Es calculation
	# Inputs to the Es calculation
	p_TFs = (Qi_eq_i=Qi_eq_i, Qj_eq_j=Qj_eq_j, Ci_eq_i=Ci_eq_i, Cj_eq_j=Cj_eq_j, Qi_sub_i=Qi_sub_i, Qj_sub_i=Qj_sub_i, Qi_sub_j=Qi_sub_j, Qij_vals_sub_i=Qij_vals_sub_i, Qji_vals_sub_j=Qji_vals_sub_j, Ci_sub_i=Ci_sub_i, Cj_sub_i=Cj_sub_i, Ck_sub_i=Ck_sub_i, Ci_sub_j=Ci_sub_j, Cj_sub_j=Cj_sub_j, Ck_sub_j=Ck_sub_j, Qij_singleNum_sub_i=Qij_singleNum_sub_i, Cij_singleNum_sub_i=Cij_singleNum_sub_i, Cik_singleNum_sub_i=Cik_singleNum_sub_i, Cijk_not_y_sub_i=Cijk_not_y_sub_i, Cijk_pair_sub_i=Cijk_pair_sub_i, Cijk_rates_sub_i=Cijk_rates_sub_i, Cjik_rates_sub_j=Cjik_rates_sub_j)
	p_orig = (n=n, params=params, p_indices=p_indices)
	p = p_orig
	
	# Setup the E vector
	uE = repeat([0.0], n)
	max_t = root_age_mult*trdf[tr.root,:node_age]
	Es_tspan = (0.0, max_t) # 110% of tree root age
	#by_t = max_t / 10.0
	#Es_tspan = collect(0.0:by_t:max_t)
	#p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, uE=uE)

	#######################################################
	# Downpass with ClaSSE
	#######################################################
	# Solve for the Ds
	du = repeat([0.0], n)
	u0 = repeat([0.0], n)
	u0[2] = 1.0  # Starting likelihood
	#tspan = (0.0, 2.0*trdf[tr.root,:node_age]) # 110% of tree root age
	current_nodeIndex = 1
	res = construct_Res(tr, n)
	
	res.likes_at_each_nodeIndex_branchTop
	for i in 1:tr.numTaxa
		# [:] avoids creating a linked reference
		res.likes_at_each_nodeIndex_branchTop[tipnodes[i]] = u0[:];
		res.normlikes_at_each_nodeIndex_branchTop[tipnodes[i]] = u0[:] / sum(u0[:]);
	end
	#res.likes_at_each_nodeIndex_branchTop[6] = u0;
	res.likes_at_each_nodeIndex_branchTop[current_nodeIndex]

	# Updates res
	res_orig = res
	res_orig.likes_at_each_nodeIndex_branchTop

	solver_options = construct_SolverOpt()
	solver_options.solver=CVODE_BDF(linear_solver=:GMRES) # requires Sundials
	solver_options.save_everystep = true		# false produced pathological interpolation 
																					# for lsoda, Tsit5; GMRES worked either way
	solver_options.abstol = 1.0e-6
	solver_options.reltol = 1.0e-6
	
	# Save some basic inputs
	numtips = sum(trdf[!,:nodeType] .== "tip")
	numstates = length(states_list)
	statenums = collect(1:numstates)
	observed_statenums = collect(repeat([0], numtips))
	setup = (areas_list=areas_list, states_list=states_list, statenums=statenums, observed_statenums=observed_statenums, numtips=numtips, numstates=numstates, numareas=total_numareas)
	
	#p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, prob=prob_Es_v5, sol_Es_v5=sol_Es_v5, uE=uE)
	p_Ds_v5 = (n=n, params=params, p_indices=p_indices, p_TFs=p_TFs, uE=uE)
	
	"""
	res = inputs.res
	trdf = inputs.trdf
	solver_options = inputs.solver_options
	p_Ds_v5 = inputs.p_Ds_v5
	"""
	
	inputs = (setup=setup, res=res, trdf=trdf, solver_options=solver_options, p_Ds_v5=p_Ds_v5, Es_tspan=Es_tspan)
	
	return inputs
end # End function setup_DEC_SSE










"""
areas_list = [1,2,3]
states_list = areas_list_to_states_list(areas_list, 3, true)
predeclare_array_length=10000000
Carray2a = setup_DEC_Cmat2_OLD(areas_list, states_list)

i = 8
j = i
k = i
ancstate = states_list[i]
ancsize = length(ancstate)
lstate = states_list[j]
lsize = length(lstate)
rstate = states_list[k]
rsize = length(rstate)	

ancstate == lstate == rstate

areas_list = [1,2,3]
states_list = areas_list_to_states_list(areas_list, 3, true)
Cparams=(y=1.0,s=1.0,v=1.0,j=0.0)
total_numareas = length(areas_list)
maxent_constraint_01 = 0.0
maxent01symp = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
maxent01sub = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
maxent01jump = relative_probabilities_of_subsets(total_numareas, maxent_constraint_01)
maxent_constraint_01 = 0.5
maxent01vic = relative_probabilities_of_vicariants(total_numareas, maxent_constraint_01)
maxent01 = (maxent01symp=maxent01symp, maxent01sub=maxent01sub, maxent01vic=maxent01vic, maxent01jump=maxent01jump)
predeclare_array_length=10000000
Carray2b = setup_DEC_Cmat2_OLD(areas_list, states_list, Cparams)

"""

function setup_DEC_Cmat2_OLD(areas_list, states_list, maxent01, Cparams=default_Cparams(), dmat=reshape(repeat([1.0], (length(areas_list)^2)), (length(areas_list),length(areas_list))); predeclare_array_length=Integer(min(length(states_list)*length(states_list)*round((length(states_list)/2)), 10000000)), min_precision=1e-9)
	numareas = length(areas_list)
	numstates = length(states_list)
	
	maxent01symp = maxent01.maxent01symp
	maxent01sub = maxent01.maxent01sub
	maxent01vic = maxent01.maxent01vic
	maxent01jump = maxent01.maxent01jump
	
	# Weights
	y_wt = Cparams.y
	s_wt = Cparams.s
	v_wt = Cparams.v
	j_wt = Cparams.j
	
	# MAKE SURE the states_list is sorted by size
	range_sizes = length.(states_list)
	rangesize_diffs = collect(repeat([0.0], numstates-1))
	for i in 2:length(range_sizes)
	 rangesize_diffs[i-1] = length(states_list[i]) - length(states_list[i-1]) + 0.0
	end
	TF = rangesize_diffs .< 0
	if sum(TF) > 0
		txt = "\nSTOP ERROR in setup_DEC_Cmat2_OLD(): Your states_list is not ordered in ascending rangesize. Printing states_list:\n"
		print(txt)
		print("\nstates_list")
		print(states_list)
		error(txt)
	end
	
	
	# Pre-declare arrays
	# This contains the sum of the weights for each ancestor row
	row_weightvals = collect(repeat([0.0], numstates))
	
	# Int32 ranges from -32768 to 32767, this suggests a maximum number of states
	Carray_ivals = collect(repeat([0], predeclare_array_length))
	Carray_jvals = collect(repeat([0], predeclare_array_length))
	Carray_kvals = collect(repeat([0], predeclare_array_length))
	Cijk_weights = collect(repeat([0.0], predeclare_array_length))
	Carray_event_types = collect(repeat([""], predeclare_array_length))
	numC = 0 # counter of the number of allow cladogenesis events
	
	
	# Go through:
	# i = ancestor state index
	# j = left state index
	# k = right state index
	
	# Preallocate this vector ONCE, size = numareas * 2
	#tmp_merged_vec = repeat([0], 2*numareas)
	
	for i in 1:numstates
		ancstate = states_list[i]
		ancsize = length(ancstate)
		# Exclude the null range as an ancestor for cladogenetic range-changing events
		# (ancestor of range NULL give 0 likelihood to the observed data)
		if (ancsize == 0)
			continue
		end
		
		# Loop through left and right descendant states
		# Left states
		for j in 1:numstates
			lstate = states_list[j]
			lsize = length(lstate)
			if (lsize == 0)
				continue # go to the next j
			end
		
			# Right states
			for k in 1:numstates # We only have to do half of the possible right events;
													 # reverse each to make a pair
				rstate = states_list[k]
				rsize = length(rstate)
				if (rsize == 0)
					continue # go to the next k
				end
				
				if (y_wt > min_precision)
					# Sympatry (range-copying)
# 204:
					if (all([lsize == ancsize, rsize==ancsize, lstate==ancstate, rstate==ancstate]))

#2244					if (all([lstate==ancstate, rstate==ancstate]))
						# Check if the weight > 0.0
						# ancsize, lsize, rsize are the same so we don't have to 
						# choose the smaller daugher
						tmp_weightval = y_wt * maxent01symp[ancsize, lsize] * 1.0 * 1.0
						if tmp_weightval > min_precision
							# Record the range-copying event
							numC += 1
							Carray_event_types[numC] = "y"
							Carray_ivals[numC] = i
							Carray_jvals[numC] = j
							Carray_kvals[numC] = k
							Cijk_weights[numC] = tmp_weightval
							row_weightvals[i] += tmp_weightval
							continue
						end # end if tmp_weightval > 0.0
					end # end if (all([lsize == ancsize, rsize==ancsize, lstate==ancstate, rstate==ancstate])
				end # end if (y_wt > min_precision)
				
				# If one of the descendants is identical to the ancestor, 
				# (after we've excluded sympatry)
				# we can have jump dispersal or subset speciation
				if ( all([ancsize==rsize, ancstate==rstate]) )
					# Subset sympatry
					if (s_wt > min_precision)
						# Check for subset sympatry: lstate smaller than rstate, lstate inside rstate
						if ((lsize < rsize) && (array_in_array(lstate, rstate) == true) )
							# Check if the weight > 0.0
							# lsize is smaller by definition
							# choose the smaller daughter
							tmp_weightval = s_wt * maxent01sub[ancsize, lsize] * 1.0 * 1.0
							if tmp_weightval > min_precision
								# Record the range-copying event
								numC += 1
								Carray_event_types[numC] = "s"
								Carray_ivals[numC] = i
								Carray_jvals[numC] = j
								Carray_kvals[numC] = k
								Cijk_weights[numC] = tmp_weightval
								row_weightvals[i] += tmp_weightval

								# Same event, flip left/right descendant states
								numC += 1
								Carray_event_types[numC] = "s"
								Carray_ivals[numC] = i
								Carray_jvals[numC] = k
								Carray_kvals[numC] = j
								Cijk_weights[numC] = tmp_weightval
								row_weightvals[i] += tmp_weightval
								continue
							end # end if tmp_weightval > 0.0
						end # end if ((array_in_array(lstate, rstate) == true) && (lsize < rsize))
					end # end if (s_wt > min_precision)
					
					# Jump dispersal
					if (j_wt > min_precision)
						# If the left descendant is of size 1, & different from right, then
						# jump dispersal
						if ( (lsize == 1) && (array_in_array(lstate, rstate) == false) )
							# Historically, on analogy with other DEC cladogenesis events
							# the weight of each j event was not influenced by the number of
							# ranges of the ancestor. That is followed here. Obviously, 
							# other models could be imagined! (e.g., d events *are* influenced
							# by ancestor rangesize).
							try_jump_dispersal_based_on_dist = true
							normalize_by_number_of_dispersal_events = true
							jweight_for_cell_based_on_distances = 0.0
							if (try_jump_dispersal_based_on_dist == true)
								for anc_area in ancstate
									for left_area in lstate
										 jweight_for_cell_based_on_distances += dmat[anc_area,left_area]
									end
								end
								# Normalize by number of possible jump dispersals
								if (normalize_by_number_of_dispersal_events == true)
									jweight_for_cell_based_on_distances = jweight_for_cell_based_on_distances / (ancsize * lsize)
								end
							else
								# 
								jweight_for_cell_based_on_distances = 1.0
							end # end if (try_jump_dispersal_based_on_dist == true)
					
							# Calculate the final weight of this jump dispersal
							tmp_weightval = j_wt * maxent01jump[ancsize, lsize] * 1.0 * 1.0 * jweight_for_cell_based_on_distances
					
							if (tmp_weightval > min_precision)
								# Record the jump-dispersal event
								numC += 1
								Carray_event_types[numC] = "j"
								Carray_ivals[numC] = i
								Carray_jvals[numC] = j
								Carray_kvals[numC] = k
								Cijk_weights[numC] = tmp_weightval
								row_weightvals[i] += tmp_weightval

								# Same event, flip left/right descendant states
								numC += 1
								Carray_event_types[numC] = "j"
								Carray_ivals[numC] = i
								Carray_jvals[numC] = k
								Carray_kvals[numC] = j
								Cijk_weights[numC] = tmp_weightval
								row_weightvals[i] += tmp_weightval
								continue
							end # if (tmp_weightval > 0.0)
							# end of jump dispersal
						end # end if ( (lsize == 1) && (array_in_array(lstate, rstate) == false) )
					end # end if (j_wt > min_precision)
				end # end if ( (ancstate == rstate) )
			
				# Vicariance
				if (v_wt > min_precision)
					# Check if the combined vector equals the ancestor vector					
					#tmp_merged_vec .= repeat([0], 2*numareas)
					#combined_size = length(lstate)+length(rstate)
					
					#tmp_merged_vec[1:length(lstate)] = lstate
					#tmp_merged_vec[(length(lstate)+1):(length(lstate)+length(rstate))] = rstate
					#combined_vector = sort(tmp_merged_vec)
					if ( is_event_vicariance(ancstate, lstate, rstate) )
						smaller_range_size = min(lsize, rsize)
						tmp_weightval = v_wt * maxent01vic[ancsize,smaller_range_size] * 1.0 * 1.0
						if (tmp_weightval > min_precision)
							# Record the jump-dispersal event
							numC += 1
							Carray_event_types[numC] = "v"
							Carray_ivals[numC] = i
							Carray_jvals[numC] = j
							Carray_kvals[numC] = k
							Cijk_weights[numC] = tmp_weightval
							row_weightvals[i] += tmp_weightval
							continue
							# Same event, flip left/right descendant states
							# You won't hit it again, as k >= i
# 							numC += 1
# 							Carray_event_types[numC] = "v"
# 							Carray_ivals[numC] = i
# 							Carray_jvals[numC] = k
# 							Carray_kvals[numC] = j
# 							Cijk_weights[numC] = tmp_weightval
# 							row_weightvals[i] += tmp_weightval
						end # end if (tmp_weightval > 0.0)
					end # end if ( combined_vector == sort(ancstate) )
				end # end if ( (v>0.0) && ..
				# End of Vicariance
			end # end i (right state indices)
		end # end j (left state indices)
	end # end i (ancestor state indices)
	
	TF = Carray_event_types .!= ""
	Carray_ivals = Carray_ivals[TF]
	Carray_jvals = Carray_jvals[TF]
	Carray_kvals = Carray_kvals[TF]
	Cijk_weights = Cijk_weights[TF]
	Carray_event_types = Carray_event_types[TF]
	
	# Convert the weights to conditional event probabilities
	num_clado_events = length(Cijk_weights)
	Cijk_vals = collect(repeat([0.0], num_clado_events))
	for i in 1:length(states_list)
		TF = Carray_ivals .== i
		Cijk_vals[TF] = Cijk_weights[TF] ./ row_weightvals[i]
	end

	
	Carray = (Carray_event_types=Carray_event_types, Carray_ivals=Carray_ivals, Carray_jvals=Carray_jvals, Carray_kvals=Carray_kvals, Cijk_weights=Cijk_weights, Cijk_vals=Cijk_vals, row_weightvals=row_weightvals)
	
	"""
	# Extract the values
	Carray_event_types = Carray.Carray_event_types;
	Carray_ivals = Carray.Carray_ivals;
	Carray_jvals = Carray.Carray_jvals;
	Carray_kvals = Carray.Carray_kvals;
	Cijk_weights = Carray.Cijk_weights;
	Cijk_vals = Carray.Cijk_vals;
	row_weightvals = Carray.row_weightvals
	DataFrame(event=Carray_event_types, i=Carray_ivals, j=Carray_jvals, k=Carray_kvals, weight=Cijk_weights, prob=Cijk_vals)
	row_weightvals
	"""
	
	return Carray
end # end setup_DEC_Cmat2_OLD()










end # end module ModelLikes

