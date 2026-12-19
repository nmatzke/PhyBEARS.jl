
using Test, PhyBEARS, DataFrames

using Dates									# for e.g. Dates.now(), DateTime
using Distributed						# for e.g. @spawn
using Combinatorics					# for e.g. combinations()
using DataFrames						# for DataFrame()
using DelimitedFiles				# for readdlm()
using NLopt									# seems to be the best gradient-free, box-constrained								
using RCall									# To call R code from Julia

# List each PhyBEARS code file prefix here
using PhyloBits.TrUtils			# for e.g. numstxt_to_df()
using PhyloBits.TreeTable
using PhyBEARS.BGExample
using PhyBEARS.StateSpace
using PhyBEARS.TreePass
using PhyBEARS.SSEs
using PhyBEARS.Parsers
using PhyBEARS.ModelLikes # e.g. setup_DEC_SSE2
using PhyBEARS.Uppass

"""
# Run with:
cd(expanduser("~/GitHub/PhyBEARS.jl/test/uppass/"))
include(expanduser("phybears_M0_mr3_DEC+J_B+d=e=D_v2.jl"))
"""


setwd(expanduser("~/GitHub/PhyBEARS.jl/test/uppass/"))

# Input geography
lgdata_fn = expanduser("~/GitHub/mvdmad/03_PhyBEARS_MVDv2/phybears_DECj+B+d=e=D_M0_mr3_4max/geog.data")
geog_df = Parsers.getranges_from_LagrangePHYLIP(lgdata_fn)

# Input tree
trfn = expanduser("~/GitHub/mvdmad/03_PhyBEARS_MVDv2/phybears_DECj+B+d=e=D_M0_mr3_4max/tree.newick")
tr = readTopology(trfn)
trdf = prt(tr)

#######################################################
# BioGeoBEARS results: DEC model
#######################################################
# BioGeoBEARS DEC+J on Crypto M0_unconstrained ancstates: global optim, 3 areas max. 
# d=3e−04; e=0; j=0.0195; LnL=−261.30

# Basic tree info
numTips = sum(trdf.nodeType .== "tip")
numInternal = sum(trdf.nodeType .== "intern") + sum(trdf.nodeType .== "root")
ttl_tree_length = sum(trdf.brlen[trdf.brlen.>0.0])
#birthRate = yuleBirthRate = (numInternal-1) / ttl_tree_length
birthRate = 0.2881222156223521
d_start = 0.007450072
j_start = 0.01
x_start = -0.35954222234704347
u_start = -0.013933341749526413


##############################################
##############################################
# DEC+J ML on Crypto
##############################################
##############################################



bmo = construct_BioGeoBEARS_model_object()

bmo.init[bmo.rownames .== "d"] .= d_start
bmo.est[bmo.rownames .== "d"] .= d_start

bmo.type[bmo.rownames .== "birthRate"] .= "free"
bmo.type[bmo.rownames .== "deathRate"] .= "e"
bmo.type[bmo.rownames .== "e"] .= "d"
bmo.init[bmo.rownames .== "birthRate"] .= birthRate
bmo.est[bmo.rownames .== "birthRate"] .= birthRate
bmo.init[bmo.rownames .== "deathRate"] .= d_start
bmo.est[bmo.rownames .== "deathRate"] .= d_start
bmo.init[bmo.rownames .== "e"] .= d_start
bmo.est[bmo.rownames .== "e"] .= d_start
bmo.est[bmo.rownames .== "a"] .= 0.0
bmo.type[bmo.rownames .== "j"] .= "free"
bmo.init[bmo.rownames .== "j"] .= j_start
bmo.est[bmo.rownames .== "j"] .= j_start
numareas = 12
n = numstates_from_numareas(numareas,4,false)

# Update deathRate based on e (single-area extirpation rate)
# NOTE: This also needs a mu of 0.0 for ranges with more than 1 area
# 
# You can achieve this with an area matrix with areas of size 1.0,
# and a "u" fixed to -100.0. Thus, the e for 1 area is:
#
# 1.0 * 1.0^-100.0 = 1.0
#
# And for 2 areas, it is
# 1.0 * 2.0^-100.0 = 7.888609052210118e-31
bmo.type[bmo.rownames .== "u"] .= "fixed"
bmo.init[bmo.rownames .== "u"] .= -100.0
bmo.min[bmo.rownames .== "u"] .= -100.0
bmo.max[bmo.rownames .== "u"] .= 0.0
bmo.est[bmo.rownames .== "u"] .= -100.0
bmo.type[bmo.rownames .== "u_e"] .= "fixed" # We don't need the extirpation rate to be 0 for large ranges
bmo.init[bmo.rownames .== "u_e"] .= u_start
bmo.est[bmo.rownames .== "u_e"] .= u_start
bmo



# CHANGE PARAMETERS BEFORE E INTERPOLATOR
max_range_size = 4 # replaces any background max_range_size=1
inputs = setup_DEC_SSE2(numareas, tr, geog_df; root_age_mult=2.5, max_range_size=max_range_size, include_null_range=false, bmo=bmo);
(setup, res, trdf, bmo, files, solver_options, p_Es_v5, Es_tspan) = inputs;
p_Ds_v5 = inputs.p_Ds_v5;

lower = bmo.min[bmo.type .== "free"]
upper = bmo.max[bmo.type .== "free"]
pars = bmo.est[bmo.type .== "free"]
parnames = bmo.rownames[bmo.type .== "free"]
#bmo_updater_v1!(inputs.bmo) # works but doesn't update deathRate etc.
bmo_updater_v2(inputs.bmo, inputs.setup.bmo_rows) # works

# Set up DEC ML search
pars = bmo.est[bmo.type .== "free"]
func = x -> func_to_optimize_v7(x, parnames, inputs, p_Ds_v5; returnval="lnL", printlevel=1)
#pars = [0.01, 0.01, 0.01]
pars = [d_start, j_start, birthRate]

func(pars)
function func2(pars, dummy_gradient!)
	return func(pars)
end # END function func2(pars, dummy_gradient!)

skip="""
#######################################################
# Best optimizer found in Julia so far - NLopt
#######################################################
using NLopt
func(pars)
opt = NLopt.Opt(:LN_BOBYQA, length(pars))
ndims(opt)
opt.algorithm
algorithm_name(opt::Opt)
opt.min_objective = func2
opt.lower_bounds = lower::Union{AbstractVector,Real}
opt.upper_bounds = upper::Union{AbstractVector,Real}
opt.lower_bounds
opt.upper_bounds
opt.ftol_abs = 0.001 # tolerance on log-likelihood
(optf,optx,ret) = NLopt.optimize!(opt, pars)
#######################################################
# BioGeoBEARS DEC+J on Crypto M0_unconstrained ancstates: global optim, 3 areas max. 
# d=3e−04; e=0; j=0.0195; LnL=−261.30

# NLopt: matches!
# d=0.0003,	e=0.0,	j=0.01972,	Julia_sum_lq=-944.8157, rootstates_lnL=-8.3781,	Julia_total_lnLs1=-953.1938, bgb_lnL=-261.301


# Get the inputs & res:
pars = optx
""" # END skip
inputs.bmo.est[inputs.bmo.type .== "free"] .= pars
#bmo_updater_v1!(inputs.bmo) # works but doesn't update deathRate etc.
bmo_updater_v2(inputs.bmo, inputs.setup.bmo_rows) # works
p_Ds_v5_updater_v1!(p_Es_v5, inputs);
# SEE runtests_ClaSSE_tree_n13_DECj_WORKS.jl
# save_everystep_EQ_false_CAN_MATTER_EVEN_ON_THE_Ds
#inputs.solver_options.save_everystep=false # CAN PRODUCE A -20.9 vs. -20.6 difference!
inputs.solver_options.save_everystep=true	# WORKS!! Can make a difference EVEN ON THE Ds!!

# Solve the Es
print("\nSolving the Es once, for the whole tree timespan...")
prob_Es_v5 = DifferentialEquations.ODEProblem(parameterized_ClaSSE_Es_v7_simd_sums, p_Es_v5.uE, Es_tspan, p_Es_v5);
# This solution is an interpolator
sol_Es_v5 = solve(prob_Es_v5, solver_options.solver, save_everystep=true, abstol=solver_options.abstol, reltol=solver_options.reltol);
Es_interpolator = sol_Es_v5;
p_Ds_v7 = (n=p_Es_v5.n, params=p_Es_v5.params, p_indices=p_Es_v5.p_indices, p_TFs=p_Es_v5.p_TFs, uE=p_Es_v5.uE, terms=p_Es_v5.terms, sol_Es_v5=sol_Es_v5);

(total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL) = iterative_downpass_nonparallel_ClaSSE_v7!(res; trdf=trdf, p_Ds_v7=p_Ds_v7, solver_options=inputs.solver_options, max_iterations=10^6, return_lnLs=true)


#######################################################
# Calculate ancestral range probabilities under the PhyBEARS DEC model,
# ML parameters
#######################################################

# (updates the "res" results object)
uppass_ancstates_v7!(res, trdf, p_Ds_v7, solver_options; use_Cijk_rates_t=false)





#######################################################
# 2026-12-17_test
# Node 1: likelihoods at top:
round.(res.likes_at_each_nodeIndex_branchTop[1],digits=0)
tiplikes = res.likes_at_each_nodeIndex_branchTop[1]
botlikes = res.likes_at_each_nodeIndex_branchBot[1]

current_nodeIndex = 1
solver_options.abstol = 1.0e-12
solver_options.reltol = 1.0e-12
solver_options.solver = Vern9()
tspan =  [tr.edge[1].length, 0]
#tspan =  [0, tr.edge[1].length]
u0 = botlikes
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp0a = sol_Ds(0)
tiplikes_from_botlikes_tmp0a_normed = tiplikes_from_botlikes_tmp0a ./ sum(tiplikes_from_botlikes_tmp0a)


u0 = botlikes ./ sum(botlikes)
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp0b = sol_Ds(tr.edge[1].length)
tiplikes_from_botlikes_tmp0b_normed = tiplikes_from_botlikes_tmp0b ./ sum(tiplikes_from_botlikes_tmp0b)

# Changed, ignore
"""
#######################################################
include(expanduser("/GitHub/PhyBEARS.jl/test/uppass/uppass_tmp1.jl"))
u0 = botlikes
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp1(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp1a = sol_Ds(0)
tiplikes_from_botlikes_tmp1a_normed = tiplikes_from_botlikes_tmp1a ./ sum(tiplikes_from_botlikes_tmp1a)

u0 = botlikes ./ sum(botlikes)
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp1(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp1b = sol_Ds(0)
tiplikes_from_botlikes_tmp1b_normed = tiplikes_from_botlikes_tmp1b ./ sum(tiplikes_from_botlikes_tmp1b)

Rcbind(tiplikes_from_botlikes_tmp1a[1:10], tiplikes_from_botlikes_tmp1b[1:10])
Rcbind(tiplikes_from_botlikes_tmp1a_normed[1:10], tiplikes_from_botlikes_tmp1b_normed[1:10])
#######################################################

#######################################################
include(expanduser("/GitHub/PhyBEARS.jl/test/uppass/uppass_tmp2.jl"))
u0 = botlikes
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp2(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp2a = sol_Ds(0)
tiplikes_from_botlikes_tmp2a_normed = tiplikes_from_botlikes_tmp2a ./ sum(tiplikes_from_botlikes_tmp2a)

u0 = botlikes ./ sum(botlikes)
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp2(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp2b = sol_Ds(0)
tiplikes_from_botlikes_tmp2b_normed = tiplikes_from_botlikes_tmp2b ./ sum(tiplikes_from_botlikes_tmp2b)

Rcbind(tiplikes_from_botlikes_tmp2a[1:10], tiplikes_from_botlikes_tmp2b[1:10])
Rcbind(tiplikes_from_botlikes_tmp2a_normed[1:10], tiplikes_from_botlikes_tmp2b_normed[1:10])
#######################################################

#######################################################
include(expanduser("/GitHub/PhyBEARS.jl/test/uppass/uppass_tmp3.jl"))
u0 = botlikes
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp3(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp3a = sol_Ds(0)
tiplikes_from_botlikes_tmp3a_normed = tiplikes_from_botlikes_tmp3a ./ sum(tiplikes_from_botlikes_tmp3a)

u0 = botlikes ./ sum(botlikes)
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp3(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp3b = sol_Ds(0)
tiplikes_from_botlikes_tmp3b_normed = tiplikes_from_botlikes_tmp3b ./ sum(tiplikes_from_botlikes_tmp3b)

Rcbind(tiplikes_from_botlikes_tmp3a[1:10], tiplikes_from_botlikes_tmp3b[1:10])
Rcbind(tiplikes_from_botlikes_tmp3a_normed[1:10], tiplikes_from_botlikes_tmp3b_normed[1:10])
#######################################################
"""
#######################################################
include(expanduser("/GitHub/PhyBEARS.jl/test/uppass/uppass_tmp4.jl"))
u0 = botlikes
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp4(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp4a = sol_Ds(0)
tiplikes_from_botlikes_tmp4a_normed = tiplikes_from_botlikes_tmp4a ./ sum(tiplikes_from_botlikes_tmp4a)

u0 = botlikes ./ sum(botlikes)
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp4(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp4b = sol_Ds(0)
tiplikes_from_botlikes_tmp4b_normed = tiplikes_from_botlikes_tmp4b ./ sum(tiplikes_from_botlikes_tmp4b)

Rcbind(tiplikes_from_botlikes_tmp4a[1:10], tiplikes_from_botlikes_tmp4b[1:10])
Rcbind(tiplikes_from_botlikes_tmp4a_normed[1:10], tiplikes_from_botlikes_tmp4b_normed[1:10])
#######################################################

#######################################################
include(expanduser("/GitHub/PhyBEARS.jl/test/uppass/uppass_tmp5.jl"))
u0 = botlikes
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp5(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp5a = sol_Ds(0)
tiplikes_from_botlikes_tmp5a_normed = tiplikes_from_botlikes_tmp5a ./ sum(tiplikes_from_botlikes_tmp5a)

u0 = botlikes ./ sum(botlikes)
(tmp_threadID, sol_Ds, spawned_nodeIndex, calc_start_time) = branchOp_ClaSSE_Ds_v7_FWD_tmp5(current_nodeIndex, res; u0, tspan, p_Ds_v7, solver_options=solver_options);
tiplikes_from_botlikes_tmp5b = sol_Ds(0)
tiplikes_from_botlikes_tmp5b_normed = tiplikes_from_botlikes_tmp5b ./ sum(tiplikes_from_botlikes_tmp5b)

Rcbind(tiplikes_from_botlikes_tmp5a[1:10], tiplikes_from_botlikes_tmp5b[1:10])
Rcbind(tiplikes_from_botlikes_tmp5a_normed[1:10], tiplikes_from_botlikes_tmp5b_normed[1:10])
#######################################################


Rcbind(tiplikes_from_botlikes_tmp0a[1:10], 
tiplikes_from_botlikes_tmp0b[1:10], 
tiplikes_from_botlikes_tmp0a_normed[1:10], tiplikes_from_botlikes_tmp0b_normed[1:10])
Rcbind(tiplikes_from_botlikes_tmp1a[1:10], 
tiplikes_from_botlikes_tmp1b[1:10], 
tiplikes_from_botlikes_tmp1a_normed[1:10], tiplikes_from_botlikes_tmp1b_normed[1:10])
Rcbind(tiplikes_from_botlikes_tmp2a[1:10], 
tiplikes_from_botlikes_tmp2b[1:10], 
tiplikes_from_botlikes_tmp2a_normed[1:10], tiplikes_from_botlikes_tmp2b_normed[1:10])
Rcbind(tiplikes_from_botlikes_tmp3a[1:10],
tiplikes_from_botlikes_tmp3b[1:10],
tiplikes_from_botlikes_tmp3a_normed[1:10], tiplikes_from_botlikes_tmp3b_normed[1:10])
Rcbind(tiplikes_from_botlikes_tmp4a[1:10], 
tiplikes_from_botlikes_tmp4b[1:10],
tiplikes_from_botlikes_tmp4a_normed[1:10], tiplikes_from_botlikes_tmp4b_normed[1:10])


x=Rcbind(tiplikes_from_botlikes_tmp0a[1:10], 
tiplikes_from_botlikes_tmp0b[1:10], 
tiplikes_from_botlikes_tmp0a_normed[1:10], tiplikes_from_botlikes_tmp0b_normed[1:10],
tiplikes_from_botlikes_tmp1a[1:10], 
tiplikes_from_botlikes_tmp1b[1:10], 
tiplikes_from_botlikes_tmp1a_normed[1:10], tiplikes_from_botlikes_tmp1b_normed[1:10],
tiplikes_from_botlikes_tmp2a[1:10], 
tiplikes_from_botlikes_tmp2b[1:10], 
tiplikes_from_botlikes_tmp2a_normed[1:10], tiplikes_from_botlikes_tmp2b_normed[1:10], 
tiplikes_from_botlikes_tmp3a[1:10], 
tiplikes_from_botlikes_tmp3b[1:10],
tiplikes_from_botlikes_tmp3a_normed[1:10], tiplikes_from_botlikes_tmp3b_normed[1:10],
tiplikes_from_botlikes_tmp4a[1:10], 
tiplikes_from_botlikes_tmp4b[1:10],
tiplikes_from_botlikes_tmp4a_normed[1:10], tiplikes_from_botlikes_tmp4b_normed[1:10],
tiplikes_from_botlikes_tmp5a[1:10], 
tiplikes_from_botlikes_tmp5b[1:10],
tiplikes_from_botlikes_tmp5a_normed[1:10], tiplikes_from_botlikes_tmp5b_normed[1:10]);

x[:,1:10]
x[:,11:20]



Rcbind(tiplikes_from_botlikes_tmp0a[1:10], 
tiplikes_from_botlikes_tmp0b[1:10], 
tiplikes_from_botlikes_tmp0a_normed[1:10], tiplikes_from_botlikes_tmp0b_normed[1:10],
tiplikes_from_botlikes_tmp4a[1:10], 
tiplikes_from_botlikes_tmp4b[1:10],
tiplikes_from_botlikes_tmp4a_normed[1:10], tiplikes_from_botlikes_tmp4b_normed[1:10],
tiplikes_from_botlikes_tmp5a[1:10], 
tiplikes_from_botlikes_tmp5b[1:10],
tiplikes_from_botlikes_tmp5a_normed[1:10], tiplikes_from_botlikes_tmp5b_normed[1:10])


x=Rcbind(tiplikes_from_botlikes_tmp0a[1:10], 
tiplikes_from_botlikes_tmp0b[1:10], 
tiplikes_from_botlikes_tmp0a_normed[1:10], tiplikes_from_botlikes_tmp0b_normed[1:10],
tiplikes_from_botlikes_tmp4a[1:10], 
tiplikes_from_botlikes_tmp5a[1:10], 
tiplikes_from_botlikes_tmp5b[1:10],
tiplikes_from_botlikes_tmp5a_normed[1:10], tiplikes_from_botlikes_tmp5b_normed[1:10])


# Output the updated res to a series of .Rdata objects that can be read in R
#######################################################
# Ancestral states estimation and plotting
#######################################################
resDECj_BD = deepcopy(inputs.res);
geogfn = lgdata_fn
lnLs_tuple = (total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL, total_loglikelihood=bgb_lnL)
optim_result = build_optim_result(opt, optf, optx, ret)
juliaRes_to_Rdata(inputs.res, trdf, inputs, lnLs_tuple, optim_result, geogfn, trfn; outwd=getwd(), outfns=NaN)
resDECj_BD_archive = deepcopy((inputs.res, inputs, lnLs_tuple, optim_result, geogfn, trfn));
"""
# Then run, in R:
"""
# (NOTE: NO COMMENTS are allowed *after* R commands, in the same line)
# $ -- This changes the Julia window to an R window
using RCall

# Load the R string WITHOUT dollar-sign symbols (using pipes instead), then replace
rstring = """
library(ape)
library(cladoRcpp)
library(diversitree)
library(BioGeoBEARS)
wd = "~/GitHub/mvdmad/03_PhyBEARS_MVDv2/phybears_DECj+B+d=e=D_M0_mr3_4max/"  # CHANGE THIS
setwd(wd)
sourceall("~/GitHub/PhyBEARS.jl/Rsrc/")
res = PhyBEARS_res_to_BGB_res(outfns=NaN)
resDECj = res  # CHANGE THIS
results_object = res

trfn = res|inputs|trfn				# The pipe characters will be converted to dollar signs
geogfn = res|inputs|geogfn		# The pipe characters will be converted to dollar signs
tr = read.tree(trfn)
tipranges = getranges_from_LagrangePHYLIP(lgdata_fn=geogfn)

max_range_size = res|inputs|max_range_size
include_null_range = res|inputs|include_null_range

pdffn = "phyBEARS_Crypto2_DEC+J+B+d=e=D_M0_unconstrained_v1.pdf"  # CHANGE THIS
pdf(pdffn, height=24, width=9)
analysis_titletxt ="PhyBEARS DEC+J+B+d=e=D on Crypto M0_unconstrained"  # CHANGE THIS
results_object = res
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))

# States
res1 = plot_BioGeoBEARS_results(results_object, analysis_titletxt, addl_params=list("j"), plotwhat="text", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=FALSE, tr=tr, tipranges=tipranges)

# Pie chart
plot_BioGeoBEARS_results(results_object, analysis_titletxt, addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=FALSE, tr=tr, tipranges=tipranges)

dev.off()
cmdstr = paste("open ", pdffn, sep="")
system(cmdstr)
"""
rstring = replace(rstring, "|"=>"\$") # replacing the pipes
reval(rstring)

