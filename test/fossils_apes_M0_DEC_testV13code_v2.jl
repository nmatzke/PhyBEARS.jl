### File 2: `fossils_apes_M0_DEC_testV13code.jl` (Example & Benchmark Test Script)

# Example inference on an example tree & geography dataset
#
# Compares inference and runtime under:
# * SSE likelihood calculator v7 (constant rates through time)
# * SSE likelihood calculator v13 (flat-loop Qij/Cijk integration)
#######################################################

using Interpolations
using LinearAlgebra
using Sundials
using DifferentialEquations
using Test
using PhyloBits
using PhyloBits.TrUtils
using PhyloBits.PNreadwrite
using PhyloBits.TreeTable
using PhyBEARS
using PhyBEARS.Uppass
using PhyBEARS.Parsers
using PhyBEARS.StateSpace
using PhyBEARS.Optimizers
using DataFrames
using CSV

# Load the new v13 downpass module (adjust path if placed in src/ or test/)
include(expanduser("~/GitHub/PhyBEARS.jl/src/updown_v13.jl"))
using .TreePassV13

# Change the working directory as needed
wd = expanduser("~/GitHub/PhyBEARS.jl/test/apes_SSE/")
cd(wd)

"""
include(expanduser("~/GitHub/PhyBEARS.jl/test/apes_SSE/fossils_apes_M0_DEC_testV13code.jl"))
"""

tol = 1.0e-4



#######################################################
# DEMONSTRATES MATCHING BETWEEN BIOGEOBEARS, v7, AND v13
# ON SIMPLE great ape phylogeny, 4-STATE DEC MODEL
#######################################################
R_bgb_lnL = -4.481012

# BioGeoBEARS ancestral states under DEC+J
bgb_ancstates_AT_branchBots = [0, 0, 0, 0, NaN, 0, 0, 9.55885872371469e-14, 0.999999999997088, 1.02736516865682e-13, 2.3942137600093e-13, NaN, 0.0212357703981079, 0.0324086154040224, 0.999999999998852, 1.85939277741373e-12, 0.999999999999754, 0.999999999999244, NaN, 0.757828224601766, 0.630413600097194, 1.05227375864171e-12, 1.05227375864171e-12, 1.43663791560109e-13, 5.17042461743951e-13, NaN, 0.220936005000126, 0.337177784498784];
bgb_ancstates_AT_nodes = [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 6.42693382782259e-14, 2.27415872607374e-14, 9.55885855108166e-14, 1, 0, 1, 1, 0.757828232249181, 0.630413602214152, 1.85939274383416e-12, 0, 0, 0, 0, 0.242171767750754, 0.369586397785825, 0.999999999998045];
bgb_ancstates_AT_branchBots_df = DataFrame(reshape(bgb_ancstates_AT_branchBots, (7, 4)), :auto)
bgb_ancstates_AT_nodes_df = DataFrame(reshape(bgb_ancstates_AT_nodes, (7, 4)), :auto)

# 1. Regular Ape Tree (no fossils)
trfn = "apes_tree.newick"
tr = readTopology(trfn)
trdf = prt(tr)

lgdata_fn = "geog.data"
geog_df = Parsers.getranges_from_LagrangePHYLIP(lgdata_fn);
include_null_range = true
numareas = Rncol(geog_df) - 1
max_range_size = numareas
n = numstates_from_numareas(numareas, max_range_size, include_null_range)

bmo = construct_BioGeoBEARS_model_object();
bmo.type[bmo.rownames .== "j"] .= "fixed";
bmo.est[bmo.rownames .== "birthRate"] .= ML_yule_birthRate(tr);
bmo.est[bmo.rownames .== "deathRate"] .= 0.0;
bmo.est[bmo.rownames .== "d"] .= 0.1010557;
bmo.est[bmo.rownames .== "e"] .= 1e-12;
bmo.est[bmo.rownames .== "a"] .= 0.0;
bmo.est[bmo.rownames .== "j"] .= 0.0;
bmo.est[bmo.rownames .== "u"] .= 0.0;
bmo.est[bmo.rownames .== "x"] .= 0.0;
bmo.est[:] .= bmo_updater_v1_SLOW(bmo);

inputs = PhyBEARS.ModelLikes.setup_DEC_SSE2(numareas, tr, geog_df; root_age_mult=1.5, max_range_size=NaN, include_null_range=true, bmo=bmo);
(setup, res, trdf, bmo, files, solver_options, p_Ds_v5, Es_tspan) = inputs;

p_Es_v7 = (n=p_Ds_v5.n, params=p_Ds_v5.params, p_indices=p_Ds_v5.p_indices, p_TFs=p_Ds_v5.p_TFs, uE=p_Ds_v5.uE, terms=p_Ds_v5.terms, setup=inputs.setup, states_as_areas_lists=inputs.setup.states_list, use_distances=true, bmo=bmo);

prob_Es_v7 = DifferentialEquations.ODEProblem(PhyBEARS.SSEs.parameterized_ClaSSE_Es_v7_simd_sums, p_Es_v7.uE, Es_tspan, p_Es_v7);
sol_Es_v7 = solve(prob_Es_v7, solver_options.solver, save_everystep=solver_options.save_everystep, abstol=solver_options.abstol, reltol=solver_options.reltol);

p_Ds_v7 = (n=p_Es_v7.n, params=p_Es_v7.params, p_indices=p_Es_v7.p_indices, p_TFs=p_Es_v7.p_TFs, uE=p_Es_v7.uE, terms=p_Es_v7.terms, setup=p_Es_v7.setup, states_as_areas_lists=p_Es_v7.states_as_areas_lists, use_distances=p_Es_v7.use_distances, bmo=p_Es_v7.bmo, sol_Es_v5=sol_Es_v7);

# Warmup + timed run for v7
res_v7 = deepcopy(res)
PhyBEARS.TreePass.iterative_downpass_nonparallel_ClaSSE_v7!(res_v7; trdf=trdf, p_Ds_v7=p_Ds_v7, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)
(t_v7, iter_v7, Julia_sum_lq_v7, rootstates_lnL_v7, Julia_total_lnLs1_v7, bgb_lnL_v7) = PhyBEARS.TreePass.iterative_downpass_nonparallel_ClaSSE_v7!(res_v7; trdf=trdf, p_Ds_v7=p_Ds_v7, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)

# Warmup + timed run for v13
res_v13 = deepcopy(res)
iterative_downpass_nonparallel_ClaSSE_v13!(res_v13; trdf=trdf, p_Ds_v7=p_Ds_v13, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)
(t_v13, iter_v13, Julia_sum_lq_v13, rootstates_lnL_v13, Julia_total_lnLs1_v13, bgb_lnL_v13) = iterative_downpass_nonparallel_ClaSSE_v13!(res_v13; trdf=trdf, p_Ds_v7=p_Ds_v13, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)

println("Regular tree time: v7 = $(t_v7)s vs v13 = $(t_v13)s")

@testset "Apes DEC lnL, regular tree (v7 vs v13 vs BGB)" begin
    @test check_approx(R_bgb_lnL, bgb_lnL_v7; atol=tol)
    @test check_approx(R_bgb_lnL, bgb_lnL_v13; atol=tol)
    @test check_approx(Julia_sum_lq_v7, Julia_sum_lq_v13; atol=tol)
    @test check_approx(rootstates_lnL_v7, rootstates_lnL_v13; atol=tol)
    @test check_approx(Julia_total_lnLs1_v7, Julia_total_lnLs1_v13; atol=tol)
    @test check_approx(bgb_lnL_v7, bgb_lnL_v13; atol=tol)
end

resNF = deepcopy(res_v13);
Julia_sum_lqNF = Julia_sum_lq_v13
rootstates_lnL_NF = rootstates_lnL_v13
Julia_total_lnLs1_NF = Julia_total_lnLs1_v13
bgb_lnL_NF = bgb_lnL_v13
trdfNF = deepcopy(trdf)

# 2. Ape tree with direct ancestor
trstr = "(((chimp:1.0,(human:0.5):0.5):1.0,gorilla:2.0):1.0,orang:3.0);"
tr = readTopology(trstr)
trdf = prt(tr)

bmo = construct_BioGeoBEARS_model_object();
bmo.type[bmo.rownames .== "j"] .= "fixed";
bmo.est[bmo.rownames .== "birthRate"] .= ML_yule_birthRate(tr);
bmo.est[bmo.rownames .== "deathRate"] .= 0.0;
bmo.est[bmo.rownames .== "d"] .= 0.1010557;
bmo.est[bmo.rownames .== "e"] .= 1e-12;
bmo.est[bmo.rownames .== "a"] .= 0.0;
bmo.est[bmo.rownames .== "j"] .= 0.0;
bmo.est[bmo.rownames .== "u"] .= 0.0;
bmo.est[bmo.rownames .== "x"] .= 0.0;
bmo.est[:] .= bmo_updater_v1_SLOW(bmo);

inputs = PhyBEARS.ModelLikes.setup_DEC_SSE2(numareas, tr, geog_df; root_age_mult=1.5, max_range_size=NaN, include_null_range=true, bmo=bmo);
(setup, res, trdf, bmo, files, solver_options, p_Ds_v5, Es_tspan) = inputs;

p_Es_v7 = (n=p_Ds_v5.n, params=p_Ds_v5.params, p_indices=p_Ds_v5.p_indices, p_TFs=p_Ds_v5.p_TFs, uE=p_Ds_v5.uE, terms=p_Ds_v5.terms, setup=inputs.setup, states_as_areas_lists=inputs.setup.states_list, use_distances=true, bmo=bmo);

prob_Es_v7 = DifferentialEquations.ODEProblem(PhyBEARS.SSEs.parameterized_ClaSSE_Es_v7_simd_sums, p_Es_v7.uE, Es_tspan, p_Es_v7);
sol_Es_v7 = solve(prob_Es_v7, solver_options.solver, save_everystep=solver_options.save_everystep, abstol=solver_options.abstol, reltol=solver_options.reltol);

p_Ds_v7 = (n=p_Es_v7.n, params=p_Es_v7.params, p_indices=p_Es_v7.p_indices, p_TFs=p_Es_v7.p_TFs, uE=p_Es_v7.uE, terms=p_Es_v7.terms, setup=p_Es_v7.setup, states_as_areas_lists=p_Es_v7.states_as_areas_lists, use_distances=p_Es_v7.use_distances, bmo=p_Es_v7.bmo, sol_Es_v5=sol_Es_v7);


# Solve the Ds
(total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL) = PhyBEARS.TreePass.iterative_downpass_nonparallel_ClaSSE_v7!(res; trdf=trdf, p_Ds_v7=p_Ds_v7, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)

include(expanduser("~/GitHub/PhyBEARS.jl/src/updown_v13.jl"))

(total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL) = PhyBEARS.TreePass.iterative_downpass_nonparallel_ClaSSE_v7!(res; trdf=trdf, p_Ds_v7=p_Ds_v7, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)

# Solve the Ds - v13
(total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL) = Main.TreePassV13.iterative_downpass_nonparallel_ClaSSE_v13!(res; trdf=trdf, p_Ds_v7=p_Ds_v7, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)

(total_calctime_in_sec, iteration_number, Julia_sum_lq, rootstates_lnL, Julia_total_lnLs1, bgb_lnL) = PhyBEARS.TreePass.iterative_downpass_nonparallel_ClaSSE_v13!(res; trdf=trdf, p_Ds_v7=p_Ds_v7, solver_options=inputs.solver_options, max_iterations=10^5, return_lnLs=true)



@testset "Apes DEC lnL, tree with a direct ancestor node (v7 vs v13 vs BGB)" begin
    @test check_approx(R_bgb_lnL, bgb_lnL; atol=tol)
    @test check_approx(bgb_lnL_anc_v7, bgb_lnL; atol=tol)
    @test check_approx(Julia_sum_lq_anc_v7, Julia_sum_lq; atol=tol)
    @test check_approx(rootstates_lnL_anc_v7, rootstates_lnL; atol=tol)
    @test check_approx(Julia_total_lnLs1_anc_v7, Julia_total_lnLs1; atol=tol)

    @test check_approx(Julia_sum_lq, Julia_sum_lqNF; atol=tol)
    @test check_approx(Julia_total_lnLs1, Julia_total_lnLs1_NF; atol=tol)
    @test check_approx(rootstates_lnL, rootstates_lnL_NF; atol=tol)
    @test check_approx(bgb_lnL, bgb_lnL_NF; atol=tol)
end

# All ancestral states using existing uppass_ancstates_v7! on v13 downpass results
R_order = sort(trdf, :Rnodenums).nodeIndex
index_branchBots = [1, 8, 3, 4, 5, 6, 7]


include(expanduser("~/GitHub/PhyBEARS.jl/src/updown_v13.jl"))

uppass_ancstates_v7!(res, trdf, p_Ds_v13, solver_options; use_Cijk_rates_t=false)
uppass_ancstates_v7!(res, trdf, p_Ds_v13, solver_options; use_Cijk_rates_t=false)

res_anc_v7 = deepcopy(res)

uppass_ancstates_v13!(res, trdf, p_Ds_v13, solver_options; use_Cijk_rates_t=false)
uppass_ancstates_v13!(res, trdf, p_Ds_v13, solver_options; use_Cijk_rates_t=false)

res_anc_v13 = deepcopy(res)


df1bot = bgb_ancstates_AT_branchBots_df
df2bot = vfft(res_anc_v13.anc_estimates_at_each_nodeIndex_branchBot[R_order][index_branchBots])

df1top = bgb_ancstates_AT_nodes_df
df2top = vfft(res_anc_v13.anc_estimates_at_each_nodeIndex_branchTop[R_order][1:7])
@testset "Apes DEC ancstates, with a direct ancestor (v13 downpass + v7 uppass)" begin
@test check_approx(df1bot, df2bot; atol=tol)
@test check_approx(df1top, df2top; atol=tol)
end
uppass_ancstates_v7!(resNF, trdfNF, p_Ds_v13, solver_options; use_Cijk_rates_t=false)
R_order_NF = sort(trdfNF, :Rnodenums).nodeIndex
df1bot_NF = bgb_ancstates_AT_branchBots_df
df2bot_NF = vfft(resNF.anc_estimates_at_each_nodeIndex_branchBot[R_order_NF])
df1top_NF = bgb_ancstates_AT_nodes_df
df2top_NF = vfft(resNF.anc_estimates_at_each_nodeIndex_branchTop[R_order_NF])
@testset "Apes DEC ancstates, regular tree (v13 downpass + v7 uppass)" begin
@test check_approx(df1bot_NF, df2bot_NF; atol=tol)
@test check_approx(df1top_NF, df2top_NF; atol=tol)
end
