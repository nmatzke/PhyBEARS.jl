#######################################################
# Google AI suggested downpass code
# 2026-12-29
#######################################################

using Sundials, OrdinaryDiffEq

# ==============================================================================
# 1. DATA STRUCTURES (Flat Loops, Zero SparseMatrixCSC Overhead)
# ==============================================================================

# T: Numeric element type (Float64 for CVODE_BDF)
# S: Concrete type of the extinction interpolator (p.sol_Es_v5)
struct BranchODEParams{T, S}
    total_loss::Vector{T} # Precomputed diagonal loss: mu_i + sum_j Q_ij + sum_jk C_ijk
    Q_i::Vector{Int}      # Reference to p.p_indices.Qarray_ivals (already sorted by i)
    Q_j::Vector{Int}      # Reference to p.p_indices.Qarray_jvals
    Q_rates::Vector{T}    # Reference to p.params.Qij_vals
    C_i::Vector{Int}      # Reference to p.p_indices.Carray_ivals (already sorted by i)
    C_j::Vector{Int}      # Reference to p.p_indices.Carray_jvals
    C_k::Vector{Int}      # Reference to p.p_indices.Carray_kvals
    C_rates::Vector{T}    # Reference to p.params.Cijk_rates
    sol_Es::S             # Concretely typed extinction interpolator
    uE_buf::Vector{T}     # Pre-allocated buffer for E(t)
end

"""
Initialize ONCE before optimization/MCMC.
"""
function init_branch_params(p, mu::Vector{T}, num_states::Int) where T
    bp = BranchODEParams(
        zeros(T, num_states),
        p.p_indices.Qarray_ivals,
        p.p_indices.Qarray_jvals,
        p.params.Qij_vals,
        p.p_indices.Carray_ivals,
        p.p_indices.Carray_jvals,
        p.p_indices.Carray_kvals,
        p.params.Cijk_rates,
        p.sol_Es_v5,
        zeros(T, num_states)
    )
    update_branch_params!(bp, mu)
    return bp
end

"""
Recompute diagonal total_loss IN-PLACE whenever Qij_vals, Cijk_rates, or mu change.
Zero heap allocations.
"""
function update_branch_params!(bp::BranchODEParams{T, S}, mu::Vector{T}) where {T, S}
    copyto!(bp.total_loss, mu)

    Q_i = bp.Q_i
    Q_rates = bp.Q_rates
    @inbounds for idx in eachindex(Q_i)
        bp.total_loss[Q_i[idx]] += Q_rates[idx]
    end

    C_i = bp.C_i
    C_rates = bp.C_rates
    @inbounds for idx in eachindex(C_i)
        bp.total_loss[C_i[idx]] += C_rates[idx]
    end

    return bp
end

# ==============================================================================
# 2. ZERO-ALLOCATION FLAT-LOOP ODE RIGHT-HAND SIDE
# ==============================================================================

function calc_Ds_branch!(du::Vector{T}, u::Vector{T}, bp::BranchODEParams{T, S}, t::T) where {T, S}
    # 1. Interpolate extinction probabilities E(t) in-place
    uE = bp.uE_buf
    bp.sol_Es(uE, t)

    # 2. Initialize du with diagonal loss: du[i] = -total_loss[i] * u[i]
    total_loss = bp.total_loss
    @inbounds @simd for i in eachindex(du, u, total_loss)
        du[i] = -total_loss[i] * u[i]
    end

    # 3. Flat anagenetic loop (sorted by i -> du[i] stays in CPU register)
    Q_i = bp.Q_i
    Q_j = bp.Q_j
    Q_rates = bp.Q_rates
    @inbounds for idx in eachindex(Q_i)
        du[Q_i[idx]] += Q_rates[idx] * u[Q_j[idx]]
    end

    # 4. Flat cladogenetic loop (sorted by i -> du[i] stays in CPU register)
    C_i = bp.C_i
    C_j = bp.C_j
    C_k = bp.C_k
    C_rates = bp.C_rates
    @inbounds for idx in eachindex(C_i)
        j = C_j[idx]
        k = C_k[idx]
        du[C_i[idx]] += C_rates[idx] * (u[j] * uE[k] + u[k] * uE[j])
    end

    return nothing
end

# ==============================================================================
# 3. BRANCH SOLVER FUNCTION
# ==============================================================================

"""
Integrates likelihoods down a single branch from t_top to t_top + branch_length
using CVODE_BDF(linear_solver = :GMRES).
Returns (u_bottom_normalized, log_scale_offset).
"""
function solve_branch_downpass(
    u_top::Vector{Float64},
    t_top::Float64,
    branch_length::Float64,
    bp::BranchODEParams
)
    tspan = (t_top, t_top + branch_length)
    prob = ODEProblem(calc_Ds_branch!, u_top, tspan, bp)

    sol = solve(
        prob,
        CVODE_BDF(linear_solver = :GMRES);
        save_everystep = false,
        save_start = false,
        reltol = 1e-7,
        abstol = 1e-9
    )

    u_bottom = sol.u[end]

    # Rescale at branch bottom to prevent Float64 underflow across deep trees
    m = maximum(u_bottom)
    if m > 0.0
        u_bottom ./= m
        log_scale = log(m)
    else
        log_scale = -Inf
    end

    return u_bottom, log_scale
end

# ==============================================================================
# 4. DEMO USAGE
# ==============================================================================

num_states = 1000
mu = fill(0.05, num_states)

# Mock p.sol_Es_v5 (extinction probability trajectory E(t) from t=0 to t=50)
E_prob = ODEProblem(
    (du, u, p, t) -> (du .= 0.05 .- 0.15 .* u .+ 0.1 .* u.^2),
    zeros(num_states),
    (0.0, 50.0)
)
sol_Es_v5 = solve(E_prob, CVODE_BDF(linear_solver = :GMRES))

# Mock PhyBEARS parameter structure (Q and C arrays already sorted by i)
p = (
    p_indices = (
        Qarray_ivals = collect(1:999),
        Qarray_jvals = collect(2:1000),
        Carray_ivals = collect(1:998),
        Carray_jvals = collect(2:999),
        Carray_kvals = collect(3:1000),
    ),
    params = (
        Qij_vals = fill(0.02, 999),
        Cijk_rates = fill(0.01, 998),
    ),
    sol_Es_v5 = sol_Es_v5
)

# Initialize flat-loop parameter struct
bp = init_branch_params(p, mu, num_states)

# Tip likelihoods: [0.0, 1.0, 0.0, 0.0, ...]
u_top = zeros(Float64, num_states)
u_top[2] = 1.0

t_top = 0.0
branch_length = 8.5

# Run branch downpass
u_bottom, log_scale = solve_branch_downpass(u_top, t_top, branch_length, bp)

println("Max normalized D at branch bottom: ", maximum(u_bottom))
println("Log-scale factor to add to tree log-likelihood: ", log_scale)
println("First 5 normalized Ds at branch bottom: ", round.(u_bottom[1:5]; sigdigits = 4))
