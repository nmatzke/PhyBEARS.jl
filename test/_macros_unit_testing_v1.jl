#######################################################
# Macros for unit testing
#######################################################

# Example code to run:
ex=raw"""
using Test
include(expanduser("~/GitHub/PhyBEARS.jl/test/_macros_unit_testing_v1.jl"))

# Global tolerance (set in REPL)
tol = 0.0001

reset_tests_df!()

@testset DataFrameTestSet "PhyBEARS Suite" begin
    include(expanduser("~/GitHub/PhyBEARS.jl/test/runtests.jl"))
end

# Inspect all results, or just failures/errors:
TESTS_DF
filter(r -> r.status in (:fail, :error), TESTS_DF)

# Instant ranking of numerical drift: After running your suite, 
# you can sort all tests by max_diff to spot every test where 
# lnL drifted by 1e-4 vs 0.1:
sort(dropmissing(TESTS_DF, :max_diff), :max_diff, rev=true)
"""

using Test
using DataFrames

const TESTS_DF = DataFrame(
    test_num     = Int[],
    testset      = String[],
    test_file    = String[],
    test_line    = Int[],
    expression   = String[],
    status       = Symbol[],                 # :pass, :fail, :error, :broken
    max_diff     = Union{Missing, Float64}[], # Scalar |a - b| or maximum(abs.(a .- b))
    max_diff_idx = Union{Missing, Int}[],     # Index of max diff (for vectors/arrays)
    src_file     = Union{Missing, String}[],
    src_line     = Union{Missing, Int}[],
    details      = String[]
)

# Staging slot so check_approx() can pass exact diff info to Test.record()
const LAST_DIFF_INFO = Ref{Tuple{Union{Missing, Float64}, Union{Missing, Int}, String}}((missing, missing, ""))

function reset_tests_df!()
    empty!(TESTS_DF)
    LAST_DIFF_INFO[] = (missing, missing, "")
    return TESTS_DF
end

"""
Helper for `@test check_approx(a, b; atol=1e-4)` on scalars and arrays.
Computes `max_diff` (and `max_diff_idx` for arrays) and stages it for `TESTS_DF`.
"""
function check_approx(a, b; atol::Real=1e-4, rtol::Real=0.0)
    diffs = abs.(a .- b)
    max_d = Float64(maximum(diffs))
    idx = a isa AbstractArray ? Int(LinearIndices(diffs)[argmax(diffs)]) : missing
    detail_str = idx === missing ?
        "diff=$(max_d) (a=$(a), b=$(b), atol=$(atol))" :
        "max_diff=$(max_d) at idx=$(idx) (a[idx]=$(a[idx]), b[idx]=$(b[idx]), atol=$(atol))"
    LAST_DIFF_INFO[] = (max_d, idx, detail_str)
    return isapprox(a, b; atol=atol, rtol=rtol)
end

"""
Method for `@test check_approx(df1, df2; atol=1e-4)` on two DataFrames.
Throws DimensionMismatch if dimensions differ; otherwise compares cell-by-cell.
If both cells are `NaN`, treats them as a match.
"""
function check_approx(a::AbstractDataFrame, b::AbstractDataFrame; atol::Real=1e-4, rtol::Real=0.0)
    if size(a) != size(b)
        throw(DimensionMismatch("DataFrame dimensions do not match: size(a)=$(size(a)) vs size(b)=$(size(b))"))
    end
    if names(a) != names(b)
        throw(ArgumentError("DataFrame column names do not match: $(names(a)) vs $(names(b))"))
    end

    max_d = 0.0
    worst_row = missing
    worst_col = ""
    worst_va = nothing
    worst_vb = nothing
    all_passed = true

    for col_name in names(a)
        col_a = a[!, col_name]
        col_b = b[!, col_name]
        for row in 1:nrow(a)
            va = col_a[row]
            vb = col_b[row]
            if ismissing(va) || ismissing(vb)
                if !(ismissing(va) && ismissing(vb))
                    all_passed = false
                    worst_row = row
                    worst_col = col_name
                    worst_va = va
                    worst_vb = vb
                    max_d = Inf
                end
            elseif va isa Number && vb isa Number
                if isnan(va) && isnan(vb)
                    # Both NaN -> treated as an exact match (diff = 0.0)
                    if 0.0 >= max_d
                        max_d = 0.0
                        worst_row = row
                        worst_col = col_name
                        worst_va = va
                        worst_vb = vb
                    end
                elseif isnan(va) || isnan(vb)
                    # Only one cell is NaN -> mismatch
                    all_passed = false
                    worst_row = row
                    worst_col = col_name
                    worst_va = va
                    worst_vb = vb
                    max_d = Inf
                else
                    d = Float64(abs(va - vb))
                    if d >= max_d
                        max_d = d
                        worst_row = row
                        worst_col = col_name
                        worst_va = va
                        worst_vb = vb
                    end
                    if !isapprox(va, vb; atol=atol, rtol=rtol)
                        all_passed = false
                    end
                end
            else
                if !isequal(va, vb)
                    all_passed = false
                    worst_row = row
                    worst_col = col_name
                    worst_va = va
                    worst_vb = vb
                    max_d = Inf
                end
            end
        end
    end

    detail_str = worst_row === missing ?
        "empty DataFrames (atol=$(atol))" :
        "max_diff=$(max_d) at [row=$(worst_row), col=:$(worst_col)] (a=$(worst_va), b=$(worst_vb), atol=$(atol))"

    LAST_DIFF_INFO[] = (max_d, worst_row, detail_str)
    return all_passed
end

# Pop any staged diff recorded by check_approx() and reset the slot
function consume_last_diff!()
    staged = LAST_DIFF_INFO[]
    LAST_DIFF_INFO[] = (missing, missing, "")
    return staged
end

# Extract the first frame in src/*.jl from a stacktrace string or backtrace
function find_src_location_from_bt(bt_str::AbstractString)
    # Match lines like: @ PhyBEARS ~/GitHub/PhyBEARS.jl/src/Model.jl:142
    for m in eachmatch(r"([^\s\\/]*src[\\/][^\s:]+\.jl):(\d+)", bt_str)
        return basename(m.captures[1]), parse(Int, m.captures[2])
    end
    return missing, missing
end

# Custom TestSet subtype
mutable struct DataFrameTestSet <: Test.AbstractTestSet
    description::String
    parent_path::String
    results::Vector{Any}
end

# Constructor called automatically by @testset for both top-level and nested testsets
function DataFrameTestSet(desc::AbstractString)
    parent_ts = Test.get_testset()
    parent_path = parent_ts isa DataFrameTestSet ? parent_ts.parent_path : ""
    full_path = isempty(parent_path) ? String(desc) : "$(parent_path) > $(desc)"
    return DataFrameTestSet(String(desc), full_path, Any[])
end

# Called automatically for every @test, @test_throws, etc.
function Test.record(ts::DataFrameTestSet, res::Test.Result)
    push!(ts.results, res)

    status = res isa Test.Pass   ? :pass :
             res isa Test.Fail   ? :fail :
             res isa Test.Error  ? :error :
             res isa Test.Broken ? :broken : :unknown

    test_file = hasproperty(res, :source) && res.source !== nothing ? basename(String(res.source.file)) : ""
    test_line = hasproperty(res, :source) && res.source !== nothing ? res.source.line : 0
    expr_str  = hasproperty(res, :orig_expr) ? string(res.orig_expr) : ""

    src_file = missing
    src_line = missing
    max_diff, max_diff_idx, diff_details = consume_last_diff!()
    details = diff_details

    if res isa Test.Fail
        fail_msg = "Expected $(res.data), got $(res.value)"
        details = isempty(diff_details) ? fail_msg : "$(diff_details) | $(fail_msg)"
    elseif res isa Test.Error
        details = sprint(showerror, res.value)
        if hasproperty(res, :backtrace) && res.backtrace !== nothing
            src_file, src_line = find_src_location_from_bt(string(res.backtrace))
        end
    end

    push!(TESTS_DF, (
        test_num     = nrow(TESTS_DF) + 1,
        testset      = ts.parent_path,
        test_file    = test_file,
        test_line    = test_line,
        expression   = expr_str,
        status       = status,
        max_diff     = max_diff,
        max_diff_idx = max_diff_idx,
        src_file     = src_file,
        src_line     = src_line,
        details      = details
    ))
    return res
end

# Forward child DataFrameTestSet results up so @testset summary counts still work
function Test.record(ts::DataFrameTestSet, child::DataFrameTestSet)
    push!(ts.results, child)
    return child
end

# Required by AbstractTestSet; propagate failure if top-level testset has any fails/errors
function Test.finish(ts::DataFrameTestSet)
    if Test.get_testset_depth() == 0
        n_fail = count(r -> r != :pass && r != :broken, TESTS_DF.status)
        if n_fail > 0
            @warn "$n_fail test(s) failed or errored. Inspect TESTS_DF for details."
        end
    end
    return ts
end
