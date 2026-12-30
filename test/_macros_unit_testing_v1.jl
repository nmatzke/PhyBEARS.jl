#######################################################
# Macros for unit testing
#######################################################

# Example code to run:
ex=raw"""
using Test
include(expanduser("~/GitHub/PhyBEARS.jl/test/_macros_unit_testing_v1.jl"))

reset_tests_df!()

@testset DataFrameTestSet "PhyBEARS Suite" begin
    include(expanduser("~/GitHub/PhyBEARS.jl/test/runtests.jl"))
end

# Inspect all results, or just failures/errors:
TESTS_DF
filter(r -> r.status in (:fail, :error), TESTS_DF)
"""

using Test
using DataFrames

const TESTS_DF = DataFrame(
    test_num   = Int[],
    testset    = String[],
    test_file  = String[],
    test_line  = Int[],
    expression = String[],
    status     = Symbol[],   # :pass, :fail, :error, :broken
    src_file   = Union{Missing, String}[],
    src_line   = Union{Missing, Int}[],
    details    = String[]
)

reset_tests_df!() = empty!(TESTS_DF)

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
    details  = ""

    if res isa Test.Fail
        details = "Expected $(res.data), got $(res.value)"
    elseif res isa Test.Error
        details = sprint(showerror, res.value)
        if hasproperty(res, :backtrace) && res.backtrace !== nothing
            src_file, src_line = find_src_location_from_bt(string(res.backtrace))
        end
    end

    push!(TESTS_DF, (
        test_num   = nrow(TESTS_DF) + 1,
        testset    = ts.parent_path,
        test_file  = test_file,
        test_line  = test_line,
        expression = expr_str,
        status     = status,
        src_file   = src_file,
        src_line   = src_line,
        details    = details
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
        # Optional: print standard summary or throw TestSetException on failure
        n_fail = count(r -> r != :pass && r != :broken, TESTS_DF.status)
        if n_fail > 0
            @warn "$n_fail test(s) failed or errored. Inspect TESTS_DF for details."
        end
    end
    return ts
end
