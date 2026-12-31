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
print_testset_summary()

# Inspect all results, or just failures/errors:
TESTS_DF
filter(r -> r.status in (:fail, :error), TESTS_DF)

# Instant ranking of numerical drift: After running your suite, 
# you can sort all tests by max_diff to spot every test where 
# lnL drifted by 1e-4 vs 0.1:
sort(dropmissing(TESTS_DF, :max_diff), :max_diff, rev=true)
"""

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

try
    @testset DataFrameTestSet "PhyBEARS Suite" begin
        include(expanduser("~/GitHub/PhyBEARS.jl/test/runtests.jl"))
    end
catch e
    e isa TestSetException || rethrow()
finally
    print_testset_summary()
end

# Inspect all results, or just failures/errors:
TESTS_DF
filter(r -> r.status in (:fail, :error), TESTS_DF)

# Instant ranking of numerical drift:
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
                    if 0.0 >= max_d
                        max_d = 0.0
                        worst_row = row
                        worst_col = col_name
                        worst_va = va
                        worst_vb = vb
                    end
                elseif isnan(va) || isnan(vb)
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

# Helper to push a Test.Result row into TESTS_DF
function log_result_to_df!(full_path::String, res::Test.Result)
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
        testset      = full_path,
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

# Called automatically for top-level @test inside DataFrameTestSet
function Test.record(ts::DataFrameTestSet, res::Test.Result)
    push!(ts.results, res)
    log_result_to_df!(ts.parent_path, res)
    return res
end

# Forward child DataFrameTestSet results up
function Test.record(ts::DataFrameTestSet, child::DataFrameTestSet)
    push!(ts.results, child)
    return child
end

# Also intercept @test calls inside standard nested `@testset "..."` blocks
# whenever running inside a DataFrameTestSet hierarchy
function Test.record(dts::Test.DefaultTestSet, res::Test.Result)
    stack = Test.get_testset_stack()
    if any(ts -> ts isa DataFrameTestSet, stack)
        path = join([ts.description for ts in stack if hasproperty(ts, :description)], " > ")
        log_result_to_df!(path, res)
    end

    if res isa Test.Pass
        dts.n_passes += 1
    elseif res isa Test.Fail || res isa Test.Error
        dts.anynonpass = true
        push!(dts.results, res)
    elseif res isa Test.Broken
        push!(dts.results, res)
    end
    return res
end

# Print a traditional @testset summary table straight from TESTS_DF
function print_testset_summary_orig()
    if nrow(TESTS_DF) == 0
        println("Test Summary: No tests recorded in TESTS_DF.")
        return nothing
    end

    groups = groupby(TESTS_DF, :testset; sort=false)
    name_width = max(14, maximum(length(String(g.testset[1])) for g in groups) + 2)

    header = rpad("Test Summary:", name_width) * " | " *
             lpad("Pass", 6) * "  " *
             lpad("Fail", 6) * "  " *
             lpad("Error", 6) * "  " *
             lpad("Broken", 6) * "  " *
             lpad("Total", 6)
    println(header)

    for g in groups
        ts_name  = String(g.testset[1])
        n_pass   = count(==(:pass), g.status)
        n_fail   = count(==(:fail), g.status)
        n_error  = count(==(:error), g.status)
        n_broken = count(==(:broken), g.status)
        n_total  = nrow(g)

        println(
            rpad(ts_name, name_width) * " | " *
            lpad(n_pass, 6) * "  " *
            lpad(n_fail, 6) * "  " *
            lpad(n_error, 6) * "  " *
						lpad(n_broken, 6) * "  " *
						lpad(n_total, 6)
						)
		end
		println("-" ^ length(header))
		println(
			rpad("TOTAL", name_width) * " | " *
			lpad(count(==(:pass), TESTS_DF.status), 6) * "  " *
			lpad(count(==(:fail), TESTS_DF.status), 6) * "  " *
			lpad(count(==(:error), TESTS_DF.status), 6) * "  " *
			lpad(count(==(:broken), TESTS_DF.status), 6) * "  " *
			lpad(nrow(TESTS_DF), 6)
			)
		return nothing
	end

#Required by AbstractTestSet

function Test.finish(ts::DataFrameTestSet)
	if Test.get_testset_depth() == 0
		n_fail = count(r -> r != :pass && r != :broken, TESTS_DF.status)
		if n_fail > 0
			@warn "$n_fail test(s) failed or errored. Inspect TESTS_DF for details."
		end
	end
	return ts
end



# Helper to strip the first 2 hierarchy levels (e.g., "PhyBEARS Suite > All tests > Subtest" -> "Subtest")
function trim_testset_prefix(ts_path::AbstractString)
    parts = split(ts_path, " > ")
    return length(parts) > 2 ? join(parts[3:end], " > ") : ""
end

# Print a colored, traditional-style @testset summary table 
# straight from TESTS_DF
function print_testset_summary()
    if nrow(TESTS_DF) == 0
        println("Test Summary: No tests recorded in TESTS_DF.")
        return nothing
    end

    # Group by (test_file, testset) in order of appearance
    groups = groupby(TESTS_DF, [:test_file, :testset]; sort=false)

    file_width = max(16, maximum(length(String(g.test_file[1])) for g in groups) + 2)
    diff_width = 12

    # Header
    printstyled(rpad("Test File", file_width); bold=true)
    print(" | ")
    printstyled(lpad("Pass", 6); bold=true, color=:green)
    print("  ")
    printstyled(lpad("Fail", 6); bold=true, color=:red)
    print("  ")
    printstyled(lpad("Error", 6); bold=true, color=:red)
    print("  ")
    printstyled(lpad("Broken", 6); bold=true, color=:yellow)
    print("  ")
    printstyled(lpad("Total", 6); bold=true)
    print("  ")
    printstyled(lpad("max_diff", diff_width); bold=true)
    print(" | ")
    printstyled("Testset\n"; bold=true)

    for g in groups
        t_file   = String(g.test_file[1])
        ts_short = trim_testset_prefix(String(g.testset[1]))

        n_pass   = count(==(:pass), g.status)
        n_fail   = count(==(:fail), g.status)
        n_error  = count(==(:error), g.status)
        n_broken = count(==(:broken), g.status)
        n_total  = nrow(g)

        valid_diffs = collect(skipmissing(g.max_diff))
        grp_max_diff = isempty(valid_diffs) ? missing : maximum(valid_diffs)
        diff_str = ismissing(grp_max_diff) ? "-" : string(round(grp_max_diff; sigdigits=4))

        # Left column: test_file (colored red if any failures/errors in this group)
        has_bad = (n_fail + n_error) > 0
        printstyled(rpad(t_file, file_width); bold=has_bad, color=(has_bad ? :red : :normal))
        print(" | ")

        # Counts with traditional @testset colors
        printstyled(lpad(n_pass, 6); color=(n_pass > 0 ? :green : :normal))
        print("  ")
        printstyled(lpad(n_fail, 6); bold=(n_fail > 0), color=(n_fail > 0 ? :red : :normal))
        print("  ")
        printstyled(lpad(n_error, 6); bold=(n_error > 0), color=(n_error > 0 ? :red : :normal))
        print("  ")
        printstyled(lpad(n_broken, 6); color=(n_broken > 0 ? :yellow : :normal))
        print("  ")
        print(lpad(n_total, 6))
        print("  ")

        # max_diff column (highlighted red on fail, yellow if > 0)
        diff_color = has_bad ? :red : (!ismissing(grp_max_diff) && grp_max_diff > 0 ? :yellow : :normal)
        printstyled(lpad(diff_str, diff_width); color=diff_color)
        print(" | ")

        # Rightmost column: trimmed testset name
        printstyled(ts_short * "\n"; color=(has_bad ? :red : :normal))
    end

    # Divider and TOTAL row
    sep_len = file_width + 3 + (6 * 5) + (2 * 5) + diff_width + 3 + 20
    println("-" ^ sep_len)

    tot_pass   = count(==(:pass), TESTS_DF.status)
    tot_fail   = count(==(:fail), TESTS_DF.status)
    tot_error  = count(==(:error), TESTS_DF.status)
    tot_broken = count(==(:broken), TESTS_DF.status)
    tot_all    = nrow(TESTS_DF)

    all_diffs = collect(skipmissing(TESTS_DF.max_diff))
    overall_max_diff = isempty(all_diffs) ? missing : maximum(all_diffs)
    tot_diff_str = ismissing(overall_max_diff) ? "-" : string(round(overall_max_diff; sigdigits=4))

    tot_bad = (tot_fail + tot_error) > 0
    printstyled(rpad("TOTAL", file_width); bold=true, color=(tot_bad ? :red : :green))
    print(" | ")
    printstyled(lpad(tot_pass, 6); bold=true, color=(tot_pass > 0 ? :green : :normal))
    print("  ")
    printstyled(lpad(tot_fail, 6); bold=true, color=(tot_fail > 0 ? :red : :normal))
    print("  ")
    printstyled(lpad(tot_error, 6); bold=true, color=(tot_error > 0 ? :red : :normal))
    print("  ")
    printstyled(lpad(tot_broken, 6); bold=true, color=(tot_broken > 0 ? :yellow : :normal))
    print("  ")
    printstyled(lpad(tot_all, 6); bold=true)
    print("  ")
    printstyled(lpad(tot_diff_str, diff_width); bold=true, color=(tot_bad ? :red : :yellow))
    println(" | ")

    return nothing
end

