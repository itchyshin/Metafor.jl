# SPDX-License-Identifier: GPL-2.0-only
# Generic-by-class smoke matrix: every S3method(generic, class) row of the R NAMESPACE must run through the public
# Julia name (R name with '.' -> '_') and print. Rows where R itself errors are recorded only. Rows the manifest marks
# `refused...` in julia_status are @test_broken (a deliberate NotImplementedInPort), not failures.
# Run: julia --project=. test/parity/runtests_smoke_matrix.jl
# Env: PARITY_R_SMOKE (default metafor-py-m2/parity/r_smoke.tsv), PARITY_MANIFEST (default .../parity/manifest.csv).

using Test
include(joinpath(@__DIR__, "smoke_lib.jl"))

const PY = "/Users/z3437171/metafor-work/metafor-py-m2"
const R_SMOKE = get(ENV, "PARITY_R_SMOKE", joinpath(PY, "parity", "r_smoke.tsv"))
const MANIFEST = get(ENV, "PARITY_MANIFEST", joinpath(PY, "parity", "manifest.csv"))

# minimal CSV line split honouring double quotes
function csv_fields(line)
    out = String[]; buf = IOBuffer(); inq = false; i = firstindex(line)
    while i <= lastindex(line)
        c = line[i]
        if inq
            if c == '"'
                if i < lastindex(line) && line[nextind(line, i)] == '"'
                    write(buf, '"'); i = nextind(line, i)
                else
                    inq = false
                end
            else
                write(buf, c)
            end
        elseif c == '"'
            inq = true
        elseif c == ','
            push!(out, String(take!(buf)))
        else
            write(buf, c)
        end
        i = nextind(line, i)
    end
    push!(out, String(take!(buf)))
    return out
end

refused = Set{Tuple{String,String}}()
if isfile(MANIFEST)
    ml = readlines(MANIFEST)
    if !isempty(ml)
        h = csv_fields(ml[1])
        jsi = findfirst(==("julia_status"), h)
        gi = findfirst(x -> x in ("generic", "name", "r_name"), h)
        ci = findfirst(==("class"), h)
        if jsi !== nothing && gi !== nothing && ci !== nothing
            for l in ml[2:end]
                f = csv_fields(l)
                length(f) >= max(jsi, gi, ci) || continue
                startswith(f[jsi], "refused") && push!(refused, (f[gi], f[ci]))
            end
        end
    end
end

rows = [split(l, '\t'; keepempty=true) for l in readlines(R_SMOKE)[2:end] if !isempty(strip(l))]
hdr = split(readlines(R_SMOKE)[1], '\t')
gi = findfirst(==("generic"), hdr); ci = findfirst(==("class"), hdr); oi = findfirst(==("r_outcome"), hdr)

@testset "generic-by-class smoke matrix (Julia)" begin
    for f in rows
        gen, cls, rout = String(f[gi]), String(f[ci]), String(f[oi])
        res = run_row(gen, cls)
        rout == "ok" || continue   # R errors: record only
        @testset "$gen | $cls" begin
            if (gen, cls) in refused
                @test_broken res["outcome"] == "ok" && res["print_ok"] == "yes"
            else
                @test res["outcome"] == "ok"
                @test res["print_ok"] == "yes"
            end
        end
    end
end
