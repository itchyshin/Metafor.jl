# SPDX-License-Identifier: GPL-2.0-only
# reporter(): the R Markdown file it writes, against the file written by R's reporter() (metafor 5.3-4; generator
# oracle_jlgap4_ls/make_reporter_rmd.R; simulated data, seeds 8101 to 8112). Compared line by line, except for
# (1) the path in the setup chunk, (2) the sentence that names the software used, and (3) the call, which is
# passed in (R's call is not recorded here). Rendering (rmarkdown, pandoc) needs R and is not part of this test.
# Run: julia --project=. test/port/runtests_jlgap4_reporter_rmd.jl   (from the repository root)
using Test, Logging
push!(LOAD_PATH, @__DIR__)
using JSON
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
O = JSON.parsefile(joinpath(@__DIR__, "oracle_jlgap4_ls", "reporter_rmd.json"))
numz(z) = z === nothing ? NaN : float(z)
norm_lines(ls) = begin
    out = String[]
    for l in ls
        l = replace(l, r"^load\('.*'\)$" => "load('<path>')")
        l = replace(l, r"The analysis was carried out using (R|Julia) \(version [^)]*\).* \[@viechtbauer2010a\]\. ?" => "<software sentence> ")
        push!(out, l)
    end
    out
end
fails = String[]; nok = 0
for c in O["cases"]
    global nok
    yi = Float64[numz(z) for z in c["yi"]]; vi = Float64[numz(z) for z in c["vi"]]
    args = c["args"]
    kw = Dict{Symbol,Any}(:method => args["method"])
    haskey(args, "test") && (kw[:test] = args["test"])
    haskey(args, "level") && (kw[:level] = float(args["level"]))
    c["slab"] === nothing || (kw[:slab] = String.(c["slab"]))
    c["measure"] === nothing || (kw[:measure] = c["measure"])
    x = with_logger(NullLogger()) do; Metafor.rma_uni(yi, vi; kw...); end
    rk = Dict{Symbol,Any}(:verbose => false, :open => false, :call => c["call"])
    c["rep"] === nothing || for (k, v) in c["rep"]
        rk[Symbol(k)] = k == "digits" ? Int(v) : v
    end
    rk[:name] = c["name"] === nothing ? "res" : c["name"]
    c["fname"] === nothing || (rk[:filename] = c["fname"])
    td = mktempdir()
    rk[:dir] = td
    path = Metafor.reporter(x; rk...)
    got = readlines(path)
    exp = String.(c["rmd"])
    a = norm_lines(got); b = norm_lines(exp)
    if a == b
        nok += 1
    else
        n = min(length(a), length(b)); k = findfirst(i -> a[i] != b[i], 1:n)
        push!(fails, "$(c["id"]): lines $(length(a)) vs R $(length(b)); first difference at line $(k === nothing ? n + 1 : k):\n  got: $(k === nothing ? "" : first(a[k], 300))\n  R:   $(k === nothing ? "" : first(b[k], 300))")
    end
end
println("reporter rmd: $nok of $(length(O["cases"])) files equal R's")
foreach(f -> println("FAIL ", f), fails)
@testset "reporter R Markdown file" begin
    @test isempty(fails)
end
