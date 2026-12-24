# SPDX-License-Identifier: GPL-2.0-only
# Writes the data of oracle_jlfix15/oracle-jlfix15-stepcon.json (stored with about 15 significant digits) as the doubles
# Julia reads from that file, in hexadecimal, so that R can be run on bit-identical inputs: inputs-s15.tsv.
# Run: julia --project=. test/port/oracle_stepcon_fullprec/make-inputs.jl   (from the repository root)
push!(LOAD_PATH, joinpath(@__DIR__, ".."))
using JSON, Printf
O = JSON.parsefile(joinpath(@__DIR__, "..", "oracle_jlfix15", "oracle-jlfix15-stepcon.json"))
hx(v) = join([@sprintf("%a", Float64(z)) for z in v], " ")
open(joinpath(@__DIR__, "inputs-s15.tsv"), "w") do io
    for d in sort(collect(keys(O["data"])))
        for col in sort(collect(keys(O["data"][d])))
            println(io, d, "\t", col, "\t", hx(O["data"][d][col]))
        end
    end
end
