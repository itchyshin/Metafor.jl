# SPDX-License-Identifier: GPL-2.0-only
# Edge cases of the metadat reader (src/port/datasets.jl): read_metadat on a user export folder (quoted fields, "" escapes, CRLF,
# no final newline, unquoted TRUE/FALSE/NA columns), its errors (no dir, not bundled, list dataset, missing file), the JSON reader
# (escapes, surrogate pairs, true/false/null), and load_dataset on list datasets (element, unknown element) and logical,
# vector and matrix elements.  Expected values are the values R's read.csv would give for the same text (written by hand).
# Run: julia --project=test/port test/port/runtests_cov_datasets.jl   (from the Julia worktree root)
using Test
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

@testset "cov datasets" begin
    d = mktempdir()
    # R: read.csv(text = ...) of a CRLF file with a quoted field holding "" and a logical column
    write(joinpath(d, "dat.toy.csv"), "id,txt,flag,val\r\n1,\"a\"\"b\",TRUE,2.5\r\n2,\"c,d\",FALSE,NA\r\n3,,NA,4")
    nt = MP.read_metadat("toy"; dir = d)
    @test collect(nt.id) == [1.0, 2.0, 3.0]
    @test nt.txt[1] == "a\"b" && nt.txt[2] == "c,d" && ismissing(nt.txt[3])
    @test nt.flag[1] == 1.0 && nt.flag[2] == 0.0 && ismissing(nt.flag[3])
    @test nt.val[1] == 2.5 && ismissing(nt.val[2]) && nt.val[3] == 4.0
    # a bare "\r" line ending and an explicit file argument
    write(joinpath(d, "cr.csv"), "x,y\r1,2\r3,4\r")
    nt2 = MP.read_metadat("cr"; file = joinpath(d, "cr.csv"))
    @test collect(nt2.y) == [2.0, 4.0]
    write(joinpath(d, "empty.csv"), "")
    @test_throws ArgumentError MP.read_metadat("empty"; dir = d)
    # errors
    @test_throws ArgumentError MP.read_metadat("toy"; dir = "")
    @test_throws ArgumentError MP.read_metadat("crede2010"; dir = d)
    @test_throws ArgumentError MP.read_metadat("nonexistent"; dir = d)
    write(joinpath(d, "dat.lst.dat.csv"), "a\n1\n")
    @test_throws ArgumentError MP.read_metadat("dat.lst"; dir = d)
    @test_throws ArgumentError MP.metadat_codebook_path("crede2010")
    @test_throws ArgumentError MP.metadat_codebook_path("nonexistent")
    @test_throws ArgumentError MP.read_metadat_tree("dat.moura2021", "nonexistent")
    @test_throws ArgumentError MP.read_metadat_matrix("dat.maire2019", "nonexistent")

    # JSON reader
    j = MP._data_json("{\"a\": [1, 2.5, true, false, null], \"s\": \"x\\ny\\u00e9\\ud83d\\ude00\\\"\\\\\\/\"}")
    @test j["a"][1] == 1 && j["a"][2] == 2.5 && j["a"][3] === true && j["a"][4] === false && j["a"][5] === nothing
    @test j["s"] == "x\nyé😀\"\\/"
    @test_throws ArgumentError MP._data_json("{} x")
    @test_throws BoundsError MP._data_json("[1, 2")   # truncated input: a bounds error, not a tidy message (reported, not changed)

    # list datasets
    @test length(MP.list_datasets()) > 100
    @test_throws ArgumentError MP.load_dataset("dat.bcg"; element = "dat")
    @test_throws ArgumentError MP.load_dataset("dat.maire2019"; element = "nonexistent")
    for el in ("dat.moura2021", "dat.maire2019", "dat.metap", "dat.lim2014")
        info = MP.dataset_info(el)
        for e in info["elements"]
            v = MP.load_dataset(el; element = e["name"])
            @test v !== nothing
        end
        @test length(MP.load_dataset(el)) == length(MP.dataset_info(el)["elements"])
    end
    # a logical column of a bundled dataset, if any
    for nm in MP.list_datasets()
        info = MP.dataset_info(nm)
        haskey(info, "columns") || continue
        if any(c -> c["csv_type"] == "logical", info["columns"])
            df = MP.load_dataset(nm)
            lc = first(c["name"] for c in info["columns"] if c["csv_type"] == "logical")
            @test eltype(df[!, Symbol(lc)]) <: Union{Missing,Bool}
            break
        end
    end
    # a tree element and vcv_phylo
    tr = MP.read_metadat_tree("dat.moura2021", "tree")
    @test startswith(tr, "(")
    V, _ = MP.vcv_phylo("((A:1,B:1):1,C:2);")
    @test V[1, 1] ≈ 2.0 && V[1, 2] ≈ 1.0 && V[1, 3] ≈ 0.0
    Rr, _ = MP.vcv_phylo("((A:1,B:1):1,C:2);"; corr = true)
    @test Rr[1, 2] ≈ 0.5
end
