# Julia's parse() of each file (correctly rounded) against R's reading of the same file (Rread-*.hex)
rd(f) = [split(l, '\t') for l in readlines(f)]
for f in ("bcg-R-exact-hex.tsv", "bcg-R-17digit.tsv", "bcg-oracle-json-15digit.tsv")
    j = rd(f); r = rd("Rread-" * replace(f, ".tsv" => ".hex"))
    jy = parse.(Float64, first.(j)); jv = parse.(Float64, last.(j))
    ry = parse.(Float64, first.(r)); rv = parse.(Float64, last.(r))
    ex = rd("bcg-R-exact-hex.tsv"); ey = parse.(Float64, first.(ex)); ev = parse.(Float64, last.(ex))
    println(f, ": Julia==R-read yi ", sum(jy .== ry), "/13 vi ", sum(jv .== rv), "/13; Julia==R-double yi ", sum(jy .== ey), "/13 vi ", sum(jv .== ev), "/13")
end
