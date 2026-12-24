# cbind() and rbind() of an escalc object take a DataFrame, as R's take a data frame.
using Test, Metafor, DataFrames
es = escalc("RR"; ai=[4, 6, 3], bi=[119, 300, 228], ci=[11, 29, 11], di=[128, 274, 209], slab=["a", "b", "c"])
z = DataFrame(z=1:3, g=["u", "v", "w"])
@testset "cbind(escalc, DataFrame)" begin
    r = Metafor.cbind(es, z)
    @test collect(r.z) == [1, 2, 3] && collect(r.g) == ["u", "v", "w"]
    @test collect(r.yi) == collect(es.yi) && collect(r.vi) == collect(es.vi)
    @test collect(rma(r.yi, r.vi).slab) == ["a", "b", "c"]
    @test names(z) == ["z", "g"] && z.z == 1:3
    r2 = Metafor.cbind(es, z)
    r2.z[1] = 99
    @test z.z[1] == 1
end
