# fsn(), regtest(), ranktest(), tes() and hettest() take the columns of an escalc() result as x and vi, as R does.
using Test, Metafor
es = escalc("RR"; ai=[4, 6, 3, 62, 33], bi=[119, 300, 228, 13536, 5036], ci=[11, 29, 11, 248, 47], di=[128, 274, 209, 12619, 5761])
y, v = Float64.(collect(es.yi)), Float64.(collect(es.vi))
txt(r) = sprint(show, MIME"text/plain"(), r)
@testset "escalc columns as positional arguments" begin
    for f in (fsn, regtest, ranktest, tes)
        @test txt(f(es.yi, es.vi)) == txt(f(es.yi; vi=es.vi))
        @test txt(f(es.yi, es.vi)) == txt(f(y, v))
    end
    @test txt(hettest(es.yi, es.vi; boot=false)) == txt(hettest(y, v; boot=false))
    @test txt(fsn(Union{Missing,Float64}[y; missing], [v; 0.1])) == txt(fsn(y, v))
end
