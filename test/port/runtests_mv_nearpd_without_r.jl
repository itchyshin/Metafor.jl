# rma_mv with control nearpd = true when R's eigen routine is not loaded (no R, or MvROrder.use_pure!(true)): the fit runs on the
# arithmetic used before the R-order paths, bit for bit, and the switch is restored afterwards.
using Test, Random
using Metafor
const M = Metafor
@testset "rma_mv nearpd without R's library" begin
    if !(Sys.isapple() && Sys.ARCH === :aarch64) || !M.MvROrder.available()
        @info "skipped: needs macOS arm64 with vecLib"; @test true
    else
        Random.seed!(3)
        k = 40
        sd = (study=Float64.(repeat(1:20, inner=2)), outf=repeat(["a", "b"], 20), x1=randn(k))
        vi = 0.05 .+ 0.1 .* rand(k); yi = 0.2 .* sd.x1 .+ randn(k) .* 0.3
        fit() = M.rma_mv(yi, vi; mods="~ x1", data=sd, random="~ outf | study", struct_="UN", control=Dict("nearpd" => true))
        vals(z) = reinterpret(UInt64, Float64.(vcat(z.beta, vec(z.vb), z.tau2, z.rho, z.se, z.QE, z.QM)))
        M.MvROrder.set!(false); old = vals(fit())
        M.MvROrder.set!(true); M.MvROrder.use_pure!(true)
        new = vals(fit())
        @test M.MvROrder.ON[]                      # the switch is restored after the fit
        @test new == old
    end
end
