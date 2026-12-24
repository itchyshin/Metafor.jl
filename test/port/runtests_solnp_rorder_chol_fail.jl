# SPDX-License-Identifier: GPL-2.0-only
# solnp(): a failed Cholesky factorization in the R-order branch is caught and reported as before (21 Dec 2026).
#
# In _subnp() the portable branch factors M = hessv + lambda * diag(dx^2) with cholesky(check=false) and leaves through
# bail() when issuccess() is false or the inverse factor is not finite. The R-order branch calls MvROrder.chol() (R's
# DPOTRF), which throws RLinAlgError on failure; the surrounding try/catch must turn that into the same bail(), so that
# solnp() returns convergence = 2 and does not throw. This file forces that failure. It fails if the catch is lost
# (the error escapes) or if the two branches stop reporting the failure in the same way.
#
# The two objectives overflow the BFGS update, so the second M of the first outer iteration holds NaN. Measured on
# macOS arm64 (Julia 1.13.4) with a logging wrapper around MvROrder.chol: one successful call, then one that throws
# "the leading minor of order 1 is not positive". No R reference is used here: this checks the port's own two branches
# against each other, not against Rsolnp.
using Test, LinearAlgebra
using Metafor
const SP = Metafor.SolnpPort
const MR = Metafor.MvROrder

const CASES = [
    ("exp overflow", x -> exp(700 * x[1]) + x[2]^2, [0.5, 0.5]),
    ("scaled quadratic", x -> 1e300 * sum(abs2, x .- 1), [0.0, 0.0]),
]

@testset "solnp portable branch: failed factorization gives convergence 2" begin
    for (name, f, x0) in CASES
        r = SP.solnp(copy(x0), f; control=Dict("trace" => 0), r_order=false)
        @test r.convergence == 2
        @test !all(isfinite, r.hessian)
    end
end

if MR.available()
    @testset "MvROrder.chol throws where the factorization fails" begin
        @test MR.chol([4.0 2.0; 2.0 3.0]) isa Matrix{Float64}
        for M in ([1.0 2.0; 2.0 1.0],             # indefinite
                  [0.0 0.0; 0.0 1.0],             # zero pivot
                  [NaN 0.0; 0.0 0.250002],        # the M of the first case below
                  fill(NaN, 2, 2))                # the M of the second case below
            @test_throws MR.RLinAlgError MR.chol(M)
        end
        # the finite failures are failures for the portable factorization too
        @test !issuccess(cholesky(Symmetric([1.0 2.0; 2.0 1.0], :U); check=false))
        @test !issuccess(cholesky(Symmetric([0.0 0.0; 0.0 1.0], :U); check=false))
    end

    @testset "solnp R-order branch: failed factorization is caught, same report as the portable branch" begin
        for (name, f, x0) in CASES
            a = SP.solnp(copy(x0), f; control=Dict("trace" => 0), r_order=false)
            b = try
                SP.solnp(copy(x0), f; control=Dict("trace" => 0), r_order=true)
            catch e
                e
            end
            @test !(b isa Exception)                 # the RLinAlgError of MvROrder.chol must not escape
            b isa Exception && continue
            @test b.convergence == 2
            @test b.convergence == a.convergence
            @test b.nfuneval == a.nfuneval
            @test b.outer_iter == a.outer_iter
            @test isequal(b.pars, a.pars)
            @test isequal(b.lagrange, a.lagrange)
            @test !all(isfinite, b.hessian)
        end
    end
else
    @info "R-order path not available here ($(MR.WHY[])): the R-order Cholesky failure tests are skipped"
end
