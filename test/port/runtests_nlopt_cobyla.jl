# SPDX-License-Identifier: GPL-2.0-only
using Metafor, Test

@testset "NLopt COBYLA converges for stepcon" begin
    # R 4.6.0, metafor 5.3-4 and nloptr 2.2.1 return NLopt status 3.
    fit = rma([0.1, 0.3, -0.2, 0.6, 0.8, -0.7], fill(0.2, 6); method="FE")
    selected = selmodel(fit; type="stepcon", steps=[0.2],
                        control=(optimizer="nloptr", maxeval=3000, xtol_rel=1e-6))

    @test selected.delta[1] == 1.0
    @test 0 < selected.delta[2] <= selected.delta[1]
    # The pinned coefficient is from R's arm64 arithmetic. A last-bit change
    # in the portable objective can move COBYLA's endpoint on this flat fit.
    if Metafor._selr_on()
        @test isapprox(selected.delta, [1.0, 0.74083084710044123]; rtol=1e-6, atol=0)
    end
    @test isapprox(selected.ll, -4.3984838923194909; rtol=0, atol=1e-8)
end

@testset "NLopt COBYLA inequality and evaluation budget" begin
    objective(x) = sum(abs2, x .- [1.0, 2.0])
    inequality(x) = [sum(x) - 1.0]
    kwargs = (; inequality, lower=zeros(2), upper=fill(3.0, 2), xtol_rel=1e-8)
    result = Metafor.NativeCobyla.minimize(objective, [0.25, 0.25]; kwargs..., maxeval=500)
    @test (result.status, result.evaluations, result.objective) == (4, 50, 2.0)
    @test result.solution == [1.3258252800649190e-9, 0.99999999867417477]

    limited = Metafor.NativeCobyla.minimize(objective, [0.25, 0.25]; kwargs..., maxeval=5)
    @test (limited.status, limited.evaluations) == (5, 5)
end

@testset "nloptr validates the inequality tolerance width" begin
    fit = rma([0.1, 0.3, -0.2, 0.6, 0.8, -0.7], fill(0.2, 6); method="FE")
    @test_throws ErrorException("Error during the optimization. Use verbose=TRUE and see\n       help(selmodel) for more details on the optimization routines.") begin
        selmodel(fit; type="stepcon", steps=[0.2, 0.5],
                 control=(optimizer="nloptr", tol_constraints_ineq=0.001))
    end
end


@testset "nloptr accepts a one-element absolute tolerance" begin
    fit = rma([0.1, 0.3, -0.2, 0.6, 0.8, -0.7], fill(0.2, 6); method="FE")
    model(tol) = selmodel(fit; type="stepcon", steps=[0.2], retopt=true,
                         control=(optimizer="nloptr", xtol_abs=tol))
    @test model(0.1) == model([0.1])
end
