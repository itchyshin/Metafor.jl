# SPDX-License-Identifier: GPL-2.0-only
# selmodel(): the port's own error for an optimizer it does not translate lists the optimizers that are available.
# The text is the port's (NotImplementedInPort), not one of R's, and it left out nloptr, which works for type "stepcon"
# with algorithm NLOPT_LN_COBYLA.
using Test
using Metafor

@testset "selmodel: message for an optimizer that is not translated" begin
    fit = rma([0.1, 0.3, -0.2, 0.6, 0.8, -0.7], fill(0.2, 6); method="FE")
    err = try
        selmodel(fit; type="beta", control=(optimizer="ucminf",)); nothing
    catch e
        e
    end
    @test err isa Metafor.NotImplementedInPort
    @test occursin("nlminb, solnp and nloptr (type 'stepcon' with algorithm 'NLOPT_LN_COBYLA') are available", err.msg)
    # nloptr itself: taken for stepcon, refused for another type with its own message
    @test_throws Metafor.NotImplementedInPort selmodel(fit; type="beta", control=(optimizer="nloptr",))
end
