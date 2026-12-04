# SPDX-License-Identifier: GPL-2.0-only
# Renderer details found in the visual audit of the docs figures (2026-12-01): plotmath labels that are not wrapped in
# expression() (profile titles of multi-component models), Unicode text for simple plotmath, R's italic fonts, text
# colour, joined points (type = "o"), and R's multi-panel cex. The label and font checks need no plotting package;
# the figure checks run only when CairoMakie can be loaded (METAFOR_FIGENV, as in runtests_plots_user_path.jl).
# Run: julia --project=. test/port/runtests_plot_render_labels.jl   (from the Julia worktree root)

using Test
haskey(ENV, "METAFOR_FIGENV") && push!(LOAD_PATH, ENV["METAFOR_FIGENV"])
include(joinpath(@__DIR__, "..", "..", "src", "Metafor.jl"))
using .Metafor
const MP = Metafor

@testset "plotmath labels" begin
    tex(s) = MP._plot_tex_unicode(MP._plot_tex(s))
    # R's bquote() labels of profile() for several components, deparsed without expression()
    @test MP._plot_is_bare_plotmath("\"Profile Plot for\" ~ sigma[2]^2")
    @test MP._plot_is_bare_plotmath("sigma[2]^2 ~ \"Value\"")
    @test !MP._plot_is_bare_plotmath("Risk Ratio")
    @test !MP._plot_is_bare_plotmath("Observed Outcome")
    @test tex("\"Profile Plot for\" ~ tau[1]^2") == "Profile Plot for τ₁²"
    @test tex("sigma[2]^2 ~ \"Value\"") == "σ₂² Value"
    @test tex("paste(\"Profile Plot for \", tau^2)") == "Profile Plot for τ²"
    @test tex("paste(\"Amount of Heterogeneity \", (tau^2))") == "Amount of Heterogeneity (τ²)"
    @test tex("I^2") == "I²"
    # stacked fractions and roots still need LaTeX
    @test tex("z[i] == frac(y[i], sqrt(v[i] + tau^2))") === nothing
    # an index with no Unicode subscript stays LaTeX rather than printing braces
    @test tex("x[ab]") === nothing
end

@testset "fonts" begin
    @test MP._plot_font(Dict{String,Any}("font" => 1.0)) == :regular
    @test MP._plot_font(Dict{String,Any}("font" => 2.0)) == :bold
    @test MP._plot_font(Dict{String,Any}("font" => 3.0)) == :italic
    @test MP._plot_font(Dict{String,Any}("font" => 4.0)) == :bold_italic
    @test MP._plot_font(Dict{String,Any}("font" => 4.0, "family" => "serif")) == "Times Bold Italic"
    @test MP._PLOT_FS ≈ 12 * 100 / 72     # 12 pt on a canvas of 100 units per inch
end

M = MP._load_makie()
if M === nothing
    @info "CairoMakie not available: figure checks skipped (set METAFOR_FIGENV to an environment that has it)"
else
    @testset "rendered figures" begin
        d = MP.load_dataset("dat.bcg")
        dat = MP.escalc("RR"; ai=d.tpos, bi=d.tneg, ci=d.cpos, di=d.cneg)
        res = MP.rma(dat.yi, dat.vi; method="REML")
        pr = MP.profile_rma_uni(res; xlim=(0, 1), steps=10, progbar=false)
        r = MP.plot_profile(NamedTuple(Symbol(k) => v for (k, v) in pr); cline=true)
        fig = MP.render_trace(r.trace; size=(900, 750))
        ax = only(c for c in fig.content if c isa M.Axis)
        @test ax.title[] == "Profile Plot for τ²"                      # Unicode, not a serif LaTeX string
        # type = "o": the points are joined by a line
        @test any(p -> p isa M.Lines && length(p[1][]) >= 10, ax.scene.plots)
        # a recorded three-panel figure on a 12 x 4.5 inch canvas, side by side as par(mfrow = c(1, 3)):
        # one row of axes, and text shrunk by R's factor 0.66 for three columns
        tr = vcat(r.trace, r.trace, r.trace)
        f3 = MP.render_trace(tr; size=(1200, 450), mfrow=(1, 3))
        M.Makie.update_state_before_display!(f3)                     # settle the layout before reading positions
        axs = [c for c in f3.content if c isa M.Axis]
        @test length(axs) == 3
        @test length(unique(round.(Int, [a.scene.viewport[].origin[2] for a in axs]))) == 1
        @test axs[1].xlabelsize[] ≈ 0.66 * MP._PLOT_FS
        # no axis label reaches into the panel next to it
        rights = [a.scene.viewport[].origin[1] + a.scene.viewport[].widths[1] for a in axs]
        lefts = [a.scene.viewport[].origin[1] for a in axs]
        @test all(rights[i] < lefts[i + 1] for i in 1:2)
    end
end
