# Lets the result of the exported `cumul` (R class "cumul.rma") be passed to `plot_cumul` and `forest_cumul_trace`.
# The two plot functions read the fields of the NamedTuple made by the internal `cumul_plot_data`; this converts the
# R-style result into the same fields.

function _cumul_fields(x::CumulRma)
    d = getfield(x, :d)
    key(k) = Symbol(replace(k, "." => "_"))
    names = Symbol[]; vals = Any[]
    for k in ("k", "estimate", "se", "zval", "tval", "pval", "ci.lb", "ci.ub", "Q", "Qp", "tau2", "I2", "H2",
              "slab", "ids", "slab.null", "order", "digits", "transf", "level", "test", "measure")
        # R: a result made with 'transf' has no x$measure (NULL), and the plot labels are then the generic ones
        haskey(d, k) || (k == "measure" ? (push!(names, :measure); push!(vals, nothing)) : nothing; continue)
        push!(names, key(k)); push!(vals, d[k])
    end
    NamedTuple{Tuple(names)}(Tuple(vals))
end

plot_cumul(x::CumulRma; kwargs...) = plot_cumul(_cumul_fields(x); kwargs...)
forest_cumul_trace(x::CumulRma; kwargs...) = forest_cumul_trace(_cumul_fields(x); kwargs...)
