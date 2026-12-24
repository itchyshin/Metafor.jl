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

# ------------------------------------------------------------------------------------------------------------ list.rma coercions
# R: as.data.frame(), as.matrix(), head(), tail() and `[` work on every object of class "list.rma". These results are
# list.rma objects in R but have their own types here, defined after the coercion file, so their methods are added here.

"R: matreg predict() result, class c(\"predict.matreg\", \"list.rma\"): pred, se, ci.lb, ci.ub, [X], slab, digits, transf, ddf."
function _as_rmalist(x::MatregPredict)
    nt = Pair{Symbol,Any}[:pred => x.pred, :se => x.se, :ci_lb => x.ci_lb, :ci_ub => x.ci_ub]
    x.X === nothing || push!(nt, :X => RArray(Matrix{Float64}(x.X); dimnames=(nothing, x.X_colnames)))
    push!(nt, :slab => _slabs(x), :digits => x.digits, :transf => x.transf, :ddf => x.ddf)
    return RmaList(NamedTuple(nt), "list.rma")
end

# leave1out() of an rma.mh / rma.peto fit: the public elements of the struct, then slab (R class "list.rma")
function _as_rmalist(x::Leave1outRma)
    ex = get(_L1O_EXTRA, getfield(x, :estimate), (;))
    dig = get(ex, :digits, nothing)
    return RmaList(merge(_nt(x), dig === nothing ? (;) : (digits=deepcopy(dig),), (; transf=get(ex, :transf, false) === true)), "list.rma")
end

# cumul() (R class c("list.rma", "cumul.rma")): the columns before 'slab' in R's order, then slab and transf
function _as_rmalist(x::CumulRma)
    ks = [k for k in _CUMUL_COLS if haskey(x, k)]
    nt = NamedTuple{Tuple(Symbol.(replace.(ks, "." => "_")))}(Tuple(Float64.(x[k]) for k in ks))
    dig = haskey(x, "digits") ? (digits=deepcopy(x["digits"]),) : (;)
    return RmaList(merge(nt, (slab=string.(x["slab"]),), dig, (transf=get(x, "transf", false) === true,)), "list.rma")
end

as_data_frame(x::Union{MatregPredict,Leave1outRma,CumulRma}) = as_data_frame_list_rma(x)
# R: an influence() result (class "infl.rma.uni") has no as.data.frame() method; its parts 'inf' and 'dfbs' do
as_data_frame(::InflRma) = throw(ArgumentError("cannot coerce class ‘\"infl.rma.uni\"’ to a data.frame"))
as_matrix(x::Union{MatregPredict,Leave1outRma,CumulRma}) = as_matrix_list_rma(x)
head(x::Union{MatregPredict,Leave1outRma,CumulRma}, n::Integer=6) = head_list_rma(x, n)
tail(x::Union{MatregPredict,Leave1outRma,CumulRma}, n::Integer=6) = tail_list_rma(x, n)
Base.getindex(x::Union{MatregPredict,Leave1outRma,CumulRma}, i, ::Colon) = subset_list_rma(x, i)

# R: confint() of a selection model: as.data.frame.confint.rma() and as.data.frame.list.confint.rma()
as_data_frame_confint(x::SelmodelConfint; fixed::Bool=x.fixed !== nothing, random::Bool=x.random !== nothing) = _confint_table(x, fixed, random)
as_data_frame(x::SelmodelConfint; kwargs...) = as_data_frame_confint(x; kwargs...)
function as_data_frame_list_confint(x::ListSelmodelConfint)
    tabs = filter(!isnothing, [as_data_frame_confint(p) for p in x.parts])
    rows = reduce(vcat, [String.(t.dimnames[1]) for t in tabs])
    return RArray(reduce(vcat, [parent(t) for t in tabs]); dimnames=(rows, ["estimate", "ci.lb", "ci.ub"]))
end
as_data_frame(x::ListSelmodelConfint) = as_data_frame_list_confint(x)

# R: cumul() of an rma.ls fit stops with this text (the class has no method of its own and falls through to a default stop)
InfluenceFamily.cumul(x::RmaLs, args...; kwargs...) = throw(ArgumentError("Method not available for objects of class \"rma.ls\"."))
