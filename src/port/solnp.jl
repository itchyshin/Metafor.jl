# SPDX-License-Identifier: GPL-2.0-only
#
# Rsolnp::solnp(): a line-by-line Julia translation of the R functions solnp(), .subnp(), .checkpars(), .checkfun(),
# .checkineq(), .checkeq(), .safefunx(), .solnpctrl() and .vnorm() of the R package Rsolnp 2.0.1 (pure R code), used by
# metafor's selmodel(type = "stepcon") and by selmodel(control = list(optimizer = "solnp")). JLFIX15.
#
# Licence: Rsolnp states "License: GPL-2" (version 2 only, not "or later"), so this translation is GPL-2.0-only.
#
# Credits: Rsolnp by Alexios Galanos and Stefan Theussl (licence GPL-2), a translation of the MATLAB program SOLNP by
# Yinyu Ye (Stanford University): Ye, Y. (1987), Interior Algorithms for Linear, Quadratic, and Linearly Constrained
# Non-Linear Programming, PhD thesis, Stanford University. The algorithm is an augmented Lagrangian method whose
# subproblems are solved by a quasi-Newton (BFGS) step with a three-point line search.
#
# The R-order path uses R's matrix product sequence, LINPACK QR, and reference LAPACK Cholesky and solve.
# The portable path uses Julia's QR, Cholesky and triangular inverse. Trace output (control trace = 1) prints
# the outer iterations (fixed formats, not R's format()); the messages of .subnpmsg() are not printed. The warnings of .safefunx() ("... detected in function call") are raised only with `warn = true` (metafor
# calls solnp() inside suppressWarnings() for the main fit, but not for the LRT fit of tau^2 = 0).

module SolnpPort

using LinearAlgebra, Printf
using ..MvROrder

const EPS = 2.220446049250313e-16
_vnorm(x) = sqrt(sum(abs2, x))
_r_vnorm(x) = sqrt(parentmodule(@__MODULE__)._selr_sum(v * v for v in x))

_col(x::AbstractVector) = reshape(x, :, 1)
_col(x::AbstractMatrix) = x
_rmm(a, b::AbstractMatrix) = MvROrder.mm(_col(a), b)
_rmm(a, b::AbstractVector) = vec(MvROrder.mm(_col(a), _col(b)))

function _r_qrsolve(A::AbstractMatrix, b)
    rows, cols = size(A)
    (rows >= cols && all(isfinite, A) && all(isfinite, b)) || throw(SolnpSingular())
    port = parentmodule(@__MODULE__)
    qr = port._selr_amat(A)
    aux, pivot, rank = port._selr_dqrdc2!(qr)
    rank == cols || throw(SolnpSingular())
    any(iszero, diag(qr)) && throw(SolnpSingular())
    return vec(port._selr_qrcoef(qr, aux, pivot, rank, Matrix(_col(b))))
end

struct SolnpSingular <: Exception end

# R's qr.solve(a, b): least squares; "singular matrix 'a' in solve" when the LINPACK rank (tol 1e-7) < ncol
function _qrsolve(A::AbstractMatrix, b)
    n = size(A, 2)
    F = qr(A, ColumnNorm())
    d = abs.(diag(F.R))
    (isempty(d) || !all(isfinite, A) || any(<(1e-7 * d[1]), d) || size(A, 1) < n) && throw(SolnpSingular())
    return F \ b
end

mutable struct Env
    fun::Function
    eqfun::Function
    ineqfun::Function
    ineqLB::Union{Nothing,Vector{Float64}}
    ineqUB::Union{Nothing,Vector{Float64}}
    LB::Union{Nothing,Vector{Float64}}
    UB::Union{Nothing,Vector{Float64}}
    ind::Vector{Float64}
    nfn::Int
    errors::Int
    warn::Bool
end

function _safefunx(p, env)
    v = env.fun(copy(p))
    if isnan(v) || !isfinite(v)
        # R: warning(paste("\nsolnp-->warning: ", v, " detected in function call...check your function\n"))
        env.warn && @warn "\nsolnp-->warning: $(isnan(v) ? "NaN" : v > 0 ? "Inf" : "-Inf") detected in function call...check your function\n"
        v = 1e24
    end
    Float64(v)
end

_pb(env) = begin
    rows = Matrix{Float64}(undef, 0, 2)
    env.ineqLB === nothing || (rows = vcat(rows, hcat(env.ineqLB, env.ineqUB)))
    env.LB === nothing || (rows = vcat(rows, hcat(env.LB, env.UB)))
    rows
end

"""
    solnp(pars, fun; eqfun=nothing, eqB=nothing, ineqfun=nothing, ineqLB=nothing, ineqUB=nothing, LB=nothing, UB=nothing,
          control=Dict(), warn=false, r_order=false) -> (pars, convergence, values, lagrange, hessian, ineqx0, nfuneval, outer_iter)

Rsolnp::solnp(). `control` keys as R's (rho, outer.iter, inner.iter, delta, tol, trace).
"""
function solnp(pars::Vector{Float64}, fun; eqfun=nothing, eqB=nothing, ineqfun=nothing, ineqLB=nothing, ineqUB=nothing,
               LB=nothing, UB=nothing, control=Dict{String,Any}(), warn::Bool=false, r_order::Bool=false)
    vnorm = r_order ? _r_vnorm : _vnorm
    ind = zeros(11)
    np = length(pars); ind[1] = np
    # .checkpars
    if LB !== nothing
        LB = collect(Float64, LB)
        length(LB) == np || error("\nsolnp-->error: LB length not equal to parameter length\n")
        UB === nothing && (UB = fill(floatmax(Float64) / 2, np))
    end
    if UB !== nothing
        UB = collect(Float64, UB)
        length(UB) == np || error("\nsolnp-->error: UB length not equal to parameter length\n")
        LB === nothing && (LB = fill(-floatmax(Float64) / 2, np))
    end
    (UB !== nothing && any(LB .> UB)) && error("\nsolnp-->error: UB must be greater than LB\n")
    if LB !== nothing && !any(isfinite, LB)
        LB = [isfinite(v) ? v : sign(v) * floatmax(Float64) / 2 for v in LB]
    end
    if UB !== nothing && !any(isfinite, UB)
        UB = [isfinite(v) ? v : sign(v) * floatmax(Float64) / 2 for v in UB]
    end
    (LB !== nothing || UB !== nothing) && (ind[10] = 1)
    empty = p -> Float64[]
    env = Env(fun, empty, empty, nothing, nothing, LB, UB, ind, 0, 0, warn)
    # .checkfun
    funv = Float64(fun(copy(pars)))
    env.nfn += 1
    ineqx0 = Float64[]
    nineq = 0
    if ineqfun !== nothing
        ineqv = collect(Float64, ineqfun(copy(pars)))
        ineqLB === nothing && error("\nsolnp-->error: inequality function given without lower bounds\n")
        ineqUB === nothing && error("\nsolnp-->error: inequality function given without upper bounds\n")
        ineqLB = collect(Float64, ineqLB); ineqUB = collect(Float64, ineqUB)
        length(ineqLB) == length(ineqv) || error("\nsolnp-->error: inequality function returns vector of different length to\n\t\t\t\t\t\t\tinequality lower bounds\n")
        length(ineqUB) == length(ineqv) || error("\nsolnp-->error: inequality function returns vector of different length to\n\t\t\t\t\t\t\tinequality upper bounds\n")
        any(ineqLB .> ineqUB) && error("\nsolnp-->error: ineqUB must be greater than ineqLB\n")
        env.ineqLB = ineqLB; env.ineqUB = ineqUB
        env.ineqfun = p -> collect(Float64, ineqfun(p))
        ind[4] = 1
        nineq = length(ineqLB); ind[5] = nineq
        lbx = [isfinite(v) ? v : -1e10 for v in ineqLB]
        ubx = [isfinite(v) ? v : 1e10 for v in ineqUB]
        ineqx0 = (lbx .+ ubx) ./ 2
    else
        ineqv = Float64[]
    end
    neq = 0
    if eqfun !== nothing
        eqv = collect(Float64, eqfun(copy(pars)))
        eqB = collect(Float64, eqB)
        length(eqv) == length(eqB) || error("\nsolnp-->error: equality function returns vector of different length\n\t\t\t\t\t\t\tto equality value\n")
        env.eqfun = p -> collect(Float64, eqfun(p)) .- eqB
        eqv = eqv .- eqB
        ind[7] = 1; neq = length(eqB); ind[8] = neq
    else
        eqv = Float64[]
    end
    (ind[10] == 1 || ind[4] == 1) && (ind[11] = 1)
    pb = _pb(env)
    # .solnpctrl
    ctl = Dict(replace(lowercase(String(k)), "_" => ".") => v for (k, v) in pairs(control))
    getc(nm, d) = (h = [k for k in keys(ctl) if startswith(k, nm)]; isempty(h) ? d : Float64(ctl[nm]))
    rho = getc("rho", 1.0); maxit = getc("outer.iter", 400.0); minit = getc("inner.iter", 800.0)
    delta = getc("delta", 1e-7); tol = getc("tol", 1e-8); trace = getc("trace", 1.0)
    tc = nineq + neq
    j = funv; jh = [funv]
    tt = zeros(3)
    if tc > 0
        lambda = zeros(tc)
        constraint = [eqv; ineqv]
        if ind[4] == 1
            c_ = constraint[neq+1:tc]
            testmin = [min(c_[i] - env.ineqLB[i], env.ineqUB[i] - c_[i]) for i in 1:nineq]
            all(>(0), testmin) && (ineqx0 = copy(c_))
            constraint[neq+1:tc] = c_ .- ineqx0
        end
        tt[2] = vnorm(constraint)
        max(tt[2] - 10 * tol, nineq) <= 0 && (rho = 0.0)
    else
        lambda = [0.0]
    end
    p = [ineqx0; pars]
    hessv = Matrix{Float64}(I, np + nineq, np + nineq)
    mu = Float64(np)
    iter = 0
    ob = [funv; eqv; ineqv]
    vscale = Float64[]
    while iter < maxit
        iter += 1
        sctrl = (rho, minit, delta, tol)
        vscale = ind[7] == 1 ? [ob[1]; fill(maximum(abs.(ob[2:neq+1])), neq)] : [1.0]
        vscale = ind[11] == 0 ? [vscale; p] : [vscale; ones(length(p))]
        vscale = [min(max(abs(x), tol), 1 / tol) for x in vscale]
        res = _subnp(p, lambda, ob, hessv, mu, vscale, sctrl, env, r_order)
        env.errors == 1 && (maxit = iter)
        p = res.p; lambda = res.y; hessv = res.hessv; mu = res.lambda
        temp = p[nineq+1:nineq+np]
        funv = _safefunx(temp, env)
        env.nfn += 1
        trace != 0 && print("\nIter: ", iter, " fn: ", Printf.@sprintf("%.4f", funv), "\t Pars: ", join([Printf.@sprintf("%.10f", z) for z in temp], " "))
        eqv = env.eqfun(copy(temp)); ineqv = env.ineqfun(copy(temp))
        ob = [funv; eqv; ineqv]
        tt[1] = (j - ob[1]) / max(abs(ob[1]), 1)
        j = ob[1]
        if tc > 0
            constraint = ob[2:tc+1]
            if ind[4] == 1
                c_ = constraint[neq+1:tc]
                tempv = [c_ .- pb[1:nineq, 1]; pb[1:nineq, 2] .- c_]
                minimum(tempv) > 0 && (p[1:nineq] = c_)
                constraint[neq+1:tc] = c_ .- p[1:nineq]
            end
            tt[3] = vnorm(constraint)
            if tt[3] < 10 * tol
                rho = 0.0
                mu = min(mu, tol)
            end
            tt[3] < 5 * tt[2] && (rho = rho / 5)
            tt[3] > 10 * tt[2] && (rho = 5 * max(rho, sqrt(tol)))
            if max(tol + tt[1], tt[2] - tt[3]) <= 0
                lambda = zeros(length(lambda))
                hessv = Matrix(Diagonal(diag(hessv)))
            end
            tt[2] = tt[3]
        end
        vnorm([tt[1], tt[2]]) <= tol && (maxit = iter)
        push!(jh, j)
    end
    ind[4] == 1 && (ineqx0 = p[1:nineq])
    p = p[nineq+1:nineq+np]
    convergence = env.errors == 1 ? 2 : vnorm([tt[1], tt[2]]) <= tol ? 0 : 1
    return (pars=p, convergence=convergence, values=jh, lagrange=lambda, hessian=hessv, ineqx0=ineqx0,
            nfuneval=env.nfn, outer_iter=iter, vscale=vscale)
end

function _subnp(pars, yy, ob, hessv, lambda, vscale, ctrl, env, r_order)
    matmul = r_order ? _rmm : (*)
    vnorm = r_order ? _r_vnorm : _vnorm
    inner(a, b) = r_order ? only(_rmm(a', b)) : dot(a, b)
    qrsolve = r_order ? _r_qrsolve : _qrsolve
    rho, maxit, delta, tol = ctrl
    ind = env.ind
    neq = Int(ind[8]); nineq = Int(ind[5]); np = Int(ind[1])
    ch = 1
    alp = [0.0, 0.0, 0.0]
    nc = neq + nineq
    npic = np + nineq
    p0 = copy(pars)
    pb = _pb(env)
    sob = zeros(3)
    ob = ob ./ vscale[1:nc+1]
    p0 = p0 ./ vscale[neq+2:nc+np+1]
    mm = 0
    if ind[11] == 1
        mm = ind[10] == 0 ? nineq : npic
        pb = pb ./ hcat(vscale[neq+2:neq+mm+1], vscale[neq+2:neq+mm+1])
    end
    yy = copy(yy)
    nc > 0 && (yy = vscale[2:nc+1] .* yy ./ vscale[1])
    vs = vscale[neq+2:nc+np+1]
    hessv = hessv .* (matmul(vs, vs')) ./ vscale[1]
    j = ob[1]
    if ind[4] == 1
        a = ind[7] == 0 ? hcat(-Matrix{Float64}(I, nineq, nineq), zeros(nineq, np)) :
            vcat(hcat(zeros(neq, nineq), zeros(neq, np)), hcat(-Matrix{Float64}(I, nineq, nineq), zeros(nineq, np)))
    elseif ind[7] == 1
        a = zeros(neq, np)
    else
        a = zeros(1, np)
    end
    g = zeros(npic)
    p = p0[1:npic]
    b = zeros(0)
    vsp = vscale[nc+2:nc+np+1]
    function fullob(pp)
        tmpv = pp[nineq+1:npic] .* vsp
        funv = _safefunx(tmpv, env)
        eqv = env.eqfun(copy(tmpv)); ineqv = env.ineqfun(copy(tmpv))
        env.nfn += 1
        [funv; eqv; ineqv] ./ vscale[1:nc+1]
    end
    function bail(pp)
        y_ = 0.0
        hv = vscale[1] .* hessv ./ (matmul(vs, vs'))
        env.errors = 1
        return (p=pp .* vs, y=nc > 0 ? zeros(nc) : [0.0], hessv=hv, lambda=lambda)
    end
    if nc > 0
        constraint = ob[2:nc+1]
        for i in 1:np
            p0[nineq+i] += delta
            obx = fullob(p0)
            g[nineq+i] = (obx[1] - j) / delta
            a[:, nineq+i] = (obx[2:nc+1] .- constraint) ./ delta
            p0[nineq+i] -= delta
        end
        if ind[4] == 1
            constraint[neq+1:neq+nineq] = constraint[neq+1:neq+nineq] .- p0[1:nineq]
        end
        b = matmul(a, p0) .- constraint
        ch = -1
        alp[1] = tol - maximum(abs.(constraint))
        if alp[1] <= 0
            ch = 1
            if ind[11] == 0
                system = matmul(a, a')
                solution = r_order ? vec(MvROrder.solve(system, _col(constraint))) : system \ constraint
                p0 = p0 .- matmul(a', solution)
                alp[1] = 1
            end
        end
        if alp[1] <= 0
            push!(p0, 1.0)                     # p0[npic + 1] = 1
            a = hcat(a, -constraint)
            cx = [zeros(npic); 1.0]
            dx = ones(npic + 1)
            go = 1.0
            minit = 0
            while go >= tol
                minit += 1
                gap = [min(p0[i] - pb[i, 1], pb[i, 2] - p0[i]) for i in 1:mm]
                dx[1:mm] = gap
                dx[npic+1] = p0[npic+1]
                if ind[10] == 0
                    dx[mm+1:npic] .= max(maximum([dx[1:mm]; 100.0]), -Inf)
                end
                y = try
                    qrsolve(Matrix(matmul(a, Diagonal(dx))'), dx .* cx)
                catch e
                    e isa SolnpSingular || rethrow()
                    return bail(p0[1:length(vs)])
                end
                v = dx .* (dx .* (cx .- matmul(a', y)))
                if v[npic+1] > 0
                    z = p0[npic+1] / v[npic+1]
                    for i in 1:mm
                        if v[i] < 0
                            z = min(z, -(pb[i, 2] - p0[i]) / v[i])
                        elseif v[i] > 0
                            z = min(z, (p0[i] - pb[i, 1]) / v[i])
                        end
                    end
                    if z >= p0[npic+1] / v[npic+1]
                        p0 = p0 .- z .* v
                    else
                        p0 = p0 .- 0.9 .* z .* v
                    end
                    go = p0[npic+1]
                    minit >= 10 && (go = 0.0)
                else
                    go = 0.0
                    minit = 10
                end
            end
            a = a[:, 1:npic]
            b = matmul(a, p0[1:npic])
        end
    end
    p = p0[1:npic]
    y = nc > 0 ? zeros(nc) : [0.0]
    if ch > 0
        ob = fullob(p)
    end
    j = ob[1]
    ind[4] == 1 && (ob[neq+2:nc+1] = ob[neq+2:nc+1] .- p[1:nineq])
    if nc > 0
        ob[2:nc+1] = ob[2:nc+1] .- matmul(a, p) .+ b
        j = ob[1] - inner(yy, ob[2:nc+1]) + rho * vnorm(ob[2:nc+1])^2
    end
    minit = 0
    yg = zeros(npic); sx = zeros(npic)
    reduce = Inf
    ptt = zeros(npic, 3)
    ob1 = ob; ob2 = ob; ob3 = ob
    while minit < maxit
        minit += 1
        if ch > 0
            for i in 1:np
                p[nineq+i] += delta
                obm = fullob(p)
                ind[4] == 1 && (obm[neq+2:nc+1] = obm[neq+2:nc+1] .- p[1:nineq])
                if nc > 0
                    obm[2:nc+1] = obm[2:nc+1] .- matmul(a, p) .+ b
                    obmv = obm[1] - inner(yy, obm[2:nc+1]) + rho * vnorm(obm[2:nc+1])^2
                else
                    obmv = obm[1]
                end
                g[nineq+i] = (obmv - j) / delta
                p[nineq+i] -= delta
            end
            ind[4] == 1 && (g[1:nineq] .= 0.0)
        end
        if minit > 1
            yg = g .- yg
            sx = p .- sx
            sc1 = r_order ? only(_rmm(_rmm(sx', hessv), sx)) : dot(sx, hessv * sx)
            sc2 = inner(sx, yg)
            if sc1 * sc2 > 0
                sx = matmul(hessv, sx)
                hessv = hessv .- matmul(sx, sx') ./ sc1 .+ matmul(yg, yg') ./ sc2
            end
        end
        dx = fill(0.01, npic)
        if ind[11] == 1
            gap = [min(p[i] - pb[i, 1], pb[i, 2] - p[i]) for i in 1:mm]
            gap = gap .+ sqrt(EPS)
            dx[1:mm] = 1 ./ gap
            if ind[10] == 0
                dx[mm+1:npic] .= minimum([dx[1:mm]; 0.01])
            end
        end
        go = -1.0
        lambda = lambda / 10
        p0 = p
        while go <= 0
            M = hessv .+ lambda .* Matrix(Diagonal(dx .* dx))
            cz = try
                if r_order
                    C = MvROrder.chol(M)
                    MvROrder.solve(C, Matrix{Float64}(I, size(C)...))
                else
                    C = cholesky(Symmetric(M, :U); check=false)
                    issuccess(C) || return bail(p)
                    inv(UpperTriangular(C.U))
                end
            catch
                return bail(p)
            end
            all(isfinite, cz) || return bail(p)
            czm = Matrix(cz)
            ygc = matmul(czm', g)
            if nc == 0
                u = -matmul(czm, ygc)
            else
                y = try
                    qrsolve(matmul(czm', a'), ygc)
                catch e
                    e isa SolnpSingular || rethrow()
                    return bail(p)
                end
                u = -matmul(czm, ygc .- matmul(matmul(czm', a'), y))
            end
            p0 = u[1:npic] .+ p
            if ind[11] == 0
                go = 1.0
            else
                go = minimum([p0[1:mm] .- pb[:, 1]; pb[:, 2] .- p0[1:mm]])
                lambda = 3 * lambda
            end
        end
        alp[1] = 0.0
        ob1 = ob; ob2 = ob1
        sob[1] = j; sob[2] = j
        ptt = hcat(p, p, p0)
        alp[3] = 1.0
        ob3 = fullob(ptt[:, 3])
        sob[3] = ob3[1]
        ind[4] == 1 && (ob3[neq+2:nc+1] = ob3[neq+2:nc+1] .- ptt[1:nineq, 3])
        if nc > 0
            ob3[2:nc+1] = ob3[2:nc+1] .- matmul(a, ptt[:, 3]) .+ b
            sob[3] = ob3[1] - inner(yy, ob3[2:nc+1]) + rho * vnorm(ob3[2:nc+1])^2
        end
        go = 1.0
        while go > tol
            alp[2] = (alp[1] + alp[3]) / 2
            ptt[:, 2] = (1 - alp[2]) .* p .+ alp[2] .* p0
            ob2 = fullob(ptt[:, 2])
            sob[2] = ob2[1]
            ind[4] == 1 && (ob2[neq+2:nc+1] = ob2[neq+2:nc+1] .- ptt[1:nineq, 2])
            if nc > 0
                ob2[2:nc+1] = ob2[2:nc+1] .- matmul(a, ptt[:, 2]) .+ b
                sob[2] = ob2[1] - inner(yy, ob2[2:nc+1]) + rho * vnorm(ob2[2:nc+1])^2
            end
            obm = maximum(sob)
            if obm < j
                obn = minimum(sob)
                go = tol * (obm - obn) / (j - obm)
            end
            condif1 = sob[2] >= sob[1]
            condif2 = sob[1] <= sob[3] && sob[2] < sob[1]
            condif3 = sob[2] < sob[1] && sob[1] > sob[3]
            if condif1
                sob[3] = sob[2]; ob3 = ob2; alp[3] = alp[2]; ptt[:, 3] = ptt[:, 2]
            end
            if condif2
                sob[3] = sob[2]; ob3 = ob2; alp[3] = alp[2]; ptt[:, 3] = ptt[:, 2]
            end
            if condif3
                sob[1] = sob[2]; ob1 = ob2; alp[1] = alp[2]; ptt[:, 1] = ptt[:, 2]
            end
            go >= tol && (go = alp[3] - alp[1])
        end
        sx = copy(p)
        yg = copy(g)
        ch = 1
        obn = minimum(sob)
        j <= obn && (maxit = minit)
        reduce = (j - obn) / (1 + abs(j))
        reduce < tol && (maxit = minit)
        condif1 = sob[1] < sob[2]
        condif2 = sob[3] < sob[2] && sob[1] >= sob[2]
        condif3 = sob[1] >= sob[2] && sob[3] >= sob[2]
        if condif1
            j = sob[1]; p = ptt[:, 1]; ob = ob1
        end
        if condif2
            j = sob[3]; p = ptt[:, 3]; ob = ob3
        end
        if condif3
            j = sob[2]; p = ptt[:, 2]; ob = ob2
        end
    end
    p = p .* vs
    nc > 0 && (y = vscale[1] .* y ./ vscale[2:nc+1])
    hessv = vscale[1] .* hessv ./ (matmul(vs, vs'))
    return (p=p, y=y, hessv=hessv, lambda=lambda)
end

end # module SolnpPort
