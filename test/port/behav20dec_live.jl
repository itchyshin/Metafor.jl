# SPDX-License-Identifier: GPL-2.0-or-later
# Stop messages and warnings against live R metafor 5.3-4 (behaviour lane, 20 Dec 2026). Nothing is stored: every expected
# value comes from R at test time. METAFOR_R_LIBS points at the library; without R the callers skip.
using Test, Logging, JSON
isdefined(Main, :Metafor) || @eval using Metafor

module Behav20dec
using Test, Logging, JSON
const MP = Main.Metafor
const RLIB = get(ENV, "METAFOR_R_LIBS", "/Users/z3437171/metafor-work/Rlib-5.3-4")
available() = Sys.which("Rscript") !== nothing && isdir(RLIB)

const PRELUDE = raw"""
suppressPackageStartupMessages(library(metafor, lib.loc=Sys.getenv("RLIB")))
stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
dat$grp <- rep(1:4, length.out=13)
dat$two <- rep(c("x","y"), length.out=13)
dat$one <- rep(c("a","b","b"), length.out=13)
out <- list()
out$data <- list(value=sprintf("%.17g", c(dat$yi, dat$vi, dat$ablat, dat$year)))
run <- function(id, expr) {
  w <- character()
  r <- tryCatch({ withCallingHandlers(expr, warning=function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
                  list() }, error=function(e) list(error=conditionMessage(e)))
  r$warnings <- as.list(w)
  out[[id]] <<- r
}
"""

function r_run(cases)          # cases: id => R expression
    code = join(("run($(repr(k)), {$v})\n" for (k, v) in cases))
    mktempdir() do d
        s, o = joinpath(d, "s.R"), joinpath(d, "o.json")
        write(s, PRELUDE * code * "jsonlite::write_json(out, Sys.getenv('OUT'), auto_unbox=FALSE)\n")
        run(addenv(`$(Sys.which("Rscript")) $s`, "RLIB" => RLIB, "OUT" => o))
        JSON.parsefile(o)
    end
end

# dat.bcg with the columns made in PRELUDE
function bcg(O)
    v = parse.(Float64, O["data"]["value"])
    (yi=v[1:13], vi=v[14:26], ablat=v[27:39], year=v[40:52], trial=collect(1:13), grp=[mod1(i, 4) for i in 1:13],
     two=[isodd(i) ? "x" : "y" for i in 1:13], one=[mod1(i, 3) == 1 ? "a" : "b" for i in 1:13])
end

norm_msg(s) = join(split(replace(String(s), r"['‘’“”\"]" => "'")), " ")
errtxt(e) = e isa Union{ArgumentError,ErrorException} ? e.msg : sprint(showerror, e)

struct Collect <: AbstractLogger; w::Vector{String}; end
Logging.min_enabled_level(::Collect) = Logging.Warn
Logging.shouldlog(::Collect, a...) = true
Logging.handle_message(l::Collect, level, msg, a...; k...) = (push!(l.w, string(msg)); nothing)

# (result, stop message or nothing, warnings)
function port(call)
    lg = Collect(String[])
    got, err = try (with_logger(call, lg), nothing) catch e; (nothing, errtxt(e)) end
    got, err, String[norm_msg(x) for x in lg.w]
end

function same_stop(call, rec)
    msg = port(call)[2]
    msg !== nothing && norm_msg(msg) == norm_msg(rec["error"][1]) || println("R:    ", rec["error"][1], "\nport: ", msg)
    @test msg !== nothing && norm_msg(msg) == norm_msg(rec["error"][1])
end

function same_warnings(call, rec)
    got, err, w = port(call)
    @test err === nothing
    @test sort(w) == sort(String[norm_msg(x[1]) for x in rec["warnings"]])
    got
end
end # module
