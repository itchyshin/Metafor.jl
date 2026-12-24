# SPDX-License-Identifier: GPL-2.0-only
# Run every Julia test suite and print one table: suite, passed, failed, skipped, seconds.
#
# Usage, from the repository root:
#   julia --project=. test/port/run_all.jl                # all suites, one at a time
#   julia --project=. test/port/run_all.jl --jobs 2       # two at a time
#   julia --project=. test/port/run_all.jl --out FILE.md  # also save the table
#   julia --project=. test/port/run_all.jl s1 rma_uni      # only suites whose name contains these
#
# Each suite runs in its own Julia process. Thread use is capped: OPENBLAS_NUM_THREADS=1, and
# JULIA_NUM_THREADS = max(1, 2 ÷ jobs), so the whole run uses about 2 cores. A suite that runs
# longer than --timeout seconds (default 3600) is stopped and reported as failed. No external
# `timeout` command is needed. "failed" counts failed tests plus errors; "skipped" counts tests
# marked broken or skipped; a suite that runs no tests counts as 1 failure. Full output for each suite is kept in a log folder printed at the end.

using Dates, Printf

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

function parse_args(args)
    jobs, out, timeout, filters = 1, nothing, 3600.0, String[]
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--jobs";        jobs = parse(Int, args[i+1]); i += 2
        elseif a == "--out";     out = args[i+1]; i += 2
        elseif a == "--timeout"; timeout = parse(Float64, args[i+1]); i += 2
        else push!(filters, a); i += 1
        end
    end
    (jobs = max(jobs, 1), out = out, timeout = timeout, filters = filters)
end

# Files named like suites that are really helpers included by other suites (they fail when run alone).
const HELPERS = ("runtests_datasets_load.jl",)   # included by runtests_rma_glmm/methods/util.jl after Metafor is loaded

function suites(filters)
    # test/dependent.jl is not listed: it is a helper that test/runtests.jl includes (it needs `root`).
    files = [joinpath(ROOT, "test", "runtests.jl")]
    portdir = joinpath(ROOT, "test", "port")
    append!(files, sort([joinpath(portdir, f) for f in readdir(portdir)
                         if startswith(f, "runtests_") && endswith(f, ".jl") && !(f in HELPERS)]))
    filter!(isfile, files)
    label(f) = dirname(f) == portdir ? replace(basename(f), r"^runtests_|\.jl$" => "") :
                                       "test/" * basename(f)
    s = [(label(f), f) for f in files]
    isempty(filters) ? s : filter(x -> any(occursin(p, x[1]) for p in filters), s)
end

# Code run inside each child process: wrap the suite in one testset and report its counts.
const CHILD = raw"""
using Test
const _SUITE = abspath(ARGS[1]); empty!(ARGS)
# Some suites run only when started as the main program (`abspath(PROGRAM_FILE) == @__FILE__`);
# make them see themselves as the main program so their tests run and are counted.
Core.eval(Base, :(PROGRAM_FILE = $_SUITE))
# Test-only packages (JSON) live in the stacked environment test/port/Project.toml; some suites add it themselves.
let d = joinpath(dirname(Base.active_project()), "test", "port"); d in LOAD_PATH || push!(LOAD_PATH, d); end
counts = try
    ts = @testset "suite" begin
        Base.include(Main, _SUITE)
    end
    c = Test.get_test_counts(ts)    # a struct from Julia 1.11 on, a tuple (passes, fails, errors, broken, c_passes, ...) in 1.10
    c isa Tuple ? (c[1] + c[5], c[2] + c[6], c[3] + c[7], c[4] + c[8]) :
    (c.passes + c.cumulative_passes, c.fails + c.cumulative_fails,
     c.errors + c.cumulative_errors, c.broken + c.cumulative_broken)
catch e
    e isa Test.TestSetException ? (e.pass, e.fail, e.error, e.broken) : rethrow()
end
println("\nRUN_ALL_RESULT ", join(counts, " "))
"""

function run_suite(name, file, logdir, threads, timeout)
    log = joinpath(logdir, replace(name, "/" => "_") * ".log")
    cmd = `$(Base.julia_cmd()) --project=$ROOT --startup-file=no -e $CHILD $file`
    env = copy(ENV)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["JULIA_NUM_THREADS"] = string(threads)
    env["JULIA_PKG_OFFLINE"] = "true"
    t0 = time()
    timed_out = false
    open(log, "w") do io
        p = run(pipeline(setenv(Cmd(cmd; dir = ROOT), env); stdout = io, stderr = io); wait = false)
        if timedwait(() -> process_exited(p), timeout; pollint = 1.0) == :timed_out
            timed_out = true
            kill(p); wait(p)
        else
            wait(p)
        end
    end
    secs = time() - t0
    m = match(r"RUN_ALL_RESULT (\d+) (\d+) (\d+) (\d+)", read(log, String))
    if m === nothing
        note = timed_out ? "stopped after $(round(Int, timeout)) s" : "did not finish, see log"
        return (name = name, passed = 0, failed = 1, skipped = 0, seconds = secs, note = note, log = log)
    end
    p_, f_, e_, b_ = parse.(Int, m.captures)
    if p_ + f_ + e_ + b_ == 0   # a suite that runs no tests has checked nothing: count it as failed
        return (name = name, passed = 0, failed = 1, skipped = 0, seconds = secs, note = "ran no tests", log = log)
    end
    (name = name, passed = p_, failed = f_ + e_, skipped = b_, seconds = secs,
     note = e_ > 0 ? "$e_ error(s)" : "", log = log)
end

function table(rows)
    io = IOBuffer()
    println(io, "| suite | passed | failed | skipped | seconds | note |")
    println(io, "|---|---:|---:|---:|---:|---|")
    for r in rows
        @printf(io, "| %s | %d | %d | %d | %.1f | %s |\n", r.name, r.passed, r.failed, r.skipped, r.seconds, r.note)
    end
    @printf(io, "| **total** | %d | %d | %d | %.1f | |\n", sum(r.passed for r in rows; init = 0),
            sum(r.failed for r in rows; init = 0), sum(r.skipped for r in rows; init = 0),
            sum(r.seconds for r in rows; init = 0.0))
    String(take!(io))
end

function main(args)
    opt = parse_args(args)
    todo = suites(opt.filters)
    threads = max(1, 2 ÷ opt.jobs)
    logdir = mktempdir(; cleanup = false)
    println("Running ", length(todo), " suites, ", opt.jobs, " at a time, ", threads, " thread(s) each.")
    t0 = time()
    rows = asyncmap(todo; ntasks = opt.jobs) do (name, file)
        r = run_suite(name, file, logdir, threads, opt.timeout)
        println(rpad(name, 45), r.failed == 0 ? "ok    " : "FAILED", @sprintf(" %7.1f s", r.seconds))
        flush(stdout)
        r
    end
    wall = time() - t0
    txt = table(rows)
    println("\n", txt)
    @printf("Wall-clock time: %.1f s. Logs: %s\n", wall, logdir)
    if opt.out !== nothing
        open(opt.out, "w") do io
            println(io, "# Julia test run, ", Dates.format(now(), "yyyy-mm-dd HH:MM"), "\n")
            println(io, "Command: `julia --project=. test/port/run_all.jl", isempty(args) ? "" : " " * join(args, " "), "`  ")
            println(io, "Julia ", VERSION, "; ", opt.jobs, " suites at a time; ", threads,
                    " thread(s) each; OPENBLAS_NUM_THREADS=1.  ")
            @printf(io, "Wall-clock time: %.1f s.\n\n", wall)
            print(io, txt)
            println(io, "\n\"failed\" counts failed tests plus errors. \"skipped\" counts tests marked broken or skipped.")
        end
        println("Table saved to ", opt.out)
    end
    any(r -> r.failed > 0, rows) ? 1 : 0
end

exit(main(ARGS))
