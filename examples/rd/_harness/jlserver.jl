# One long-lived Julia session that runs queued example scripts (shared CPU budget: one Julia process).
# Request: the script path in .../examples/rd/_out/queue/jl/<name>.req (Python worktree); result <name>.log, <name>.done
const Q = get(ENV, "RD_QUEUE_DIR", joinpath(dirname(@__DIR__), "_out", "queue", "jl"))
mkpath(Q)
using Metafor
println("jlserver ready"); flush(stdout)
while true
    reqs = sort(filter(f -> endswith(f, ".req"), readdir(Q)))
    if isempty(reqs); sleep(0.5); continue; end
    r = joinpath(Q, reqs[1]); name = r[1:end-4]
    path = strip(read(r, String)); rm(r)
    t0 = time(); status = "OK"
    open(name * ".log", "w") do io
        redirect_stdout(io) do; redirect_stderr(io) do
            m = Module(:RdExample)
            Core.eval(m, :(include(p) = Base.include($m, p)))
            try
                Base.include(m, path)
            catch e
                status = "FAIL"
                showerror(io, e, catch_backtrace()[1:min(end, 8)]); println(io)
            end
            try; Base.invokelatest(Core.eval(m, :(isdefined(@__MODULE__, :RdRec) ? RdRec.closeall : () -> nothing))); catch; end
        end; end
    end
    write(name * ".done", "$status $(round(time() - t0, digits=1))s\n")
end
