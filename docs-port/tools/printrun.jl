# SPDX-License-Identifier: GPL-2.0-only
# Run the Julia snippet shown on a page and write what it prints (stdout) to the output file.
#   julia --project=<env with Metafor and Metadat> printrun.jl <snippet.jl> <out.txt> [workdir]
# The snippet is run statement by statement, unedited. What it prints is kept in order; where a top-level assignment creates a
# fitted model or result object, the output of `show` for it is added under its name (first line "#MIXED"; "#NATIVE" when
# there is none). A `show` that raises is listed under "#NOTES" at the end.
# Nothing is typed or edited: the text is what Julia printed.
using Metafor
const SRC, OUT = ARGS[1], ARGS[2]
const WORKDIR = length(ARGS) >= 3 ? ARGS[3] : pwd()
const SKIP = Set(["Escalc", "EscalcFrame", "EsFrame", "EsCol", "EsFactor", "ECol", "EFactor", "HelperFrame", "HFactor", "HMatrix", "MatrixColumn", "NamedVec", "RArray", "RFactor", "RFrame", "RList", "FmtChar", "DataFrame"])
function resultlike(v)
    v === nothing && return false
    T = typeof(v)
    pm = string(parentmodule(T))
    (startswith(pm, "Metafor") || startswith(pm, "MixedModels")) || return false
    string(nameof(T)) in SKIP && return false
    true
end
src = read(SRC, String)
mod = Module(:PageRun)
Core.eval(mod, :(using Metafor))
ex = Meta.parseall(src)
pieces = String[]; notes = String[]; naug = Ref(0)
tmp = tempname()
failed = nothing
cd(WORKDIR) do
    for st in ex.args
        st isa LineNumberNode && continue
        val = nothing
        try
            open(tmp, "w") do io
                redirect_stdout(io) do
                    val = Core.eval(mod, st)
                end
            end
        catch e
            e isa LoadError && (e = e.error)
            global failed = sprint(showerror, e)
            break
        end
        s = read(tmp, String)
        isempty(strip(s)) || push!(pieces, s)
        if st isa Expr && st.head === :(=) && st.args[1] isa Symbol && resultlike(val)
            try
                txt = sprint(show, MIME("text/plain"), val; context = :compact => false)
                if length(txt) > 2500   # very long results are left out of the page (named in the notes)
                    push!(notes, "show of $(st.args[1]) left out: $(length(txt)) characters")
                else
                    push!(pieces, "# $(st.args[1])\n\n" * txt * "\n")
                    naug[] += 1
                end
            catch e
                push!(notes, "show of $(st.args[1]) raised: " * first(replace(sprint(showerror, e), r"\s+" => " "), 200))
            end
        end
    end
end
if failed !== nothing
    open(OUT, "w") do io; print(io, "#FAILED\n", failed, "\n"); end
    exit(2)
end
open(OUT, "w") do io
    print(io, naug[] > 0 ? "#MIXED\n" : "#NATIVE\n", join(pieces, "\n"))
    isempty(notes) || print(io, "\n#NOTES\n", join(notes, "\n"), "\n")
end
