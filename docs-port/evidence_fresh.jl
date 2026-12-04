# SPDX-License-Identifier: GPL-2.0-only
# Fresh evidence records (Phase 1 and Phase 2 runs of December 2026) wired into the generator.
#
# The records are the files written by the fresh comparison runs against R 5.3-4, unchanged, in the format of evidence.jl. They are READ FROM
# THEIR OWN FOLDERS under planning/w5 (FRESH_SOURCES below; METAFOR_W5 moves the root), so a record that is rewritten later is picked up by the next
# build. evidence_fresh/ holds copies for a checkout that has no planning folder (used only when the original is missing, and logged). One record
# is not a file but a run log: the clubSandwich comparison (jl-fits-club); club_record() turns its log into a record in the same format.
# The old records stay in evidence.jl (and in EVIDENCE_OLD). Rules applied here, in this order:
#   1. A name that a fresh record covers is taken out of the old record that held it. An old record with no name left is dropped;
#      an old record with names left stays, with a note in its title, and is judged by its own old figures as before.
#   2. A name sits in exactly one displayed group. Where two fresh records cover the same name, FRESH_OWNER says which record keeps it
#      (else the record that comes first in FRESH_SOURCES); the other record's figures are added to the keeper's note, so nothing is lost,
#      and the other record is remembered in SECOND_OF. gen.jl then gives the name the WEAKEST label among all the records that cover it.
#   3. The fresh records are placed where the old record they replace stood.
# Two record files use the same id: FRESH_RENAME gives the later one a new id (the figures are not touched).
# No rule that decides a label is touched here: the fresh records go through group_kind() like every other record.
# Re-run: see docs-port/integrate_fresh.sh (builds to a temporary folder and writes the label counts).

using JSON

const EVIDENCE_OLD = copy(EVIDENCE)
const W5 = get(ENV, "METAFOR_W5", joinpath(PLAN, "w5"))
# (path under W5, lane); the order is the order of the keeper rule above
const FRESH_SOURCES = [("jl-escalc/evidence-jl-escalc-fresh.jl", "jl-escalc"),
                       ("jl-helpers-reshape/evidence-jl-helpers-reshape-fresh.jl", "jl-helpers-reshape"),
                       ("jl-mh-methods/evidence-jl-mh-methods-fresh.jl", "jl-mh-methods"),
                       ("jl-influence-bias/evidence-jl-influence-bias-fresh.jl", "jl-influence-bias"),
                       ("jl-robust-profile/evidence-jl-robust-profile-fresh.jl", "jl-robust-profile"),
                       ("jl-fits/evidence-jl-fits-fresh.jl", "jl-fits"),
                       ("jl-plots/evidence-jl-plots-fresh.jl", "jl-plots")]
# the id of a record that two files both use: (lane, id) => the new id of the later file's record
# lanes left out of this build (METAFOR_FRESH_SKIP="jl-fits,jl-plots,jl-fits-club"): only for the before/after label counts of integrate_fresh.sh
const FRESH_SKIP = Set(String.(split(get(ENV, "METAFOR_FRESH_SKIP", ""), ','; keepempty = false)))
const FRESH_RENAME = Dict(("jl-fits", "robust_fresh") => "robust_fits_fresh", ("jl-fits", "profile_fresh") => "profile_fits_fresh")
# names covered by two fresh records: the record that keeps the name (every other overlap goes to the first record in FRESH_SOURCES)
const FRESH_OWNER = Dict("bldiag" => "reshape_bldiag", "blsplit" => "reshape_blsplit", "weights" => "infl_weights_fresh")
const RESIDUAL_SUFFIX = " (names the fresh run did not cover)"
const FRESH_IDS = Set{String}()
const FRESH_LOG = String[]                       # what changed, for the build summary
const OLD_TITLE_FRESH = Dict{String,Vector{String}}()   # old group title => ids of the fresh records that replaced (part of) it
const FRESH_ALIAS = Dict{String,String}()        # old id => the fresh id that stands for it in sentences that name the old id
const SECOND_OF = Dict{String,Vector{Ev}}()      # name => the fresh records that also cover it but do not display it (weakest label wins)
const FRESH_ALL = Ev[]                           # every fresh record as read (before names are moved), for the audit
const FRESH_LANE = Dict{String,String}()         # fresh id => the folder (lane) it was read from
const FRESH_SOURCE_FILE = Dict{String,String}()  # fresh id => the file or log it was read from

# wording only: where a record names the Julia version as "port" without the words "the port" (which the site's wording filter already turns
# into plain words), say "Julia". No figure is changed.
const _FRESH_WORDS = r"(?<!the )(?<!The )(?<!Julia )\bport\b"
_fw(x::AbstractString) = replace(replace(x, _FRESH_WORDS => "Julia"), r"planning/w5/[A-Za-z0-9_-]+/" => "")   # and no project folder paths on a public page

# The clubSandwich comparison is a run log, not a record file: build the record from the log, the oracle and the harness header.
# Everything below is read from those three files; nothing is typed in except the wording. A tolerance token exists only if the harness
# header states the tolerance; a case counts as matched only if no mismatch line names it.
function club_record()
    dir = joinpath(W5, "jl-fits-club")
    logf, orf, runf = joinpath(dir, "run-club.log"), joinpath(dir, "oracle-club.json"), joinpath(dir, "run-club.jl")
    if !all(isfile, (logf, orf, runf))
        push!(FRESH_LOG, "clubSandwich record skipped: one of run-club.log, oracle-club.json, run-club.jl is missing under $(dir)")
        return nothing
    end
    lines = readlines(logf)
    m = isempty(lines) ? nothing : match(r"club comparison: (\d+) R cases, (\d+) numbers compared, (\d+) mismatches, largest relative gap among matches (\S+)", lines[1])
    if m === nothing
        push!(FRESH_LOG, "clubSandwich record skipped: the first line of run-club.log is not the expected summary line")
        return nothing
    end
    ncase, nnum, nbad = parse(Int, m[1]), parse(Int, m[2]), parse(Int, m[3]); gap = parse(Float64, m[4])
    O = JSON.parsefile(orf)
    ids = [string(c["id"]) for c in O["cases"]]
    ncase == length(ids) || warn!("clubSandwich record: run-club.log says $ncase R cases, oracle-club.json holds $(length(ids))")
    rlines = lines[2:end]
    badids = Set(id for l in rlines for id in ids if startswith(l, id * "/") || startswith(l, id * ":"))
    length(rlines) == nbad || warn!("clubSandwich record: run-club.log says $nbad mismatches but lists $(length(rlines)) mismatch lines")
    matched = length(ids) - length(badids)
    tm = match(r"Tolerance, fixed before the run: relative (\d(?:\.\d+)?e-\d+) \+ absolute (\d(?:\.\d+)?e-\d+)", read(runf, String))
    tol = tm === nothing ? "no tolerance is stated in the harness" : "rtol $(tm[1]) (plus atol $(tm[2])) for every number"
    meta = get(O, "meta", Dict()); rver = string(get(meta, "R", "R version not recorded")); cver = string(get(meta, "clubSandwich", "?")); mver = string(get(meta, "metafor", "?"))
    nuni, nmv = count(startswith("uni/"), ids), count(startswith("mv/"), ids)
    Ev("robust_club_fresh", "robust with clubSandwich = TRUE (CR2, Satterthwaite degrees of freedom)", ["robust"], String[],
       "$(length(ids)) (fresh R calls with clubSandwich = TRUE: $(nuni) REML rma.uni fits on bcg and $(nmv) rma.mv fits on konstantopoulos2011, clustered; $(nnum) numbers compared (beta, se, zval, pval, ci, vb, QM, ddf, dfs, n); made with $(rver), clubSandwich $(cver), metafor $(mver)); $(tol)",
       "$(matched) of $(length(ids)) matched (fresh run, same inputs both sides). $(nnum - nbad) of $(nnum) numbers within the tolerance (largest relative gap among the numbers that matched, where the R value is at least 1e-3: $(round(gap, sigdigits = 2))).",
       isempty(rlines) ? "none" : "$(nbad) mismatch(es): " * join(first(rlines, 5), "; "),
       "fresh run 3 Dec 2026: planning/w5/jl-fits-club/run-club.log",
       note = "A small record (6 cases). It was made with $(rver) because clubSandwich is installed only there; the other fresh records were made with R 4.6.0. Only these six calls are covered.")
end

# the file of a record: its own folder first, the unchanged copy in evidence_fresh/ if that folder is missing (logged)
function _fresh_path(rel)
    p = joinpath(W5, rel)
    isfile(p) && return p
    c = joinpath(ROOT, "evidence_fresh", basename(rel))
    isfile(c) && (push!(FRESH_LOG, "record file $(rel) not found under $(W5); the copy in evidence_fresh/ was used"); return c)
    warn!("fresh record file not found: $(p)")
    nothing
end
function _load_fresh()
    out = Ev[]
    function add!(e::Ev, lane, srcfile)
        id = e.id
        if any(o -> o.id == id, out)
            id = get(FRESH_RENAME, (lane, e.id), "")
            isempty(id) && (warn!("two fresh records use the id '$(e.id)' (second one in lane $(lane)); add it to FRESH_RENAME"); return)
            push!(FRESH_LOG, "record id $(e.id) of lane $(lane) renamed to $(id) (another lane uses the same id)")
        end
        FRESH_LANE[id] = lane; FRESH_SOURCE_FILE[id] = srcfile
        push!(out, Ev(id, _fw(e.title), copy(e.names), copy(e.loose), _fw(e.rcases), _fw(e.julia), _fw(e.gaps), _fw(e.source), _fw(e.note)))
    end
    for (rel, lane) in FRESH_SOURCES
        lane in FRESH_SKIP && (push!(FRESH_LOG, "lane $(lane) left out (METAFOR_FRESH_SKIP)"); continue)
        p = _fresh_path(rel); p === nothing && continue
        m = Module(:FreshRecords)
        Base.include(m, p)
        for e in Base.invokelatest(getproperty, m, :EVIDENCE_FRESH)
            add!(Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, e.note), lane, p)
        end
    end
    c = "jl-fits-club" in FRESH_SKIP ? nothing : club_record()
    c === nothing || add!(c, "jl-fits-club", joinpath(W5, "jl-fits-club", "run-club.log"))
    out
end

function wire_fresh!()
    fresh = _load_fresh()
    append!(FRESH_ALL, fresh)
    # rule 2: a name that two fresh records cover stays in one (the keeper); the others are remembered in SECOND_OF
    firstown = Dict{String,String}()
    for e in fresh, n in vcat(e.names, e.loose); haskey(firstown, n) || (firstown[n] = e.id); end
    owner(n) = get(FRESH_OWNER, n, firstown[n])
    seconds = Dict{String,Vector{Ev}}()
    for (i, e) in enumerate(fresh)
        gone = unique([n for n in vcat(e.names, e.loose) if owner(n) != e.id])
        isempty(gone) && continue
        for n in gone
            push!(get!(seconds, owner(n), Ev[]), e)
            push!(get!(SECOND_OF, n, Ev[]), e)
            push!(FRESH_LOG, "name $n: kept in $(owner(n)); the record $(e.id) no longer lists it")
        end
        fresh[i] = Ev(e.id, e.title, filter(n -> !(n in gone), e.names), filter(n -> !(n in gone), e.loose), e.rcases, e.julia, e.gaps, e.source, e.note)
    end
    for (i, e) in enumerate(fresh)
        for s in unique(get(seconds, e.id, Ev[]))
            extra = " A second fresh record of the same function from another test lane (December 2026), $(s.title): R cases $(s.rcases) Result: $(s.julia)" * (isempty(strip(s.gaps)) || strip(s.gaps) == "none" ? "" : " Unmatched: $(s.gaps)")
            fresh[i] = Ev(e.id, e.title, e.names, e.loose, e.rcases, e.julia, e.gaps, e.source, strip(e.note * extra))
            e = fresh[i]
        end
    end
    dropped = [e for e in fresh if isempty(e.names) && isempty(e.loose)]
    for e in dropped; push!(FRESH_LOG, "fresh record $(e.id) has no name left to show (every name is kept in another record); its figures are in the note of the keeper and in the weakest-label rule"); end
    fresh = [e for e in fresh if !isempty(e.names) || !isempty(e.loose)]
    covered = Dict{String,String}()     # name => fresh id
    for e in fresh, n in vcat(e.names, e.loose); covered[n] = e.id; end
    placed = Set{String}()
    union!(FRESH_IDS, [e.id for e in fresh])
    result = Ev[]
    for old in EVIDENCE_OLD
        hit = unique([covered[n] for n in vcat(old.names, old.loose) if haskey(covered, n)])
        if isempty(hit)
            push!(result, old); continue
        end
        keepn = [n for n in old.names if !haskey(covered, n)]; keepl = [n for n in old.loose if !haskey(covered, n)]
        OLD_TITLE_FRESH[old.title] = hit
        if isempty(keepn) && isempty(keepl)
            FRESH_ALIAS[old.id] = hit[1]
            push!(FRESH_LOG, "old record $(old.id) dropped: every name is covered by $(join(hit, ", "))")
        else
            push!(result, Ev(old.id in FRESH_IDS ? old.id * "_old" : old.id, old.title * RESIDUAL_SUFFIX, keepn, keepl, old.rcases, old.julia, old.gaps, old.source, old.note))
            FRESH_ALIAS[old.id] = hit[1]
            push!(FRESH_LOG, "old record $(old.id) kept for $(length(keepn) + length(keepl)) name(s) no fresh record covers: $(join(vcat(keepn, keepl), ", "))")
        end
        for id in hit
            id in placed && continue
            push!(result, fresh[findfirst(e -> e.id == id, fresh)]); push!(placed, id)
        end
    end
    for e in fresh
        e.id in placed || (push!(result, e); push!(placed, e.id); push!(FRESH_LOG, "fresh record $(e.id) matched no old record; added at the end"))
    end
    empty!(EVIDENCE); append!(EVIDENCE, result)
    nothing
end
wire_fresh!()
is_fresh(ev::Ev) = ev.id in FRESH_IDS
# the record that stands behind an id used in a typed sentence: the current record, else the fresh one that replaced it, else the old one
function evrec(id::AbstractString)
    i = findfirst(e -> e.id == id, EVIDENCE)
    i !== nothing && return EVIDENCE[i]
    haskey(FRESH_ALIAS, id) && (j = findfirst(e -> e.id == FRESH_ALIAS[id], EVIDENCE); j !== nothing && return EVIDENCE[j])
    j = findfirst(e -> e.id == id, FRESH_ALL)      # a fresh record whose names are all kept elsewhere
    j !== nothing && return FRESH_ALL[j]
    EVIDENCE_OLD[findfirst(e -> e.id == id, EVIDENCE_OLD)]
end
