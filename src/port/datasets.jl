# SPDX-License-Identifier: GPL-2.0-only
#
# Datasets of R's metadat package. The package-root folder `data/` bundles 110 metadat 1.6-0 datasets
# (licence GPL (>= 2)) as CSV (UTF-8; strings quoted; NA = unquoted empty field) with one JSON codebook per dataset
# (title, description, columns with types and factor levels, source citation) and `data/index.json`. Four datasets with
# doubtful source rights are not bundled; index.json lists them with the reason. R list datasets (dat.lim2014,
# dat.maire2019, dat.metap, dat.moura2021) are stored one file per element: `dat.<name>.<element>.csv` (data frames,
# numeric vectors, matrices with row names in the first column) or `.nwk` (phylogenetic trees, Newick).
#
# A user export also works: write.csv(metadat::dat.bcg, "dat.bcg.csv", row.names = FALSE, na = "NA"), then
# `read_metadat("dat.bcg"; dir = "/path/to/export")` (or set the environment variable METADAT_CSV_DIR).

"""
    METADAT_DATA_DIR

Folder of the bundled metadat CSV / Newick / JSON codebook files (`<package root>/data`).
"""
const METADAT_DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data"))

const _DATA_EXCLUDED = Dict(
    "dat.crede2010" => "Rd gives the source as 'personal communication' (data obtained via personal communication), not a published table",
    "dat.landenberger2005" => "source is 'personal communication'",
    "dat.lopez2019" => "source is 'personal communication'",
    "dat.hannum2020" => "source is a web dashboard plus GitHub tracker (COVID-19 Smell Loss Prevalence Tracker); the Rd does not state the upstream repo's licence")

_data_name(name) = startswith(name, "dat.") ? String(name) : "dat." * name

"""
    read_metadat(name; dir = get(ENV, "METADAT_CSV_DIR", METADAT_DATA_DIR), file = nothing) -> NamedTuple

Reads the metadat dataset `name` (`"dat.bcg"` or `"bcg"`; for an element of a list dataset `"dat.maire2019.dat"`) from
the CSV file `<dir>/<name>.csv` (`file` names the file directly). By default `dir` is the bundled data folder
`METADAT_DATA_DIR`. Columns become `Vector{Union{Missing,Float64}}` when every non-missing entry is an unquoted number,
else `Vector{Union{Missing,String}}` (factors come as their level labels; levels are in the codebook,
`metadat_codebook_path(name)`); unquoted `NA` and empty fields are `missing`. The result is a `NamedTuple` of columns,
usable as `data` in `rma_glmm` / `rma_uni` / `escalc`. Raises a clear error when `dir` is empty or the file does not exist.
"""
function read_metadat(name::AbstractString; dir::AbstractString=get(ENV, "METADAT_CSV_DIR", METADAT_DATA_DIR), file=nothing)
    nm = _data_name(name)
    path = if file !== nothing
        String(file)
    else
        isempty(dir) && throw(ArgumentError("No directory given: pass `dir` (a folder with CSV exports of metadat datasets), set METADAT_CSV_DIR, or leave `dir` at its default (the bundled data folder)."))
        joinpath(dir, nm * ".csv")
    end
    if !isfile(path)
        haskey(_DATA_EXCLUDED, nm) && throw(ArgumentError("Dataset '$nm' is not bundled ($(_DATA_EXCLUDED[nm])). Export it from R with write.csv(metadat::$nm, \"$nm.csv\", row.names = FALSE, na = \"NA\") and pass `dir`."))
        if file === nothing && isdir(dir)
            els = sort([f for f in readdir(dir) if startswith(f, nm * ".") && f != nm * ".json"])
            isempty(els) || throw(ArgumentError("'$nm' is a list dataset stored one file per element: $(join(els, ", ")). Read a data frame element with read_metadat(\"$nm.<element>\"), a matrix with read_metadat_matrix, a tree with read_metadat_tree."))
        end
        throw(ArgumentError("Dataset file '$path' not found. Export it from R with write.csv(metadat::$nm, \"$nm.csv\", row.names = FALSE, na = \"NA\")."))
    end
    return _data_read_csv(path)
end

"""
    metadat_datasets() -> Vector{String}

Names of the bundled metadat datasets (one per JSON codebook in `METADAT_DATA_DIR`).
"""
metadat_datasets() = sort([f[1:end-5] for f in readdir(METADAT_DATA_DIR) if startswith(f, "dat.") && endswith(f, ".json")])

"""
    metadat_codebook_path(name) -> String

Path of the JSON codebook of a bundled dataset (title, description, column descriptions, types, factor levels, source).
"""
function metadat_codebook_path(name::AbstractString)
    nm = _data_name(name); p = joinpath(METADAT_DATA_DIR, nm * ".json")
    isfile(p) || throw(ArgumentError(haskey(_DATA_EXCLUDED, nm) ? "Dataset '$nm' is not bundled ($(_DATA_EXCLUDED[nm]))." : "No bundled dataset '$nm'."))
    return p
end

"""
    read_metadat_tree(name, element) -> String

Newick string of the phylogenetic tree `element` of a bundled list dataset (e.g. `read_metadat_tree("dat.moura2021", "tree")`).
"""
function read_metadat_tree(name::AbstractString, element::AbstractString)
    p = joinpath(METADAT_DATA_DIR, _data_name(name) * "." * element * ".nwk")
    isfile(p) || throw(ArgumentError("No bundled tree '$element' in '$(_data_name(name))'."))
    return strip(read(p, String))
end

"""
    read_metadat_matrix(name, element) -> (matrix, rownames, colnames)

The numeric matrix `element` of a bundled list dataset (e.g. `read_metadat_matrix("dat.maire2019", "dmat")`).
"""
function read_metadat_matrix(name::AbstractString, element::AbstractString)
    p = joinpath(METADAT_DATA_DIR, _data_name(name) * "." * element * ".csv")
    isfile(p) || throw(ArgumentError("No bundled matrix '$element' in '$(_data_name(name))'."))
    rows = _data_csv_rows(read(p, String))
    cn = String[first(c) for c in rows[1][2:end]]
    rn = String[first(r[1]) for r in rows[2:end]]
    m = Float64[parse(Float64, first(rows[i + 1][j + 1])) for i in 1:length(rn), j in 1:length(cn)]
    return (m, rn, cn)
end

# minimal RFC 4180 reader (quoted fields, doubled quotes, embedded commas and newlines)
function _data_csv_rows(txt::AbstractString)
    rows = Vector{Vector{Tuple{String,Bool}}}()      # (text, was quoted)
    row = Tuple{String,Bool}[]; buf = IOBuffer(); inq = false; quoted = false; started = false
    i = firstindex(txt); n = lastindex(txt)
    while i <= n
        c = txt[i]
        if inq
            if c == '"'
                j = nextind(txt, i)
                if j <= n && txt[j] == '"'
                    write(buf, '"'); i = j
                else
                    inq = false
                end
            else
                write(buf, c)
            end
        elseif c == '"'
            inq = true; quoted = true; started = true
        elseif c == ','
            push!(row, (String(take!(buf)), quoted)); quoted = false; started = true
        elseif c == '\n' || c == '\r'
            if c == '\r'
                j = nextind(txt, i)
                j <= n && txt[j] == '\n' && (i = j)
            end
            if started || buf.size > 0
                push!(row, (String(take!(buf)), quoted)); push!(rows, row)
            end
            row = Tuple{String,Bool}[]; quoted = false; started = false
        else
            write(buf, c); started = true
        end
        i = nextind(txt, i)
    end
    if started || buf.size > 0
        push!(row, (String(take!(buf)), quoted)); push!(rows, row)
    end
    return rows
end

function _data_read_csv(path::AbstractString)
    rows = _data_csv_rows(read(path, String))
    isempty(rows) && throw(ArgumentError("Empty CSV file '$path'."))
    names = Symbol[Symbol(first(c)) for c in rows[1]]
    nr = length(rows) - 1
    cols = Any[]
    for (j, nmj) in enumerate(names)
        raw = [j <= length(rows[i + 1]) ? rows[i + 1][j] : ("NA", false) for i in 1:nr]
        isna(t) = !t[2] && (t[1] == "NA" || isempty(t[1]))
        nums = [isna(t) ? missing : tryparse(Float64, t[1]) for t in raw]
        if all(i -> isna(raw[i]) || (!raw[i][2] && nums[i] !== nothing), 1:nr) && any(!isna, raw)
            push!(cols, Union{Missing,Float64}[ismissing(v) ? missing : v for v in nums])
        elseif all(t -> !t[2] && (t[1] in ("TRUE", "FALSE", "NA") || isempty(t[1])), raw) && any(!isna, raw)
            push!(cols, Union{Missing,Float64}[isna(t) ? missing : (t[1] == "TRUE" ? 1.0 : 0.0) for t in raw])
        else
            push!(cols, Union{Missing,String}[isna(t) ? missing : t[1] for t in raw])
        end
    end
    return NamedTuple{Tuple(names)}(Tuple(cols))
end

# ---------------------------------------------------------------------------------------------------------------------
# Codebook-driven loader: load_dataset / dataset_info / list_datasets (same API as the Python package's load_dataset),
# plus a Newick reader and vcv_phylo (ape::vcv.phylo) for the bundled trees. A data frame comes back as a
# DataFrames.DataFrame; factor columns hold their labels as strings, with R's level order in the column metadata
# "levels" (CategoricalArrays is not a dependency).

# data folder found through the installed package (pkgdir); falls back to the path relative to this file
function _data_data_dir()
    p = pkgdir(@__MODULE__)
    d = p === nothing ? METADAT_DATA_DIR : joinpath(p, "data")
    return isdir(d) ? d : METADAT_DATA_DIR
end

# minimal JSON reader for the codebooks (Metafor.jl has no JSON dependency): objects -> Dict{String,Any},
# arrays -> Vector{Any}, numbers -> Int or Float64, true/false -> Bool, null -> nothing
function _data_json(s::AbstractString)
    s = String(s); i = Ref(1); n = ncodeunits(s)
    ws() = (while i[] <= n && s[i[]] in (' ', '\t', '\n', '\r'); i[] += 1; end)
    function str()
        i[] += 1; io = IOBuffer()
        while true
            c = s[i[]]
            if c == '"'
                i[] += 1; return String(take!(io))
            elseif c == '\\'
                e = s[i[] + 1]; i[] += 2
                if e == 'u'
                    u = parse(UInt32, s[i[]:i[]+3]; base=16); i[] += 4
                    if 0xd800 <= u <= 0xdbff && i[] + 5 <= n && s[i[]] == '\\' && s[i[]+1] == 'u'
                        l = parse(UInt32, s[i[]+2:i[]+5]; base=16); i[] += 6
                        u = 0x10000 + ((u - 0xd800) << 10) + (l - 0xdc00)
                    end
                    write(io, Char(u))
                else
                    write(io, get(Dict('n' => '\n', 't' => '\t', 'r' => '\r', 'b' => '\b', 'f' => '\f'), e, e))   # \" \\ \/ map to themselves
                end
            else
                write(io, c); i[] = nextind(s, i[])
            end
        end
    end
    function val()
        ws(); c = s[i[]]
        if c == '{'
            d = Dict{String,Any}(); i[] += 1; ws()
            s[i[]] == '}' && (i[] += 1; return d)
            while true
                ws(); k = str(); ws(); i[] += 1           # ':'
                d[k] = val(); ws()
                s[i[]] == ',' ? (i[] += 1) : (i[] += 1; return d)
            end
        elseif c == '['
            a = Any[]; i[] += 1; ws()
            s[i[]] == ']' && (i[] += 1; return a)
            while true
                push!(a, val()); ws()
                s[i[]] == ',' ? (i[] += 1) : (i[] += 1; return a)
            end
        elseif c == '"'
            return str()
        elseif startswith(SubString(s, i[]), "true")
            i[] += 4; return true
        elseif startswith(SubString(s, i[]), "false")
            i[] += 5; return false
        elseif startswith(SubString(s, i[]), "null")
            i[] += 4; return nothing
        else
            j = i[]
            while i[] <= n && s[i[]] in "+-0123456789.eE"; i[] += 1; end
            t = s[j:i[]-1]
            return something(tryparse(Int, t), parse(Float64, t))
        end
    end
    v = val(); ws()
    i[] > n || throw(ArgumentError("trailing characters in JSON"))
    return v
end

"""
    list_datasets() -> Vector{String}

Names of the bundled metadat 1.6-0 datasets (from `data/index.json`), sorted.
"""
list_datasets() = sort(String[d["name"] for d in _data_json(read(joinpath(_data_data_dir(), "index.json"), String))["datasets"]])

"""
    dataset_info(name) -> Dict{String,Any}

The codebook of a bundled dataset (`"dat.bcg"` or `"bcg"`): title, description, details, concepts, `columns` (name,
R class, CSV type, description, missing count, factor `levels` and `ordered`), source citation (`source`, `source_rd`),
`metadat_version` and `licence`. A list dataset has `elements` instead of `columns`.
"""
function dataset_info(name::AbstractString)
    nm = _data_name(name); p = joinpath(_data_data_dir(), nm * ".json")
    isfile(p) || throw(ArgumentError(haskey(_DATA_EXCLUDED, nm) ? "Dataset '$nm' is not bundled ($(_DATA_EXCLUDED[nm]))." :
                                     "No bundled dataset '$nm'; see list_datasets()."))
    return _data_json(read(p, String))
end

function _data_table(file::AbstractString, columns)
    rows = _data_csv_rows(read(joinpath(_data_data_dir(), file), String))
    head = rows[1]; body = rows[2:end]
    length(head) == length(columns) || throw(ArgumentError("'$file' has $(length(head)) columns, the codebook $(length(columns))."))
    names = Symbol[]; cols = Any[]
    for (j, cb) in enumerate(columns)
        first(head[j]) == cb["name"] || throw(ArgumentError("Column $j of '$file' is '$(first(head[j]))', the codebook says '$(cb["name"])'."))
        raw = [r[j] for r in body]
        isna(t) = !t[2] && isempty(t[1])          # NA is an unquoted empty field; quoted "" is an empty string
        t = cb["csv_type"]
        col = if t in ("integer", "double")
            Union{Missing,Float64}[isna(x) ? missing : parse(Float64, x[1]) for x in raw]
        elseif t == "logical"
            Union{Missing,Bool}[isna(x) ? missing : x[1] == "TRUE" for x in raw]
        else
            Union{Missing,String}[isna(x) ? missing : x[1] for x in raw]
        end
        push!(names, Symbol(cb["name"])); push!(cols, col)
    end
    return NamedTuple{Tuple(names)}(Tuple(cols))
end

# a column table and its codebook -> DataFrame, with the codebook kept as metadata: per column "description", and for
# factors "levels" (R's level order) and "ordered"; for the table "name" and "title"
function _data_dataframe(nt::NamedTuple, columns; name=nothing, title=nothing)
    df = DataFrames.DataFrame(nt; copycols=false)
    for cb in columns
        nm = cb["name"]
        d = get(cb, "description", nothing)
        d isa AbstractString && DataFrames.colmetadata!(df, nm, "description", d; style=:note)
        lv = get(cb, "levels", nothing)
        if lv isa AbstractVector && !isempty(lv)
            DataFrames.colmetadata!(df, nm, "levels", String[string(l) for l in lv]; style=:note)
            DataFrames.colmetadata!(df, nm, "ordered", get(cb, "ordered", false) === true; style=:note)
        end
    end
    name === nothing || DataFrames.metadata!(df, "name", String(name); style=:note)
    title isa AbstractString && DataFrames.metadata!(df, "title", String(title); style=:note)
    return df
end

function _data_element(el)
    k = el["kind"]
    k == "data.frame" && return _data_dataframe(_data_table(el["file"], el["columns"]), el["columns"]; name=get(el, "name", nothing))
    if k == "vector"
        rows = _data_csv_rows(read(joinpath(_data_data_dir(), el["file"]), String))
        cols = Any[Dict("name" => first(c), "csv_type" => "string") for c in rows[1]]
        cols[end] = Dict("name" => el["name"], "csv_type" => el["csv_type"])
        return _data_table(el["file"], cols)[Symbol(el["name"])]
    end
    if k == "matrix"
        rows = _data_csv_rows(read(joinpath(_data_data_dir(), el["file"]), String))
        cn = String[first(c) for c in rows[1][2:end]]; rn = String[first(r[1]) for r in rows[2:end]]
        m = Float64[parse(Float64, first(rows[i + 1][j + 1])) for i in 1:length(rn), j in 1:length(cn)]
        return (matrix = m, rownames = rn, colnames = cn)
    end
    k == "phylo" && return String(strip(read(joinpath(_data_data_dir(), el["file"]), String)))
    throw(ArgumentError("Unknown element kind '$k'."))
end

"""
    load_dataset(name; element = nothing)

Loads a bundled metadat dataset (`"dat.bcg"` or `"bcg"`), typed by its codebook. A data frame comes back as a
`DataFrame`: integer and double columns as `Vector{Union{Missing,Float64}}`, character columns and factor labels as
`Vector{Union{Missing,String}}`, logical columns as `Vector{Union{Missing,Bool}}`; R's `NA` is `missing`. For a factor,
R's level order is the column metadata `"levels"` (`colmetadata(df, :col, "levels")`, also `"ordered"`), and every
column carries its codebook `"description"`; the full codebook is `dataset_info(name)`. A dataset that is a list in R (dat.lim2014, dat.maire2019, dat.metap, dat.moura2021) comes back as a
`NamedTuple` of its elements, or only the element `element`: data frames as above, numeric vectors as
`Vector{Union{Missing,Float64}}`, matrices as `(matrix, rownames, colnames)`, phylogenetic trees as Newick strings
(see `vcv_phylo`).
"""
function load_dataset(name::AbstractString; element=nothing)
    cb = dataset_info(name)
    if cb["kind"] == "data.frame"
        element === nothing || throw(ArgumentError("Dataset '$(cb["name"])' is a data frame; `element` applies only to list datasets."))
        return _data_dataframe(_data_table(cb["file"], cb["columns"]), cb["columns"]; name=cb["name"], title=get(cb, "title", nothing))
    end
    els = cb["elements"]; nms = String[e["name"] for e in els]
    if element !== nothing
        k = findfirst(==(String(element)), nms)
        k === nothing && throw(ArgumentError("Dataset '$(cb["name"])' has no element '$element' (elements: $(join(nms, ", ")))."))
        return _data_element(els[k])
    end
    return NamedTuple{Tuple(Symbol.(nms))}(Tuple(_data_element(e) for e in els))
end

# Newick parser: returns (parent, edge length, label) per node; node 1 is the root
# As ape::read.tree(): spaces and tabs outside quoted labels are dropped (a new line is not, so it stays in a label), a
# quoted label keeps its quotes, and text right before an opening parenthesis is ignored.
function _data_newick(nwk::AbstractString)
    iseven(count(==('\''), nwk)) || throw(ArgumentError("wrong number of single quotes around labels"))
    inq = false
    s = strip(String([c for c in nwk if (c == '\'' && (inq = !inq); inq || !(c == ' ' || c == '\t'))]))
    endswith(s, ";") && (s = s[1:end-1])
    parent = Int[0]; len = Float64[0.0]; lab = String[""]; stack = Int[1]; cur = 1; i = firstindex(s); n = lastindex(s)
    function readtok(stop)                             # up to the next structural character outside quotes
        j = i; q = false
        while i <= n && (q || !(s[i] in stop)); s[i] == '\'' && (q = !q); i = nextind(s, i); end
        s[j:prevind(s, i)]
    end
    newnode(p) = (push!(parent, p); push!(len, 0.0); push!(lab, ""); length(parent))
    expect_new = true                                # after '(' or ',' a new child of the top of the stack starts
    while i <= n
        c = s[i]
        if c == '('
            cur = newnode(stack[end]); push!(stack, cur); expect_new = true; i = nextind(s, i)
        elseif c == ','
            expect_new = true; i = nextind(s, i)
        elseif c == ')'
            cur = pop!(stack); expect_new = false; i = nextind(s, i)
        elseif c == ':'
            i = nextind(s, i); len[cur] = parse(Float64, readtok(",():;"))
        else
            t = readtok(",():;")
            (i <= n && s[i] == '(') && continue
            if expect_new
                cur = newnode(stack[end]); expect_new = false
            end
            lab[cur] = t
        end
    end
    # the outer '(' created node 2 (the tree's root) as a child of a placeholder node 1; like ape::vcv, ignore a root edge
    length(len) >= 2 && (len[2] = 0.0)
    return parent, len, lab
end

"""
    vcv_phylo(newick; corr = false) -> (V, tiplabels)

Phylogenetic variance-covariance matrix of the tips under Brownian motion (as `ape::vcv(tree, corr = corr)`):
`V[i, j]` is the summed branch length from the root to the most recent common ancestor of tips `i` and `j` (the
diagonal is the root-to-tip length). With `corr = true` the matrix is scaled to a correlation matrix. Tips are in the
order they appear in the Newick string (ape's order). Requires branch lengths. Use with a tree from
`load_dataset("dat.moura2021"; element = "tree")`, then reorder rows to match the data (e.g. by species).
"""
function vcv_phylo(newick::AbstractString; corr::Bool=false)
    occursin(':', newick) || throw(ArgumentError("the tree has no branch lengths"))   # ape's text
    parent, len, lab = _data_newick(newick)
    nn = length(parent)
    haschild = falses(nn); for k in 2:nn; haschild[parent[k]] = true; end
    tips = [k for k in 2:nn if !haschild[k]]
    depth = zeros(nn); for k in 2:nn; depth[k] = depth[parent[k]] + len[k]; end     # parents precede children
    anc(k) = (a = Int[]; while k != 0; push!(a, k); k = parent[k]; end; a)
    paths = [Set(anc(t)) for t in tips]
    nt = length(tips); V = zeros(nt, nt)
    for a in 1:nt, b in a:nt
        if a == b
            V[a, a] = depth[tips[a]]
        else
            k = tips[a]; while !(k in paths[b]); k = parent[k]; end
            V[a, b] = V[b, a] = depth[k]
        end
    end
    if corr
        d = sqrt.([V[k, k] for k in 1:nt]); V = V ./ (d * d')
    end
    return V, lab[tips]
end
