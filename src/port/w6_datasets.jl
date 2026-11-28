# SPDX-License-Identifier: GPL-2.0-or-later
#
# Wave W6: reading a dataset of R's metadat package from a CSV export that the USER provides. No dataset is bundled with
# the port: planning/w6/dataset-rights.csv records that the redistribution rights of the data of every dat.* object are
# unresolved (only the package-level licence GPL (>= 2) is declared). Export a dataset in R with
#     write.csv(metadat::dat.bcg, "dat.bcg.csv", row.names = FALSE, na = "NA")
# and read it with `read_metadat("dat.bcg"; dir = "/path/to/export")` (or set the environment variable METADAT_CSV_DIR).

"""
    read_metadat(name; dir = get(ENV, "METADAT_CSV_DIR", ""), file = nothing) -> NamedTuple

Reads the CSV export of the metadat dataset `name` (`"dat.bcg"` or `"bcg"`) from the directory `dir` (the file is
`<dir>/dat.<name>.csv`; `file` names the file directly). Columns become `Vector{Union{Missing,Float64}}` when every
non-missing entry is a number, else `Vector{Union{Missing,String}}`; `NA` and empty fields are `missing`. The result is a
`NamedTuple` of columns, usable as `data` in `rma_glmm` / `rma_uni` / `escalc`. Raises a clear error when `dir` is not set
or the file does not exist; nothing is downloaded and nothing is bundled.
"""
function read_metadat(name::AbstractString; dir::AbstractString=get(ENV, "METADAT_CSV_DIR", ""), file=nothing)
    nm = startswith(name, "dat.") ? String(name) : "dat." * name
    path = if file !== nothing
        String(file)
    else
        isempty(dir) && throw(ArgumentError("No directory given: pass `dir` (a folder with CSV exports of metadat datasets) or set METADAT_CSV_DIR. The port does not bundle any dataset."))
        joinpath(dir, nm * ".csv")
    end
    isfile(path) || throw(ArgumentError("Dataset file '$path' not found. Export it from R with write.csv(metadat::$nm, \"$nm.csv\", row.names = FALSE, na = \"NA\")."))
    return _w6_read_csv(path)
end

# minimal RFC 4180 reader (quoted fields, doubled quotes, embedded commas and newlines)
function _w6_csv_rows(txt::AbstractString)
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

function _w6_read_csv(path::AbstractString)
    rows = _w6_csv_rows(read(path, String))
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
