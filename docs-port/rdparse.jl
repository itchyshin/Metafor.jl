# SPDX-License-Identifier: GPL-2.0-only
# A small reader for the structure of R's .Rd help files (the pinned R metafor man/*.Rd).
# Used by gen.jl (to lay out each help page in R's own section order) and by check.jl (to compare every built page
# with the Rd file itself, not with the translated rd/*.json). Standard library only.
module RdParse

export rd_read, rd_top, rd_item_groups, rd_sections_expected, rd_subsections, rd_items, rd_text, rd_examples_code, rd_section_title

# R's help-page order of the top-level sections (tools:::sectionOrder in R): \section blocks come after \value,
# in the order they appear in the file, before \note.
const ORDER = Dict("description" => 3, "usage" => 4, "arguments" => 5, "format" => 6, "details" => 7, "value" => 8,
                   "section" => 9, "note" => 10, "author" => 11, "source" => 12, "references" => 13, "seealso" => 14, "examples" => 15)
const HEADING = Dict("description" => "Description", "usage" => "Usage", "arguments" => "Arguments", "format" => "Format",
                     "details" => "Details", "value" => "Value", "note" => "Note", "author" => "Author", "source" => "Source",
                     "references" => "References", "seealso" => "See also", "examples" => "Examples")

# drop Rd comments (an unescaped % to the end of the line)
rd_read(path::AbstractString) = join([replace(l, r"(?<!\\)%.*$" => "") for l in split(read(path, String), '\n')], "\n")

# the brace group that opens at index i (s[i] == '{'): returns (first index inside, index of the closing brace)
function group(s, i)
    j = nextind(s, i); depth = 1; k = j
    while k <= lastindex(s)
        c = s[k]
        if c == '\\' && k < lastindex(s) && s[nextind(s, k)] in ('{', '}', '\\', '%')
            k = nextind(s, nextind(s, k)); continue
        end
        c == '{' && (depth += 1)
        c == '}' && (depth -= 1; depth == 0 && return (j, k))
        k = nextind(s, k)
    end
    error("unbalanced braces in Rd text")
end
inner(s, jk) = jk[2] > jk[1] ? s[jk[1]:prevind(s, jk[2])] : ""

# the top-level blocks of an Rd file, in file order: (tag, title, body); title is set for \section{title}{body} only
function rd_top(s::AbstractString)
    out = Tuple{String,Union{Nothing,String},String}[]
    k = firstindex(s); depth = 0
    while k <= lastindex(s)
        c = s[k]
        if c == '\\' && depth == 0
            m = match(r"^\\([A-Za-z]+)\s*\{", SubString(s, k))
            if m !== nothing
                tag = m.captures[1]; ob = k + ncodeunits(m.match) - 1
                g1 = group(s, ob)
                if tag == "section"
                    m2 = match(r"^\s*\{", SubString(s, nextind(s, g1[2])))
                    g2 = group(s, nextind(s, g1[2]) + ncodeunits(m2.match) - 1)
                    push!(out, (tag, inner(s, g1), inner(s, g2))); k = nextind(s, g2[2])
                else
                    push!(out, (tag, nothing, inner(s, g1))); k = nextind(s, g1[2])
                end
                continue
            end
        end
        k = nextind(s, k)
    end
    out
end

rd_section_title(tag, title) = tag == "section" ? rd_text(title) : get(HEADING, tag, tag)

# the h2 headings an R help page shows for this Rd file, in R's order
function rd_sections_expected(s::AbstractString)
    top = [(t, ti) for (t, ti, _) in rd_top(s) if haskey(ORDER, t)]
    idx = sortperm(collect(1:length(top)); by = i -> (ORDER[top[i][1]], i))
    [rd_section_title(top[i]...) for i in idx]
end

# \subsection{title}{body} inside a block, depth-first in file order: (level, plain title); level 1 = directly in the block
function rd_subsections(body::AbstractString, level = 1)
    out = Tuple{Int,String}[]
    k = firstindex(body)
    while (m = findnext(r"\\subsection\s*\{", body, k)) !== nothing
        g1 = group(body, last(m))
        m2 = match(r"^\s*\{", SubString(body, nextind(body, g1[2])))
        g2 = group(body, nextind(body, g1[2]) + ncodeunits(m2.match) - 1)
        push!(out, (level, rd_text(inner(body, g1))))
        append!(out, rd_subsections(inner(body, g2), level + 1))
        k = nextind(body, g2[2])
    end
    out
end

# argument names of an \arguments block: \item{a, b}{...} gives a and b; \dots gives "..."
rd_items(body::AbstractString) = reduce(vcat, rd_item_groups(body); init = String[])
# the same, one group per \item (R shows \item{a, b}{...} as one row)
function rd_item_groups(body::AbstractString)
    out = Vector{String}[]; k = firstindex(body); depth = 0
    while k <= lastindex(body)
        c = body[k]
        if c == '{'; depth += 1
        elseif c == '}'; depth -= 1
        elseif c == '\\' && depth == 0 && startswith(SubString(body, k), "\\item")
            m = match(r"^\\item\s*\{", SubString(body, k))
            if m !== nothing
                g = group(body, k + ncodeunits(m.match) - 1)
                grp = String[]
                for p in split(inner(body, g), ',')
                    p = strip(replace(p, r"\\dots|\\ldots" => "..."))
                    isempty(p) || push!(grp, String(p))
                end
                isempty(grp) || push!(out, grp)
                m2 = match(r"^\s*\{", SubString(body, nextind(body, g[2])))
                k = m2 === nothing ? nextind(body, g[2]) : group(body, nextind(body, g[2]) + ncodeunits(m2.match) - 1)[2]
                k = nextind(body, k); continue
            end
        end
        k = nextind(body, k)
    end
    out
end
# the description text of each \item of an \arguments block (plain text), keyed by the first name
function rd_item_texts(body::AbstractString)
    out = Dict{String,String}(); k = firstindex(body)
    while (m = findnext(r"\\item\s*\{", body, k)) !== nothing
        g = group(body, last(m))
        m2 = match(r"^\s*\{", SubString(body, nextind(body, g[2])))
        m2 === nothing && (k = nextind(body, g[2]); continue)
        g2 = group(body, nextind(body, g[2]) + ncodeunits(m2.match) - 1)
        for p in split(inner(body, g), ',')
            out[String(strip(replace(p, r"\\dots|\\ldots" => "...")))] = rd_text(inner(body, g2))
        end
        k = nextind(body, g2[2])
    end
    out
end
export rd_item_texts

# Rd markup to plain text (code in backticks, equations in $...$, links by their text)
function rd_text(s::AbstractString)
    t = String(s)
    for _ in 1:6
        t0 = t
        t = replace(t, r"\\link\[[^\]]*\]\{([^{}]*)\}" => s"\1", r"\\link\{([^{}]*)\}" => s"\1")
        t = replace(t, r"\\code\{((?:[^{}]|\{[^{}]*\})*)\}" => s"`\1`", r"\\samp\{([^{}]*)\}" => s"`\1`", r"\\verb\{([^{}]*)\}" => s"`\1`")
        t = replace(t, r"\\mjeqn\{((?:[^{}]|\{[^{}]*\})*)\}\{((?:[^{}]|\{[^{}]*\})*)\}" => s"$\1$", r"\\mjteqn\{((?:[^{}]|\{[^{}]*\})*)\}\{((?:[^{}]|\{[^{}]*\})*)\}\{((?:[^{}]|\{[^{}]*\})*)\}" => s"$\1$",
                    r"\\mjseqn\{((?:[^{}]|\{[^{}]*\})*)\}" => s"$\1$", r"\\mjsdeqn\{((?:[^{}]|\{[^{}]*\})*)\}" => s"$$\1$$", r"\\mjdeqn\{((?:[^{}]|\{[^{}]*\})*)\}\{((?:[^{}]|\{[^{}]*\})*)\}" => s"$$\1$$",
                    r"\\eqn\{((?:[^{}]|\{[^{}]*\})*)\}(?:\{((?:[^{}]|\{[^{}]*\})*)\})?" => s"$\1$")
        t = replace(t, r"\\(?:emph|bold|strong|pkg|var|file|env|option|command|acronym|dfn|cite|kbd)\{([^{}]*)\}" => s"\1",
                    r"\\sQuote\{([^{}]*)\}" => s"'\1'", r"\\dQuote\{([^{}]*)\}" => s"\"\1\"", r"\\enc\{([^{}]*)\}\{([^{}]*)\}" => s"\1",
                    r"\\href\{([^{}]*)\}\{([^{}]*)\}" => s"\2 (\1)", r"\\url\{([^{}]*)\}" => s"\1", r"\\doi\{([^{}]*)\}" => s"https://doi.org/\1",
                    r"\\email\{([^{}]*)\}" => s"\1", r"\\method\{([^{}]*)\}\{([^{}]*)\}" => s"\1", r"\\S3method\{([^{}]*)\}\{([^{}]*)\}" => s"\1")
        t == t0 && break
    end
    t = replace(t, r"\\item\s*" => "- ", r"\\(?:itemize|enumerate|describe)\s*\{" => "", "\\cr" => "\n", "\\dots" => "...", "\\ldots" => "...",
                "\\R" => "R", "\\tab" => " ", "\\%" => "%", "\\{" => "{", "\\}" => "}", "\\\\" => "\\")
    t = replace(t, r"[{}]" => "")
    t = replace(t, r"[ \t]+" => " ")
    strip(t)
end

# the code of the \examples block as R prints it (\dontrun shown with ## Not run: ... ## End(Not run));
# also the code of each \dontrun block on its own
function rd_examples_code(s::AbstractString)
    ex = [b for (t, _, b) in rd_top(s) if t == "examples"]
    isempty(ex) && return ("", String[])
    body = ex[1]; blocks = String[]
    while (d = findfirst(r"\\dontrun\s*\{", body)) !== nothing
        g = group(body, last(d)); b = inner(body, g)
        push!(blocks, unesc(strip(b, ['\n', ' '])))
        body = body[1:prevind(body, first(d))] * "## Not run:" * b * "## End(Not run)" * body[nextind(body, g[2]):end]
    end
    (strip(unesc(body), ['\n', ' ']), blocks)
end
# the text of each \preformatted{...} block of a block of Rd text (escapes removed; line breaks kept)
function rd_preformatted(body::AbstractString)
    out = String[]; k = firstindex(body)
    while (m = findnext(r"\\preformatted\s*\{", body, k)) !== nothing
        g = group(body, last(m)); push!(out, strip(unesc(inner(body, g)), '\n')); k = nextind(body, g[2])
    end
    out
end
# the plain text that comes just before each \preformatted block (to place it in a translated text)
function rd_preformatted_anchor(body::AbstractString)
    out = String[]; k = firstindex(body)
    while (m = findnext(r"\\preformatted\s*\{", body, k)) !== nothing
        st = max(firstindex(body), prevind(body, first(m), 400))
        push!(out, rd_text(replace(body[st:prevind(body, first(m))], r"^[^\\{}]*\}" => "")))
        g = group(body, last(m)); k = nextind(body, g[2])
    end
    out
end
export rd_preformatted, rd_preformatted_anchor
unesc(b) = replace(b, "\\%" => "%", "\\{" => "{", "\\}" => "}", "\\\\" => "\\")

end # module
