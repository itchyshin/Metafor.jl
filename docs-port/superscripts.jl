# SPDX-License-Identifier: GPL-2.0-only
# Real superscripts in prose: tau^2, sigma^2, rho^2, I^2, H^2, R^2 (and cubes) become tau-squared etc., as on the Python site.
# A post-pass over the finished HTML of a page: only text between tags is changed. Never touched: the text inside
# <pre>, <code>, <kbd>, <samp>, <script>, <style>, <math>, <textarea>, <svg>; tag attributes (href, id, alt, title, data-*);
# URLs; printed output (it sits in <pre>). A bare "<" in prose ("p < .001") is not a tag: a tag starts with "<" and a letter,
# "/" or "!". The <title>, breadcrumb and sidebar are text between tags, so they are converted; the search index is
# converted with sup_text() on each title.

const SUP_RX = r"\b(tau|sigma|rho|I|H|R)\^([23])\b"
const SUP_GREEK = Dict("tau" => "τ", "sigma" => "σ", "rho" => "ρ", "I" => "I", "H" => "H", "R" => "R")
const SUP_POW = Dict("2" => "²", "3" => "³")
sup_plain(s::AbstractString) = replace(s, SUP_RX => m -> (c = match(SUP_RX, m); SUP_GREEK[c.captures[1]] * SUP_POW[c.captures[2]]))
# An equation between dollar signs is set by KaTeX and is left as written: "$\tau^2$" must not become "$\τ²$" (KaTeX shows that as an error).
const SUP_MATH = r"\$\$.*?\$\$|\$[^$]{1,300}\$"s
function sup_text(s::AbstractString)
    occursin('$', s) || return sup_plain(s)
    io = IOBuffer(); pos = 1
    for m in eachmatch(SUP_MATH, s)
        print(io, sup_plain(SubString(s, pos, prevind(s, m.offset))), m.match)
        pos = m.offset + ncodeunits(m.match)
    end
    print(io, sup_plain(SubString(s, pos)))
    String(take!(io))
end
const SUP_SKIP = Set(["pre", "code", "kbd", "samp", "script", "style", "math", "textarea", "svg"])
const SUP_TAG = r"</?[A-Za-z!][^>]*>"
function superscripts_html(h::AbstractString)
    occursin(SUP_RX, h) || return String(h)
    io = IOBuffer(); pos = 1; depth = 0; stack = String[]
    for m in eachmatch(SUP_TAG, h)
        txt = SubString(h, pos, prevind(h, m.offset))
        print(io, depth == 0 ? sup_text(txt) : txt)
        tag = m.match; print(io, tag)
        nm = match(r"^</?([A-Za-z0-9]+)", tag)
        if nm !== nothing
            name = lowercase(nm.captures[1])
            raw = !isempty(stack) && last(stack) in ("script", "style")     # inside a script, only its own end tag counts
            if raw && !(startswith(tag, "</") && name == last(stack))
            elseif name in SUP_SKIP
                if startswith(tag, "</")
                    !isempty(stack) && last(stack) == name && (pop!(stack); depth -= 1)
                elseif !endswith(tag, "/>")
                    push!(stack, name); depth += 1
                end
            end
        end
        pos = m.offset + ncodeunits(tag)
    end
    print(io, depth == 0 ? sup_text(SubString(h, pos)) : SubString(h, pos))
    String(take!(io))
end
