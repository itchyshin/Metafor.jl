# SPDX-License-Identifier: GPL-2.0-only
#
# Wording rules for the learner pages (everything outside r-check/). Included by gen.jl.
# Each lesson is Julia only: sentences that compare with R, tell the reader to use R, or name the R data package are rewritten
# here in Julia-only words or dropped. The R wording is not lost: the evidence twin (r-check/<same path>) is built from the
# unchanged text, and public_words() does not touch r-check pages.
#
# A rule is  plain text => replacement  (both plain text, no HTML). The plain text is matched "loosely": spaces match any run
# of white space, an HTML tag may sit between any two characters (code spans, links), and a character may be written as the
# entity the page builder uses (&#40; for "(", &quot; for a double quote, ...). "…" inside the plain text stands for any
# stretch of text inside the same paragraph or list item. An empty replacement deletes the sentence and the space before it.
# Every rule has to match at least once in the full build (gen.jl warns otherwise), so a rule cannot silently go stale.

const _POLISH_ENT = Dict('"' => "&quot;", '&' => "&amp;", '<' => "&lt;", '>' => "&gt;")
const _POLISH_TAGS = "(?:<[^>]*>)*"
function _loose_piece(plain::AbstractString)
    io = IOBuffer(); first = true
    for c in plain
        if isspace(c)
            write(io, "(?:\\s|<[^>]*>)*"); first = true; continue
        end
        first || write(io, _POLISH_TAGS)
        first = false
        alts = String[replace(string(c), r"([\\.^$|?*+()\[\]{}])" => s"\\\1")]
        isascii(c) && !isletter(c) && !isdigit(c) && push!(alts, "&#$(Int(c));")
        haskey(_POLISH_ENT, c) && push!(alts, _POLISH_ENT[c])
        write(io, "(?:", join(alts, "|"), ")")
    end
    String(take!(io))
end
function polish_regex(plain::AbstractString; delete = false)
    pieces = [_loose_piece(strip(p)) for p in split(plain, "…")]
    body = join(pieces, "(?:(?!</p>|</li>|</h[1-6]>).)*?")
    Regex((delete ? "\\s*" : "") * body, "s")
end

const POLISH_HITS = Dict{String,Int}()
polish_rule(plain, repl) = (plain, polish_regex(plain; delete = isempty(repl)), repl)

# Rules that need a real regular expression (several wordings of the same sentence) are listed with a Regex on the left.
const POLISH_RULES = Any[]
add_polish!(plain::AbstractString, repl::AbstractString) = push!(POLISH_RULES, polish_rule(plain, repl))
add_polish!(re::Regex, repl::AbstractString) = push!(POLISH_RULES, (string(re.pattern), re, repl))
# rules that must not touch the Datasets page, which is about the metadat collection itself
const POLISH_GENERIC = Any[]
add_generic!(re::Regex, repl::AbstractString) = push!(POLISH_GENERIC, (string(re.pattern), re, repl))

function apply_polish(body, path = "")
    for (key, re, repl) in vcat(POLISH_RULES, path in ("datasets.html", "examples/index.html") ? Any[] : POLISH_GENERIC)
        n = 0
        body = replace(body, re => (m -> (n += 1; repl)))
        n > 0 && (POLISH_HITS[key] = get(POLISH_HITS, key, 0) + n)
    end
    body = replace(body, r"<p>\s*</p>\s*" => "")
    body = replace(body, r"<li>\s*</li>\s*" => "")
    body
end

include(joinpath(@__DIR__, "polish_list.jl"))
