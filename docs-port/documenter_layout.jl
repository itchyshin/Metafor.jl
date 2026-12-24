# documenter_layout.jl : the page wrapper of the Metafor (Julia) site, laid out the way Julia package
# manuals usually are (fixed left sidebar with a page tree, breadcrumb bar, previous/next links).
# The markup, stylesheet (assets/documenter-like.css) and script below are written for this site.
#
# Use from gen.jl:
#     include("documenter_layout.jl"); using .DocumenterLayout
#     html = page_shell(title, body, nav_tree, current; notice = ..., footer = ...)
#
# nav_tree : vector of entries, each (href, title) or (href, title, children), where children is
#            a vector of (href, title). hrefs are relative to the site root (as in gen.jl's NAV);
#            a child href may carry a #fragment (a section of the entry's own page).
# current  : href of the page being written, relative to the site root (e.g. "reference/AIC.html").
#
# Inside <nav class="nav"> only the top-level entries are links whose text sits directly in the <a>;
# every nested label (children, the current page's headings) is wrapped in <span class="docs-label">,
# so check.jl's navbar test, which reads link text placed directly before </a>, sees exactly the
# top-level titles in nav_tree order.

module DocumenterLayout

export page_shell, DEFAULT_NAV

const DEFAULT_NAV = [("getting-started.html", "Getting started"), ("reference/index.html", "Reference"), ("analyses/index.html", "Analysis examples"), ("plots.html", "Plots"),
             ("function-map.html", "Function map"), ("tips.html", "Tips"), ("features.html", "Features"), ("compared-with-r.html", "Compared with R"),
             ("verification.html", "Verification"), ("limitations.html", "Limitations"), ("news.html", "News")]

const REPO_URL = "https://github.com/itchyshin/Metafor.jl"

h(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")

entry_href(e) = e[1]
entry_title(e) = e[2]
entry_children(e) = length(e) >= 3 ? e[3] : Tuple{String,String}[]
nofrag(href) = first(split(href, '#'))

secdir(href) = occursin('/', href) ? first(split(href, '/')) * "/" : ""

# The section a page belongs to: the entry itself, one of its children, or (for unlisted pages)
# the entry whose index page shares the page's folder, e.g. reference/AIC.html -> Reference.
function section_of(nav_tree, current)
    for e in nav_tree
        entry_href(e) == current && return e
        any(c -> c[1] == current, entry_children(e)) && return e
    end
    d = secdir(current)
    isempty(d) && return nothing
    for e in nav_tree
        secdir(entry_href(e)) == d && return e
    end
    nothing
end

# Give every <h2> an id (keeping existing ones) and return the "on this page" list.
function h2_toc(body)
    used = Dict{String,Int}(); toc = Tuple{String,String}[]
    out = replace(body, r"<h2( id=\"[^\"]*\")?>(.*?)</h2>"s => function (m)
        mm = match(r"<h2(?: id=\"([^\"]*)\")?>(.*?)</h2>"s, m)
        txt = replace(mm.captures[2], r"<[^>]+>" => "")
        id = mm.captures[1]
        if id === nothing
            id = strip(replace(lowercase(replace(txt, "&amp;" => "and")), r"[^a-z0-9]+" => "-"), '-')
            isempty(id) && (id = "section")
            n = get(used, id, 0); used[id] = n + 1
            n > 0 && (id = "$(id)-$(n + 1)")
        end
        push!(toc, (String(id), txt))
        "<h2 id=\"$(id)\">$(mm.captures[2])</h2>"
    end)
    out, toc
end

# previous / next run through the pages of the tree (fragments are not pages)
function flat_pages(nav_tree)
    out = Tuple{String,String}[("index.html", "Home")]
    for e in nav_tree
        push!(out, (entry_href(e), entry_title(e)))
        for c in entry_children(e)
            (occursin('#', c[1]) || c[1] == entry_href(e)) && continue
            push!(out, (c[1], c[2]))
        end
    end
    out
end

# Small inline icons (drawn for this site; stroke icons in currentColor).
const ICON_CHEVRON = """<svg viewBox="0 0 16 16" width="12" height="12" aria-hidden="true" focusable="false"><path d="M6 3.5 10.5 8 6 12.5" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"/></svg>"""
const ICON_MENU = """<svg viewBox="0 0 20 20" width="20" height="20" aria-hidden="true" focusable="false"><path d="M3 5h14M3 10h14M3 15h14" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>"""
const ICON_GEAR = """<svg viewBox="0 0 20 20" width="18" height="18" aria-hidden="true" focusable="false"><circle cx="10" cy="10" r="2.6" fill="none" stroke="currentColor" stroke-width="1.6"/><path d="M10 1.8v2.4M10 15.8v2.4M1.8 10h2.4M15.8 10h2.4M4.2 4.2l1.7 1.7M14.1 14.1l1.7 1.7M4.2 15.8l1.7-1.7M14.1 5.9l1.7-1.7" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/><circle cx="10" cy="10" r="5.4" fill="none" stroke="currentColor" stroke-width="1.6"/></svg>"""
const ICON_REPO = """<svg viewBox="0 0 20 20" width="16" height="16" aria-hidden="true" focusable="false"><path d="M7 6 3 10l4 4M13 6l4 4-4 4" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"/></svg>"""
const ICON_SEARCH = """<svg viewBox="0 0 20 20" width="15" height="15" aria-hidden="true" focusable="false"><circle cx="8.5" cy="8.5" r="5.5" fill="none" stroke="currentColor" stroke-width="1.8"/><path d="m13 13 4.5 4.5" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>"""

const THEME_HEAD = """<script>
(function () {
  try { var t = localStorage.getItem("mf-theme"); if (t === "light" || t === "dark") { document.documentElement.setAttribute("data-theme", t); } } catch (e) {}
})();
</script>"""

# Equations written as $...$ or $$...$$ in the R help text are typeset with KaTeX (pinned version, from jsdelivr).
# Text inside <pre> and <code> is left alone (KaTeX auto-render skips those tags).
const MATH_RX = r"\$\$[^$]+\$\$|(?<![\w$])\$[^$\n<>]+\$(?![\w$])"
has_math(body) = occursin(MATH_RX, replace(body, r"<pre\b.*?</pre>"s => "", r"<code>.*?</code>"s => ""))
const MATH_HEAD = """<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js" onload="renderMathInElement(document.body, {delimiters: [{left: '\$\$', right: '\$\$', display: true}, {left: '\$', right: '\$', display: false}], throwOnError: false})"></script>"""

# Page script: sidebar drawer, section toggles, settings menu (theme), search over all page titles and headings, opening a folded part that a link points to,
# and a small syntax colouring of Julia, R and Python code blocks (comments, strings, keywords,
# numbers, Julia symbols and macros, julia> prompts). The HTML on disk is not changed by it.
const PAGE_JS = raw"""<script>
(function () {
  var doc = document, root = doc.documentElement;
  var sb = doc.getElementById("docs-sidebar"), btn = doc.getElementById("docs-sidebar-button");
  function closeSidebar() { sb.classList.remove("is-open"); doc.body.classList.remove("sidebar-open"); btn.setAttribute("aria-expanded", "false"); }
  if (btn && sb) {
    btn.addEventListener("click", function () {
      var open = sb.classList.toggle("is-open"); doc.body.classList.toggle("sidebar-open", open);
      btn.setAttribute("aria-expanded", open ? "true" : "false");
    });
    doc.addEventListener("keydown", function (e) { if (e.key === "Escape" && sb.classList.contains("is-open")) { closeSidebar(); btn.focus(); } });
    doc.addEventListener("click", function (e) { if (sb.classList.contains("is-open") && !sb.contains(e.target) && !btn.contains(e.target)) closeSidebar(); });
  }
  // a link to a folded part (<details id=...>, or something inside one) opens it
  function openTarget() {
    var id = decodeURIComponent((window.location.hash || "").slice(1)), el = id && doc.getElementById(id);
    for (var d = el; d; d = d.parentElement) if (d.tagName === "DETAILS") d.open = true;
    if (el && el.scrollIntoView) el.scrollIntoView();
  }
  window.addEventListener("hashchange", openTarget); openTarget();
  // phones: the search button in the top bar opens the page list and puts the cursor in the search box
  var sbtn = doc.getElementById("docs-search-button"), sq = doc.getElementById("docs-search-query");
  if (sbtn && sb && sq) sbtn.addEventListener("click", function (e) {
    e.stopPropagation(); sb.classList.add("is-open"); doc.body.classList.add("sidebar-open"); if (btn) btn.setAttribute("aria-expanded", "true"); sq.focus();
  });
  // collapsible sections of the page tree
  doc.querySelectorAll(".docs-chevron").forEach(function (b) {
    b.addEventListener("click", function () {
      var li = b.closest("li"), open = li.classList.toggle("is-expanded");
      b.setAttribute("aria-expanded", open ? "true" : "false");
    });
  });
  var act = sb && sb.querySelector("a[aria-current=page]");
  if (act && act.scrollIntoView) { var sc = sb.querySelector(".docs-menu-scroll"); if (sc) sc.scrollTop = Math.max(0, act.offsetTop - sc.clientHeight / 3); }
  // settings menu: theme choice
  var gear = doc.getElementById("docs-settings-button"), panel = doc.getElementById("docs-settings");
  if (gear && panel) {
    gear.addEventListener("click", function (e) { e.stopPropagation(); panel.hidden = !panel.hidden; gear.setAttribute("aria-expanded", panel.hidden ? "false" : "true"); });
    doc.addEventListener("click", function (e) { if (!panel.hidden && !panel.contains(e.target)) { panel.hidden = true; gear.setAttribute("aria-expanded", "false"); } });
    doc.addEventListener("keydown", function (e) { if (e.key === "Escape" && !panel.hidden) { panel.hidden = true; gear.setAttribute("aria-expanded", "false"); gear.focus(); } });
  }
  var sel = doc.getElementById("docs-theme-select");
  if (sel) {
    var cur = root.getAttribute("data-theme"); sel.value = cur === "light" || cur === "dark" ? cur : "auto";
    sel.addEventListener("change", function () {
      var v = sel.value;
      if (v === "auto") { root.removeAttribute("data-theme"); try { localStorage.removeItem("mf-theme"); } catch (e) {} }
      else { root.setAttribute("data-theme", v); try { localStorage.setItem("mf-theme", v); } catch (e) {} }
    });
  }
  // search: page titles, then headings and summary lines, of the whole site (assets/search-index.js); results replace the tree while typing
  var q = doc.getElementById("docs-search-query"), res = doc.getElementById("docs-search-results"), menu = sb && sb.querySelector(".docs-menu-scroll");
  if (q && res && menu) {
    var base = q.getAttribute("data-root") || "";
    function run() {
      var s = q.value.trim().toLowerCase(), pages = window.MF_PAGES || [];
      if (!s) { res.hidden = true; menu.hidden = false; res.innerHTML = ""; return; }
      var words = s.split(/\s+/), hits = [], more = [];
      function all(t) { for (var j = 0; j < words.length; j++) if (t.indexOf(words[j]) === -1) return false; return true; }
      for (var i = 0; i < pages.length; i++) {
        var t = pages[i][1].toLowerCase();
        if (all(t)) hits.push(pages[i]);
        else if (pages[i][3] && all(t + " " + pages[i][3].toLowerCase())) more.push(pages[i]);   // the page's headings and its summary line
      }
      hits.sort(function (a, b) { var x = a[1].toLowerCase().indexOf(words[0]) === 0, y = b[1].toLowerCase().indexOf(words[0]) === 0; return (y ? 1 : 0) - (x ? 1 : 0) || a[1].length - b[1].length; });
      res.textContent = "";
      var cnt = doc.createElement("p"); cnt.className = "docs-search-count";
      cnt.textContent = hits.length + (hits.length === 1 ? " page" : " pages") + ' with "' + q.value.trim() + '" in the title' + (more.length ? ", then " + more.length + " with it in a heading or the summary line" : "");
      var ul = doc.createElement("ul");
      hits.concat(more).slice(0, 60).forEach(function (p) {
        var li = doc.createElement("li"), a = doc.createElement("a"), l = doc.createElement("span"), w = doc.createElement("span");
        a.setAttribute("href", base + p[0]); l.className = "docs-label"; l.textContent = p[1]; w.className = "docs-search-path"; w.textContent = p[2] || "";
        a.appendChild(l); a.appendChild(w); li.appendChild(a); ul.appendChild(li);
      });
      res.appendChild(cnt); res.appendChild(ul); res.hidden = false; menu.hidden = true;
    }
    q.addEventListener("input", run);
    q.addEventListener("keydown", function (e) {
      if (e.key !== "Enter") return; e.preventDefault();
      var first = res.querySelector("a"); if (first) window.location.href = first.getAttribute("href");
    });
  }
  // syntax colouring
  var KW = {
    julia: "function end if elseif else for while in return let do begin true false nothing missing const struct mutable module using import export try catch finally break continue where isa abstract type macro quote local global",
    r: "function if else for while in return TRUE FALSE NULL NA Inf NaN library require repeat break next",
    python: "def return if elif else for while in import from as True False None and or not with try except finally lambda class pass"
  };
  function langOf(pre) {
    var c = pre.querySelector("code"), cls = (c ? c.className : "") + " " + pre.className;
    if (/\bshell\b|language-(sh|bash)/.test(cls)) return null;
    if (/language-julia/.test(cls)) return "julia";
    if (/language-r\b|\br-code\b|\br-example\b/.test(cls)) return "r";
    if (/language-python/.test(cls)) return "python";
    if (pre.closest(".pane-jl")) return "julia";
    if (pre.closest(".pane-r") || pre.closest("details.r-example")) return "r";
    if (pre.closest(".pane-py")) return "python";
    if (/\bsig\b/.test(pre.className) || pre.id === "julia-example" || pre.id === "julia-example-not-run") return "julia";
    if (/\bcode\b/.test(pre.className)) return "julia";
    return null;
  }
  function colour(text, lang) {
    var kw = {}; KW[lang].split(" ").forEach(function (w) { kw[w] = 1; });
    var out = "", i = 0, n = text.length, prev = "";
    function span(c, s) { return '<span class="hl-' + c + '">' + esc2(s) + "</span>"; }
    function esc2(s) { return s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;"); }
    while (i < n) {
      var ch = text[i], rest = text.slice(i), m;
      if ((i === 0 || text[i - 1] === "\n") && (m = /^(julia>|>>>|> )/.exec(rest)) && (lang === "julia" ? m[1] === "julia>" : m[1] !== "julia>")) { out += span("prompt", m[1]); i += m[1].length; prev = " "; continue; }
      if (ch === "#") { var e = text.indexOf("\n", i); if (e === -1) e = n; out += span("comment", text.slice(i, e)); i = e; continue; }
      if (ch === '"' || (ch === "'" && lang !== "julia")) {
        var q3 = rest.slice(0, 3) === '\x22\x22\x22' ? '\x22\x22\x22' : ch, j = i + q3.length;
        while (j < n && text.slice(j, j + q3.length) !== q3) { if (text[j] === "\x5c") j++; j++; }
        j = Math.min(n, j + q3.length); out += span("string", text.slice(i, j)); i = j; prev = '"'; continue;
      }
      if (lang === "julia" && ch === "'" && (m = /^'(\\.|[^'\\\n])'/.exec(rest)) && !/[\w)\]]/.test(prev)) { out += span("string", m[0]); i += m[0].length; prev = "'"; continue; }
      if (lang === "julia" && ch === ":" && /[\s(,=\[{]/.test(prev || " ") && (m = /^:[A-Za-z_][A-Za-z0-9_!]*/.exec(rest))) { out += span("symbol", m[0]); i += m[0].length; prev = "a"; continue; }
      if (lang === "julia" && ch === "@" && (m = /^@[A-Za-z_][A-Za-z0-9_.!]*/.exec(rest))) { out += span("macro", m[0]); i += m[0].length; prev = "a"; continue; }
      if (/[0-9]/.test(ch) && !/[A-Za-z_0-9.]/.test(prev) && (m = /^(0x[0-9a-fA-F]+|[0-9][0-9_]*(\.[0-9]+)?([eE][-+]?[0-9]+)?)/.exec(rest))) { out += span("number", m[0]); i += m[0].length; prev = "0"; continue; }
      if (/[A-Za-z_]/.test(ch) && (m = /^[A-Za-z_][A-Za-z0-9_.!]*/.exec(rest))) {
        if (kw[m[0]]) out += span("keyword", m[0]);
        else if (text[i + m[0].length] === "(") out += span("call", m[0]);
        else out += esc2(m[0]);
        i += m[0].length; prev = "a"; continue;
      }
      out += esc2(ch); if (!/\s/.test(ch)) prev = ch; else prev = " "; i++;
    }
    return out;
  }
  doc.querySelectorAll("main pre").forEach(function (pre) {
    var lang = langOf(pre); if (!lang) return;
    var target = pre.querySelector("code") || pre;
    if (target.children.length) return;
    target.innerHTML = colour(target.textContent, lang);
    pre.classList.add("hl", "hl-" + lang);
  });
})();
</script>"""

# Boxes that open with a run-in bold title ("<p><strong>How to read the table.</strong> ...") are given the
# admonition layout of Julia manuals: the title moves into a coloured header bar above the body.
const RUNIN = r"<div class=\"(notice|status-ok|status-nv|plainbox)\"><p><strong>([^<]{2,90}?)[.:]</strong>\s*(</p>)?"
admonitions(body) = replace(body, RUNIN => function (s)
    m = match(RUNIN, s)
    "<div class=\"$(m.captures[1]) has-title\"><header class=\"admonition-header\">$(m.captures[2])</header>" * (m.captures[3] === nothing ? "<p>" : "")
end)

function li_class(classes...)
    c = join(filter(!isempty, collect(classes)), " ")
    isempty(c) ? "" : " class=\"$c\""
end

pagetoc_ul(heads) = isempty(heads) ? "" :
    "<ul class=\"docs-pagetoc\">" * join(["<li><a href=\"#$(id)\"><span class=\"docs-label\">$(t)</span></a></li>" for (id, t) in heads]) * "</ul>"

"""
    page_shell(title, body, nav_tree, current; site_name, notice, footer, toc, build_note) -> String

Wrap `body` (HTML) in the site's page: fixed left sidebar (package name, search box, collapsible
page tree with the current page and its headings highlighted), a top bar (breadcrumb, repository
link, settings menu with the theme choice), the content, previous/next links and the footer.
`notice` is placed above the body, `footer` (HTML) inside the page footer, `build_note` (HTML) in
the settings menu.
"""
function page_shell(title, body, nav_tree, current::AbstractString;
                    site_name = "Metafor.jl", notice = "", footer = "", toc = true, build_note = "")
    root = "../"^count(==('/'), current)
    body, heads = h2_toc(admonitions(body))
    heads = (toc && length(heads) >= 2) ? heads : Tuple{String,String}[]
    sec = section_of(nav_tree, current)

    # the page tree. Only top-level titles sit directly inside <a> (check.jl reads them).
    items = String[]
    for e in nav_tree
        hr = entry_href(e); kids = entry_children(e)
        here = hr == current; insec = sec !== nothing && entry_href(sec) == hr
        sub = String[]
        listed = false
        for c in kids
            c[1] == hr && continue
            act = c[1] == current; listed |= act
            push!(sub, "<li$(li_class(act ? "is-active" : ""))><a href=\"$(root)$(c[1])\"$(act ? " aria-current=\"page\"" : "")><span class=\"docs-label\">$(h(c[2]))</span></a>$(act ? pagetoc_ul(heads) : "")</li>")
        end
        # a page of this section that is not listed in the tree (e.g. one function page) is shown as the current entry
        if insec && !here && !listed
            push!(sub, "<li class=\"is-active is-extra\"><a href=\"$(basename(current))\" aria-current=\"page\"><span class=\"docs-label\">$(h(title))</span></a>$(pagetoc_ul(heads))</li>")
        end
        hasub = !isempty(sub)
        expanded = here || insec
        cls = li_class(here ? "is-active" : "", insec && !here ? "is-open" : "", hasub ? "has-children" : "", hasub && expanded ? "is-expanded" : "")
        row = "<div class=\"docs-tocrow\"><a class=\"tocitem\" href=\"$(root)$(hr)\"$(here ? " aria-current=\"page\"" : "")>$(h(entry_title(e)))</a>" *
              (hasub ? "<button class=\"docs-chevron\" type=\"button\" aria-expanded=\"$(expanded)\" aria-label=\"Show or hide the pages under $(h(entry_title(e)))\">$(ICON_CHEVRON)</button>" : "") * "</div>"
        inner = (here ? pagetoc_ul(heads) : "") * (hasub ? "<ul class=\"docs-children\">" * join(sub) * "</ul>" : "")
        push!(items, "<li$cls>$row$inner</li>")
    end
    navhtml = """<nav class="nav" aria-label="Main">
      <ul class="docs-menu">
        $(join(items, "\n        "))
      </ul>
    </nav>"""
    home_here = current == "index.html"
    homehtml = """<ul class="docs-menu docs-menu-home"><li$(li_class(home_here ? "is-active" : ""))><div class="docs-tocrow"><a class="tocitem" href="$(root)index.html"$(home_here ? " aria-current=\"page\"" : "")>Home</a></div>$(home_here ? pagetoc_ul(heads) : "")</li></ul>"""

    # breadcrumb
    crumbs = String[]
    if sec !== nothing && nofrag(entry_href(sec)) != current
        push!(crumbs, "<li><a href=\"$(root)$(entry_href(sec))\">$(h(entry_title(sec)))</a></li>")
    end
    push!(crumbs, "<li><a href=\"$(basename(current))\" aria-current=\"page\">$(h(title))</a></li>")

    # previous / next in tree order
    flat = flat_pages(nav_tree)
    i = findfirst(p -> p[1] == current, flat)
    prevnext = ""
    if i !== nothing
        pv = i > 1 ? "<a class=\"docs-prev\" href=\"$(root)$(flat[i-1][1])\" rel=\"prev\"><span class=\"docs-dir\">&laquo; Previous</span><span class=\"docs-pn-title\">$(h(flat[i-1][2]))</span></a>" : ""
        nx = i < length(flat) ? "<a class=\"docs-next\" href=\"$(root)$(flat[i+1][1])\" rel=\"next\"><span class=\"docs-dir\">Next &raquo;</span><span class=\"docs-pn-title\">$(h(flat[i+1][2]))</span></a>" : ""
        prevnext = "<nav class=\"docs-footer\" aria-label=\"Previous and next page\">$pv$nx</nav>"
    end

    powered = """<p class="docs-powered">Powered by a documentation generator written in Julia for this site and the <a href="https://julialang.org/">Julia Programming Language</a>.</p>"""

    """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>$(h(title)) · $(h(site_name))</title>
$(THEME_HEAD)
$(has_math(body) ? MATH_HEAD : "")
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Lato:ital,wght@0,400;0,700;0,900;1,400&amp;display=swap">
<link rel="stylesheet" type="text/css" href="$(root)assets/documenter-like.css" />
<script defer src="$(root)assets/search-index.js"></script>
<script defer src="$(root)assets/copy-code.js"></script>
</head>
<body>
<a class="skip-link" href="#main">Skip to content</a>
<div class="docs-backdrop" aria-hidden="true"></div>
<aside class="docs-sidebar" id="docs-sidebar" aria-label="Site">
  <div class="docs-sidebar-head">
    <p class="docs-package-name"><a href="$(root)index.html">$(h(site_name))</a></p>
    <p class="docs-version">early preview &middot; not registered</p>
    <form class="docs-search" role="search" onsubmit="return false">
      <label class="sr-only" for="docs-search-query">Search page titles and headings</label>
      <span class="docs-search-icon">$(ICON_SEARCH)</span>
      <input type="search" id="docs-search-query" data-root="$(root)" placeholder="Search titles and headings" autocomplete="off">
    </form>
  </div>
  <div class="docs-search-results" id="docs-search-results" hidden></div>
  <div class="docs-menu-scroll">
    $homehtml
    $navhtml
  </div>
</aside>
<div class="docs-main">
  <header class="docs-navbar">
    <button class="docs-sidebar-button" id="docs-sidebar-button" type="button" aria-controls="docs-sidebar" aria-expanded="false" aria-label="Show or hide the page list">$(ICON_MENU)</button>
    <nav class="docs-breadcrumb" aria-label="Breadcrumb"><ol>$(join(crumbs))</ol></nav>
    <div class="docs-right">
      <button class="docs-search-button" id="docs-search-button" type="button" aria-controls="docs-sidebar" aria-label="Search the page titles and headings">$(ICON_SEARCH)</button>
      <a class="docs-navbar-link" href="$(REPO_URL)" title="The package repository on GitHub">$(ICON_REPO)<span class="docs-navbar-label">GitHub</span></a>
      <button class="docs-settings-button" id="docs-settings-button" type="button" aria-controls="docs-settings" aria-expanded="false" aria-label="Settings">$(ICON_GEAR)</button>
      <div class="docs-settings" id="docs-settings" role="dialog" aria-label="Settings" hidden>
        <p class="docs-settings-title">Settings</p>
        <label for="docs-theme-select">Theme</label>
        <select id="docs-theme-select">
          <option value="auto">Automatic (follow the system)</option>
          <option value="light">Light</option>
          <option value="dark">Dark</option>
        </select>
        $(isempty(build_note) ? "" : "<p class=\"docs-settings-note\">$(build_note)</p>")
      </div>
    </div>
  </header>
  <main id="main" class="content">
$(notice)
$(body)
  </main>
  $prevnext
  <footer class="site-footer">$(footer)$(powered)</footer>
</div>
$(PAGE_JS)
</body>
</html>
"""
end

end # module
