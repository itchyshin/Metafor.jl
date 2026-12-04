/* copy-code.js : a "Copy" button on every code block of the site (written for this site; no external code).
   Code blocks: every <pre> in the page content except output blocks (pre.out, pre.output) and plain-text
   layouts (pre.preformatted that is not R code). The button copies the text of the block only: the "$ " shown
   in front of a terminal command is drawn by the stylesheet and is not part of the text, and in a block written
   as a julia> session only the typed lines are copied (prompt removed, printed results left out).
   The button is placed in a zero-height holder in front of the <pre>, so the <pre> itself is not moved or wrapped. */
(function () {
  var ICON = '<svg aria-hidden="true" focusable="false" viewBox="0 0 16 16" width="14" height="14"><rect x="5.5" y="5.5" width="8" height="9" rx="1.5" fill="none" stroke="currentColor" stroke-width="1.4"/><path d="M10.5 3.5V3a1.5 1.5 0 0 0-1.5-1.5H4A1.5 1.5 0 0 0 2.5 3v6.5A1.5 1.5 0 0 0 4 11h1.5" fill="none" stroke="currentColor" stroke-width="1.4"/></svg>';

  function codeText(pre) {
    var txt = pre.textContent.replace(/\n+$/, "");
    if (/^julia> /m.test(txt)) {          // a REPL session: keep what was typed, drop the prompt and the printed results
      var keep = [], typing = false;
      txt.split("\n").forEach(function (line) {
        if (line.indexOf("julia> ") === 0) { keep.push(line.slice(7)); typing = true; }
        else if (typing && line.indexOf("       ") === 0) { keep.push(line.slice(7)); }
        else { typing = false; }
      });
      txt = keep.join("\n");
    }
    return txt;
  }

  function fallbackCopy(txt) {
    var ta = document.createElement("textarea");
    ta.value = txt; ta.setAttribute("readonly", ""); ta.style.position = "fixed"; ta.style.top = "-1000px";
    document.body.appendChild(ta); ta.select();
    var ok = false;
    try { ok = document.execCommand("copy"); } catch (e) {}
    document.body.removeChild(ta);
    return ok;
  }

  var live = null;                      // one polite status line for screen readers ("Copied")
  function announce(msg) {
    if (!live) {
      live = document.createElement("span"); live.className = "sr-only"; live.setAttribute("role", "status"); live.setAttribute("aria-live", "polite");
      document.body.appendChild(live);
    }
    live.textContent = ""; setTimeout(function () { live.textContent = msg; }, 30);
  }

  function addButton(pre) {
    if (pre.classList.contains("out") || pre.classList.contains("output")) return;
    if (pre.classList.contains("preformatted") && !pre.classList.contains("r-code")) return;
    if (pre.previousElementSibling && pre.previousElementSibling.classList.contains("copy-holder")) return;
    var holder = document.createElement("div"); holder.className = "copy-holder";
    var b = document.createElement("button");
    b.type = "button"; b.className = "copybtn"; b.setAttribute("aria-label", "Copy code"); b.title = "Copy code";
    b.innerHTML = ICON + '<span class="copybtn-text" aria-hidden="true">Copy</span>';
    var label = b.querySelector(".copybtn-text"), timer = null;
    function say(msg, cls) {
      b.classList.remove("copied", "failed"); b.classList.add(cls);
      label.textContent = msg; b.setAttribute("aria-label", msg); b.title = msg;
      announce(msg);
      clearTimeout(timer);
      timer = setTimeout(function () {
        b.classList.remove("copied", "failed"); label.textContent = "Copy"; b.setAttribute("aria-label", "Copy code"); b.title = "Copy code";
      }, 1800);
    }
    b.addEventListener("click", function () {
      var txt = codeText(pre);
      var ok = function () { say("Copied", "copied"); };
      var no = function () { fallbackCopy(txt) ? ok() : say("Not copied: select the text", "failed"); };
      if (navigator.clipboard && navigator.clipboard.writeText) { navigator.clipboard.writeText(txt).then(ok, no); } else { no(); }
    });
    holder.appendChild(b);
    pre.parentNode.insertBefore(holder, pre);
    pre.classList.add("has-copy");
  }

  function init() { Array.prototype.forEach.call(document.querySelectorAll("main pre"), addButton); }
  if (document.readyState === "loading") { document.addEventListener("DOMContentLoaded", init); } else { init(); }
})();
