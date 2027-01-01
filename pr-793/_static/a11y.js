// Accessibility fixes for markup we do not write ourselves:
// - graphviz SVGs (<object>) get the :alt: text as their accessible name;
// - the theme's sidebar captions have role="heading" but no level;
// - a "skip to content" link, named landmarks (sidebar, page contents, footer);
// - boxes that scroll sideways (code, wide tables, diagrams) take keyboard focus;
// - the light/dark switch (added by sphinx_rtd_dark_mode on load) gets a name.
document.addEventListener("DOMContentLoaded", function () {
  document.querySelectorAll("object.graphviz").forEach(function (o) {
    var alt = (o.textContent || "").trim();
    o.setAttribute("role", "img");
    if (alt) o.setAttribute("aria-label", alt);
  });
  document.querySelectorAll('[role="heading"]:not([aria-level])').forEach(function (h) {
    h.setAttribute("aria-level", "2");
  });

  var main = document.querySelector('[role="main"]');
  if (main) {
    if (!main.id) main.id = "main-content";
    main.setAttribute("tabindex", "-1");
    var skip = document.createElement("a");
    skip.className = "skip-link";
    skip.href = "#" + main.id;
    skip.textContent = "Skip to content";
    document.body.insertBefore(skip, document.body.firstChild);
  }
  var side = document.querySelector("nav.wy-nav-side");
  if (side && !side.hasAttribute("aria-label")) side.setAttribute("aria-label", "Sidebar");
  document.querySelectorAll("nav.contents:not([aria-label])").forEach(function (n) {
    n.setAttribute("aria-label", "On this page");
  });
  // the theme puts role="contentinfo" on a div inside the footer: move it to
  // the footer, so the prev/next buttons are inside the landmark too
  var foot = document.querySelector("footer"), info = foot && foot.querySelector('[role="contentinfo"]');
  if (info) { info.removeAttribute("role"); foot.setAttribute("role", "contentinfo"); }

  // the switch button is added later (jQuery ready): name it when it appears
  function nameSwitch() {
    var sw = document.getElementById("themeSwitcher");
    if (!sw) return false;
    sw.setAttribute("aria-label", "Switch between light and dark theme");
    sw.setAttribute("title", "Light / dark theme");
    return true;
  }
  if (!nameSwitch() && window.MutationObserver) {
    var mo = new MutationObserver(function () { if (nameSwitch()) mo.disconnect(); });
    mo.observe(document.body, { childList: true });
  }
});

// sideways scrollers: focusable only while their content is wider than they are
// (rechecked when the theme wraps the tables after load, and on resize)
function markScrollers() {
  document.querySelectorAll(".rst-content pre, .rst-content .wy-table-responsive, .rst-content div.graphviz")
    .forEach(function (el) {
      if (el.scrollWidth > el.clientWidth + 1) el.setAttribute("tabindex", "0");
      else if (el.getAttribute("tabindex") === "0") el.removeAttribute("tabindex");
    });
}
var _scrollTimer;
function markScrollersSoon() { clearTimeout(_scrollTimer); _scrollTimer = setTimeout(markScrollers, 100); }
window.addEventListener("load", function () {
  markScrollers();
  var rc = document.querySelector(".rst-content");
  if (rc && window.MutationObserver)
    new MutationObserver(markScrollersSoon).observe(rc, { childList: true, subtree: true });
});
window.addEventListener("resize", markScrollersSoon);

// sphinx_rtd_dark_mode writes "Dark theme provided by <a>MrDogeBro</a>" into the
// footer (jQuery ready, which can run after "load"); the author's site no
// longer answers: keep the credit, drop the link.
(function () {
  function unlink() {
    document.querySelectorAll('footer a[href*="mrdogebro.com"]').forEach(function (a) {
      a.replaceWith(document.createTextNode(a.textContent));
    });
  }
  document.addEventListener("DOMContentLoaded", function () {
    var f = document.querySelector("footer");
    if (!f) return;
    unlink();
    new MutationObserver(unlink).observe(f, { childList: true, subtree: true });
  });
})();
