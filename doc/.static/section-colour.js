// Each part of the documentation has its own colour (vivid.css): the part of
// the current page is the sidebar caption above its entry. The home page and
// pages outside the sidebar keep the default colour.
(function () {
  var PARTS = ["start", "workflows", "results", "methods", "recipes",
               "reference", "development"];
  function mark() {
    var cur = document.querySelector(".wy-menu-vertical li.toctree-l1.current");
    if (!cur) return;
    var ul = cur.parentElement, p = ul && ul.previousElementSibling;
    if (!p || !p.classList.contains("caption")) return;
    var caps = Array.prototype.slice.call(
      document.querySelectorAll(".wy-menu-vertical p.caption"));
    var i = caps.indexOf(p);
    if (i >= 0 && i < PARTS.length)
      document.documentElement.setAttribute("data-part", PARTS[i]);
  }
  if (document.readyState === "loading")
    document.addEventListener("DOMContentLoaded", mark);
  else mark();
})();
