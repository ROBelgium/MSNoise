// Accessibility fixes for markup we do not write ourselves:
// - graphviz SVGs (<object>) get the :alt: text as their accessible name;
// - the theme's sidebar captions have role="heading" but no level.
document.addEventListener("DOMContentLoaded", function () {
  document.querySelectorAll("object.graphviz").forEach(function (o) {
    var alt = (o.textContent || "").trim();
    o.setAttribute("role", "img");
    if (alt) o.setAttribute("aria-label", alt);
  });
  document.querySelectorAll('[role="heading"]:not([aria-level])').forEach(function (h) {
    h.setAttribute("aria-level", "2");
  });
});
