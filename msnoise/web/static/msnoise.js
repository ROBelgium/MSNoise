// MSNoise web interface: theme, plots, live form helpers.
(function () {
  const root = document.documentElement;
  function theme() {
    let t = null;
    try { t = localStorage.getItem("msnoise-theme"); } catch (e) {}
    if (!t) t = window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
    root.setAttribute("data-bs-theme", t);
  }
  theme();
  window.msnToggleTheme = function () {
    const t = root.getAttribute("data-bs-theme") === "dark" ? "light" : "dark";
    root.setAttribute("data-bs-theme", t);
    try { localStorage.setItem("msnoise-theme", t); } catch (e) {}
    renderPlots(document);
  };

  function css(v) { return getComputedStyle(root).getPropertyValue(v).trim(); }

  function styled(layout) {
    const ink = css("--ink"), rule = css("--rule"), ink2 = css("--ink-2");
    const ax = (a) => Object.assign({ gridcolor: rule, zerolinecolor: rule, linecolor: rule,
      tickfont: { color: ink2 }, title: {} }, a || {});
    const l = Object.assign({}, layout);
    l.paper_bgcolor = "rgba(0,0,0,0)";
    l.plot_bgcolor = "rgba(0,0,0,0)";
    l.font = { family: "Plex Sans, system-ui, sans-serif", color: ink, size: 12 };
    l.xaxis = ax(layout.xaxis); l.yaxis = ax(layout.yaxis);
    if (l.xaxis.title && l.xaxis.title.text) l.xaxis.title.font = { color: ink2, size: 12 };
    if (l.yaxis.title && l.yaxis.title.text) l.yaxis.title.font = { color: ink2, size: 12 };
    l.hoverlabel = { font: { family: "Plex Sans, sans-serif" } };
    return l;
  }

  function renderPlots(scope) {
    if (!window.Plotly) return;
    scope.querySelectorAll("[data-fig]").forEach(function (el) {
      try {
        const fig = JSON.parse(el.getAttribute("data-fig"));
        Plotly.react(el, fig.data, styled(fig.layout),
          { displaylogo: false, responsive: true,
            modeBarButtonsToRemove: ["lasso2d", "select2d", "autoScale2d"] });
      } catch (e) { el.textContent = "Plot error: " + e; }
    });
  }
  window.renderPlots = renderPlots;
  document.addEventListener("DOMContentLoaded", () => renderPlots(document));
  document.addEventListener("htmx:afterSwap", (e) => renderPlots(e.target));

  // CSRF header for htmx requests
  document.addEventListener("htmx:configRequest", function (e) {
    const m = document.querySelector('meta[name="csrf-token"]');
    if (m) e.detail.headers["X-CSRFToken"] = m.content;
  });

  // "reset to default" buttons: set the value, then let htmx re-validate
  document.addEventListener("click", function (e) {
    const b = e.target.closest("[data-default-for]");
    if (!b) return;
    e.preventDefault();
    const el = document.querySelector('[name="' + b.dataset.defaultFor + '"]');
    if (!el) return;
    if (el.type === "checkbox") el.checked = ["Y", "True", "true", "1"].includes(b.dataset.value);
    else el.value = b.dataset.value;
    el.dispatchEvent(new Event("input", { bubbles: true }));
    el.dispatchEvent(new Event("change", { bubbles: true }));
  });
})();
