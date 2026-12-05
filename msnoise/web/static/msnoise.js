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

  // Parameters with no effect for the current values: same rules and wording
  // as msnoise/core/param_docs.py (the "depends" column of the config CSVs).
  function paramRules() {
    const el = document.getElementById("param-rules");
    if (!el) return null;
    try { return JSON.parse(el.textContent); } catch (e) { return null; }
  }
  function parseDepends(text) {
    return (text || "").split(";").map((p) => p.trim()).filter(Boolean).map((p) => {
      const m = p.match(/^(!?)\s*([A-Za-z_]\w*)\s*(!=|=|<|>)\s*(.*)$/);
      return m ? { neg: m[1] === "!", name: m[2], op: m[3],
                   vals: m[4].split("|").map((v) => v.trim()) } : null;
    }).filter(Boolean);
  }
  function num(v) {
    const t = String(v).trim();
    return t !== "" && isFinite(Number(t)) ? Number(t) : null;
  }
  function norm(v, type) {
    const t = v == null ? "" : String(v).trim();
    if (type === "bool") return ["Y", "YES", "TRUE", "1", "ON"].includes(t.toUpperCase()) ? "Y" : "N";
    const n = num(t);
    return n !== null ? n : t.toLowerCase();
  }
  function formValue(form, name, rule) {
    const el = form.querySelector('[name="' + name + '"]');
    if (!el) return rule ? rule.default : "";
    if (el.type === "checkbox") return el.checked ? "Y" : "N";
    return el.value;
  }
  function holds(c, form, rules) {
    const r = rules[c.name] || {};
    const raw = formValue(form, c.name, r);
    let ok;
    if (c.op === "<" || c.op === ">") {
      const a = num(raw), b = num(c.vals[0]);
      ok = a !== null && b !== null && (c.op === "<" ? a < b : a > b);
    } else {
      const cur = norm(raw, r.type);
      const hit = c.vals.some((v) => norm(v, r.type) === cur);
      ok = c.op === "=" ? hit : !hit;
    }
    return ok !== c.neg;
  }
  function show(v) { return v === "" || v == null ? "empty" : String(v); }
  function unusedReason(name, form, rules, seen) {
    const r = rules[name];
    if (!r || !r.depends) return null;
    seen = new Set(seen || []); seen.add(name);
    for (const c of parseDepends(r.depends)) {
      if (!seen.has(c.name)) {
        const up = unusedReason(c.name, form, rules, seen);
        if (up) return c.name + " is unused (" + up + ")";
      }
      if (!holds(c, form, rules)) return c.name + " is " + show(formValue(form, c.name, rules[c.name]));
    }
    return null;
  }
  function updateUnused(form) {
    const rules = paramRules();
    if (!rules || !form) return;
    form.querySelectorAll(".param[data-param]").forEach((p) => {
      const why = unusedReason(p.dataset.param, form, rules);
      p.classList.toggle("unused", !!why);
      const w = p.querySelector(".unused-why");
      if (w) { w.hidden = !why; w.querySelector("span").textContent = why || ""; }
    });
  }
  ["input", "change"].forEach((ev) => document.addEventListener(ev, (e) => {
    if (e.target.closest && e.target.closest("form") && document.getElementById("param-rules"))
      updateUnused(e.target.closest("form"));
  }));
  document.addEventListener("DOMContentLoaded", () => {
    const r = document.getElementById("param-rules");
    if (r) updateUnused(r.closest("form"));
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
