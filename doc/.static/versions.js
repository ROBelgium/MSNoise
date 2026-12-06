// Version menu: reads /versions.json (written by the publish job of
// .github/workflows/build_doc.yml) and adds a menu under the search box.
// Shown only on the published site (docs.msnoise.org).
(function () {
  var parts = window.location.pathname.split("/").filter(Boolean);
  if (!parts.length || window.location.protocol === "file:") return;
  var current = "/" + parts[0] + "/";
  fetch("/versions.json").then(function (r) { return r.ok ? r.json() : []; })
    .then(function (versions) {
      if (!versions.length) return;
      var here = versions.some(function (v) { return v.url === current; });
      if (!here) versions.push({name: parts[0], url: current});
      var box = document.querySelector(".wy-side-nav-search");
      if (!box) return;
      var label = document.createElement("label");
      label.className = "msnoise-version";
      label.textContent = "Version ";
      var sel = document.createElement("select");
      sel.setAttribute("aria-label", "Documentation version");
      versions.forEach(function (v) {
        var o = document.createElement("option");
        o.value = v.url; o.textContent = v.name;
        if (v.url === current) o.selected = true;
        sel.appendChild(o);
      });
      sel.addEventListener("change", function () {
        // same page in the other version (the root if it does not exist)
        var rest = window.location.pathname.slice(current.length);
        var target = sel.value + rest;
        fetch(target, {method: "HEAD"}).then(function (r) {
          window.location.href = r.ok ? target : sel.value;
        }, function () { window.location.href = sel.value; });
      });
      label.appendChild(sel);
      box.appendChild(label);
    }).catch(function () {});
})();
