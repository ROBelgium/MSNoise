// Version menu: reads versions.json at the site root (written by the publish
// job of .github/workflows/build_doc.yml) and adds a menu under the search
// box. The site root is the folder above this version's root, so the menu
// works on a custom domain (/master/) and on github.io (/MSNoise/master/).
(function () {
  if (window.location.protocol === "file:") return;
  var rel = document.documentElement.getAttribute("data-content_root") || "./";
  var versionRoot = new URL(rel, window.location.href);      // …/master/
  var siteRoot = new URL("../", versionRoot);                  // …/
  var current = versionRoot.href.slice(siteRoot.href.length);  // "master/"
  if (!current) return;
  fetch(new URL("versions.json", siteRoot)).then(function (r) {
    return r.ok ? r.json() : [];
  }).then(function (versions) {
    if (!versions.length) return;
    if (!versions.some(function (v) { return v.url === current; })) {
      versions.push({name: current.replace(/\/$/, ""), url: current});
    }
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
      // same page in the other version, or its home page if it has none
      var page = window.location.href.slice(versionRoot.href.length);
      var base = new URL(sel.value, siteRoot);
      var target = new URL(page, base);
      fetch(target, {method: "HEAD"}).then(function (r) {
        window.location.href = r.ok ? target.href : base.href;
      }, function () { window.location.href = base.href; });
    });
    label.appendChild(sel);
    box.appendChild(label);
  }).catch(function () {});
})();
