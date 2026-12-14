// First visit: follow the system light/dark setting. The switch button
// (sphinx_rtd_dark_mode) stores the reader's choice under the same key.
(function () {
  try {
    if (localStorage.getItem('theme') === null &&
        window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches) {
      localStorage.setItem('theme', 'dark');
    }
  } catch (e) { /* storage blocked: light theme */ }
})();
