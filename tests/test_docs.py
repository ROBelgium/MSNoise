"""Every ``msnoise …`` command shown in the docs and docstrings must exist.

Scans ``doc/**/*.rst`` (except release notes) and the package's ``.py``
files, resolves the leading command words against the click tree and
reports any path that is not a real command.

Links to the documentation printed by ``--help`` point to existing pages."""
import pathlib
import re
import click
from msnoise.scripts.msnoise import cli


ROOT = pathlib.Path(__file__).resolve().parents[1]
_CMD_RE = re.compile(r"(?<![\w/.-])msnoise((?:\s+[a-z][a-z0-9_-]*)+)")
_SKIP_DIRS = ("releasenotes", "_build", ".build", "unused", "notebooks")
# pages that quote MSNoise 1.x commands on purpose
_SKIP_FILES = ("migration_1x.rst", "migration_1x.py")


def _files():
    for p in sorted((ROOT / "doc").rglob("*.rst")):
        if not any(d in p.parts for d in _SKIP_DIRS) and p.name not in _SKIP_FILES:
            yield p
    for p in sorted((ROOT / "msnoise").rglob("*.py")):
        if (not any(d in p.parts for d in _SKIP_DIRS) and "test" not in p.parts
                and p.name not in _SKIP_FILES):
            yield p


def _resolve(words):
    """Return None if *words* lead to a real command, else the bad prefix."""
    group = cli
    for i, w in enumerate(words):
        if not isinstance(group, click.Group):
            return None  # reached a leaf command: rest are arguments
        cmd = group.get_command(None, w)
        if cmd is None:
            # first word that is not a subcommand: fine if we already are
            # at a command; an error if we are still inside a group
            return " ".join(words[: i + 1])
        group = cmd
    return None


def _find_bad():
    bad = []
    for path in _files():
        text = path.read_text(encoding="utf-8", errors="ignore")
        for lineno, line in enumerate(text.splitlines(), 1):
            for m in _CMD_RE.finditer(line):
                words = m.group(1).split()
                # stop at things that are clearly arguments/prose
                kept = []
                for w in words:
                    if w in ("is", "and", "or", "the", "to", "for", "with",
                             "will", "can", "does", "in", "on", "a", "an",
                             "project", "projects", "commands", "command",
                             "version", "package", "documentation", "users",
                             "cli", "itself", "uses", "itself", "has", "was",
                             "be", "run", "runs", "python", "code", "core",
                             "api", "import", "as", "tables", "options",
                             "path", "binary"):
                        break
                    kept.append(w)
                if not kept:
                    continue
                if kept[0] == "plugin":  # plugin names are user-defined
                    continue
                err = _resolve(kept)
                if err:
                    bad.append(f"{path.relative_to(ROOT)}:{lineno}: msnoise {err}")
    return bad


_OPT_RE = re.compile(r"(?<![\w])(--?[A-Za-z][\w-]*)")


def _leaf(words):
    """The click command reached by *words*, and the number of words used."""
    group = cli
    for i, w in enumerate(words):
        if not isinstance(group, click.Group):
            return group, i
        cmd = group.get_command(None, w)
        if cmd is None:
            return (group, i) if not isinstance(group, click.Group) else (None, i)
        group = cmd
    return (group, len(words)) if not isinstance(group, click.Group) else (None, len(words))


def _find_bad_options():
    """Options shown after a full ``msnoise …`` command in a code line
    (a line that starts with ``msnoise``) must exist on that command."""
    bad = []
    for path in _files():
        text = path.read_text(encoding="utf-8", errors="ignore")
        for lineno, line in enumerate(text.splitlines(), 1):
            code = line.strip().split("#")[0]
            if not code.startswith("msnoise "):
                continue
            words = code.split()[1:]
            cmd, n = _leaf(words)
            if cmd is None:
                continue
            known = {o for p_ in cmd.params for o in p_.opts + p_.secondary_opts}
            known |= {"--help"}
            for tok in words[n:]:
                m = _OPT_RE.fullmatch(tok.split("=")[0])
                if m and m.group(1) not in known:
                    bad.append(f"{path.relative_to(ROOT)}:{lineno}: "
                               f"{' '.join(['msnoise'] + words[:n])} {m.group(1)}")
    return bad


def test_doc_command_options_exist():
    bad = _find_bad_options()
    assert not bad, "Unknown options in documented msnoise commands:\n" + "\n".join(bad)


def test_doc_commands_exist():
    bad = _find_bad()
    assert not bad, "Unknown msnoise commands referenced:\n" + "\n".join(bad)


if __name__ == "__main__":  # pragma: no cover
    print("\n".join(_find_bad()))


def test_cli_doc_links():
    src = (ROOT / "msnoise" / "scripts" / "msnoise.py").read_text(encoding="utf-8")
    pages = re.findall(r"https://docs\.msnoise\.org/latest/([\w/]+)\.html", src)
    assert pages
    missing = [p for p in pages if not (ROOT / "doc" / f"{p}.rst").is_file()]
    assert not missing, missing


def test_notebook_links():
    """Relative ``.html`` links in the notebooks point to existing pages."""
    nb = ROOT / "doc" / "notebooks"
    bad = []
    for p in sorted(nb.glob("nb_*.pct.py")):
        for target in re.findall(r"\]\(([^)#\s]+?)\.html(?:#[^)]*)?\)", p.read_text(encoding="utf-8")):
            if "://" in target:
                continue
            base = (nb / target).resolve()
            if not any(base.with_name(base.name + ext).exists()
                       for ext in (".rst", ".pct.py", ".ipynb", ".py")):
                bad.append(f"{p.name}: {target}.html")
    assert not bad, "broken notebook links:\n" + "\n".join(bad)
