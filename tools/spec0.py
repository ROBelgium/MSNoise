#!/usr/bin/env python
"""Minimum dependency versions allowed by SPEC 0 on a given date.

SPEC 0 (https://scientific-python.org/specs/spec-0000/): Python versions are
supported for 3 years after release, core packages for 2 years after each
feature release (X.Y.0). Release dates of the core packages come from PyPI.

    python tools/spec0.py                    # today
    python tools/spec0.py --date 2027-06-01  # a planned release date
"""
import argparse
import json
import re
import tomllib
import urllib.request
from datetime import date, timedelta
from pathlib import Path

CORE = ["numpy", "scipy", "matplotlib", "pandas", "xarray"]

# PyPI has no Python release dates; projected dates for future versions.
PYTHON = {"3.10": "2021-10-04", "3.11": "2022-10-24", "3.12": "2023-10-02",
          "3.13": "2024-10-07", "3.14": "2025-10-07", "3.15": "2026-10-07",
          "3.16": "2027-10-05"}


def feature_releases(package):
    """(upload date, version) of each final X.Y.0 release on PyPI, oldest first."""
    url = f"https://pypi.org/pypi/{package}/json"
    with urllib.request.urlopen(url, timeout=30) as r:
        releases = json.load(r)["releases"]
    out = []
    for version, files in releases.items():
        parts = version.split(".")
        if not files or not re.fullmatch(r"[0-9.]+", version) or \
                (len(parts) > 2 and parts[2] != "0"):
            continue
        uploaded = min(f["upload_time"][:10] for f in files)
        out.append((date.fromisoformat(uploaded), version))
    return sorted(out)


def floor(releases, on, years):
    """Oldest version released less than `years` years before `on`."""
    start = on - timedelta(days=int(365.25 * years))
    kept = [v for d, v in releases if start < d <= on]
    return kept[0] if kept else None


def current_minimums():
    """Minimum versions declared in pyproject.toml."""
    project = tomllib.loads(
        (Path(__file__).parents[1] / "pyproject.toml").read_text())["project"]
    mins = {"python": project["requires-python"].lstrip(">=").split()[0]}
    for dep in project["dependencies"]:
        m = re.match(r"([A-Za-z0-9_\-]+)\s*>=\s*([0-9.]+)", dep)
        if m:
            mins[m.group(1).lower()] = m.group(2)
    return mins


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--date", type=date.fromisoformat, default=date.today())
    on = parser.parse_args().date
    python = [(date.fromisoformat(d), v) for v, d in PYTHON.items()]
    rows = [("python", floor(python, on, 3))]
    rows += [(p, floor(feature_releases(p), on, 2)) for p in CORE]
    mins = current_minimums()
    print(f"SPEC 0 minimums on {on}")
    print(f"{'package':<12}{'SPEC 0':>10}{'pyproject':>12}")
    for package, version in rows:
        print(f"{package:<12}{version or '?':>10}{mins.get(package, '-'):>12}")


if __name__ == "__main__":
    main()
