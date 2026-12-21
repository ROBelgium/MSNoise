"""Fail if commits in a range credit an AI assistant as author, committer
or co-author. Usage: python tools/check_authorship.py BASE..HEAD"""
import re
import subprocess
import sys

PATTERN = re.compile(r"\b(claude|anthropic|copilot|chatgpt|openai)\b", re.I)
TRAILER = re.compile(r"^(co-authored-by|signed-off-by):(.*)$", re.I | re.M)
GENERATED = re.compile(r"generated (with|by) .*\b(claude|copilot|chatgpt)\b", re.I)


def bad_commits(rev_range):
    fmt = "%H%x1f%an <%ae>%x1f%cn <%ce>%x1f%B%x1e"
    out = subprocess.run(["git", "log", f"--format={fmt}", rev_range],
                         capture_output=True, text=True, check=True).stdout
    for rec in filter(str.strip, out.split("\x1e")):
        sha, author, committer, body = rec.strip().split("\x1f", 3)
        why = [f"author {author}" for a in [author] if PATTERN.search(a)]
        why += [f"committer {committer}" for c in [committer] if PATTERN.search(c)]
        why += [f"trailer '{m.group(0).strip()}'" for m in TRAILER.finditer(body)
                if PATTERN.search(m.group(2))]
        why += ["'generated with' line" for _ in [0] if GENERATED.search(body)]
        if why:
            yield sha[:9], why


def main(argv):
    rev_range = argv[1] if len(argv) > 1 else "origin/master..HEAD"
    found = list(bad_commits(rev_range))
    for sha, why in found:
        print(f"::error::{sha}: {'; '.join(why)}")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
