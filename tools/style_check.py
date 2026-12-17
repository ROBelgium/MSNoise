"""House-style check of the documentation (see the "Style" section of
msnoise/guide/writing_docs.py).

Lists, in the text that is rendered (docstrings of .py files, .rst, the help
of the config CSVs, notebook markdown), outside code blocks: em dashes, arrows
in prose, "- **Term**: text" bullets and the words to avoid. These are also
the marks readers associate with machine-written text. Every hit needs a
reason to stay.

    python tools/style_check.py msnoise/guide/*.py doc/*.rst
"""
import io, re, sys, tokenize, pathlib
BANNED = r"\b(seamless|leverag\w*|comprehensive|powerful|fully|enables?|ensures?|simply|just|easy|easily)\b"
RX = {"dash": r"—", "arrow": r"(?<!`)[A-Za-z)] (?:→|->) [A-Za-z(]", "boldlead": r"^\s*(?:[-*]|\d+\.)\s+\*\*[^*]{2,60}\*\*\s*[:—–.-]", "word": BANNED}
def segments(p):
    s = p.read_text(errors="ignore")
    if p.suffix != ".py":
        yield 1, s; return
    try:
        for t in tokenize.generate_tokens(io.StringIO(s).readline):
            if t.type == tokenize.STRING and (t.string.lstrip("rRbBuUfF").startswith(('"""', "'''"))):
                yield t.start[0], t.string
    except tokenize.TokenError:
        pass
for f in sys.argv[1:]:
    p = pathlib.Path(f)
    if p.name == "writing_docs.py": continue
    for l0, seg in segments(p):
        incode = False
        for i, line in enumerate(seg.splitlines()):
            st = line.strip()
            if st.startswith((".. code-block", "::")) or st.endswith("::"): incode = True; ind = len(line) - len(line.lstrip()); continue
            if incode:
                if st and (len(line) - len(line.lstrip())) <= ind: incode = False
                else: continue
            if re.fullmatch(r"[-*]?\s*—\s*", st): continue      # empty table cell
            for k, rx in RX.items():
                if re.search(rx, line, re.I if k == "word" else 0):
                    print(f"{k}\t{f}:{l0+i}\t{st[:160]}")
