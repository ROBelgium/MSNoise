r"""Flow charts of the workflow steps, drawn from ``# flow:`` comments in the code.

The documentation of each step shows how its worker runs. The chart is not
drawn by hand: short comments in the code mark the boxes, and the Python
structure around them (``if``, ``for``, ``while``, ``continue``…) gives the
arrows. The chart therefore changes with the code.

Comment syntax (one per line, anywhere inside the function):

``# flow: Read the files``
    A step (box). It is placed where the comment stands.
``# flow: ? Gaps in the trace?``
    A decision (diamond), on the line just above an ``if``. The ``if`` body
    is the "yes" branch, the ``else`` body the "no" branch (put its comments
    below the ``else:`` line).
``# flow: ? each station``
    A loop (hexagon), on the line just above a ``for`` or ``while``. Its body
    is repeated; ``continue`` returns to it, ``break`` leaves it.
``# flow: > msnoise.core.preprocessing.preprocess``
    Draws the flow of another function here, in a frame (one level deep; draw
    deeper functions in a chart of their own).

Statements with no comment are not drawn. An unmarked ``if``, ``for``,
``with`` or ``try`` is transparent: the comments inside it are drawn in
sequence. ``continue``, ``break`` and ``return`` are followed only in the
branches of a marked decision or loop.

In the documentation: ``.. msnoise-flow:: msnoise.s02_preprocessing.main``.
"""
import ast
import importlib
import inspect
import io
import textwrap
import tokenize

__all__ = ["flow_dot", "flow_comments"]

_STYLE = {
    "step": 'shape=box, style="rounded,filled", fillcolor="#e8f0fa", color="#4a7ab5"',
    "decision": 'shape=diamond, style=filled, fillcolor="#ffffff", color="#4a7ab5"',
    "loop": 'shape=hexagon, style=filled, fillcolor="#fff6e0", color="#c08a1e"',
    "end": 'shape=oval, style=filled, fillcolor="#24467f", color="#24467f", fontcolor="white"',
}


def _resolve(qualname):
    """Function object of ``package.module.function``."""
    mod, _, name = qualname.rpartition(".")
    return getattr(importlib.import_module(mod), name)


def flow_comments(func):
    """``{line: text}`` of the ``# flow:`` comments of *func* (lines relative
    to the dedented source, 1-based)."""
    src = textwrap.dedent(inspect.getsource(inspect.unwrap(func)))
    out = {}
    for tok in tokenize.generate_tokens(io.StringIO(src).readline):
        if tok.type == tokenize.COMMENT:
            text = tok.string.lstrip("#").strip()
            if text.startswith("flow:"):
                out[tok.start[0]] = text[5:].strip()
    return src, out


class _Builder:
    def __init__(self):
        self.nodes, self.edges, self.clusters = [], [], []
        self.n = 0

    def node(self, kind, label, where=None):
        self.n += 1
        name = f"n{self.n}"
        tip = f', tooltip="{where}"' if where else ""
        lab = label.replace('"', r'\"')
        self.nodes.append((where[0] if where else None,
                           f'{name} [label="{_wrap(lab)}", {_STYLE[kind]}{tip}];'))
        return name

    def link(self, exits, target, back=False):
        for src, lab in exits:
            self.edges.append((src, target, lab, back))


def _wrap(text, width=24):
    return r"\n".join(textwrap.wrap(text, width, break_long_words=False, break_on_hyphens=False)) or text


class _Flow:
    """Builds the graph of one function body."""

    def __init__(self, b, func, cluster=None, depth=0):
        self.b, self.depth, self.cluster = b, depth, cluster
        self.src, self.marks = flow_comments(func)
        self.file = inspect.getsourcefile(inspect.unwrap(func))
        self.line0 = inspect.getsourcelines(inspect.unwrap(func))[1]
        self.used = set()

    def _where(self, line):
        import os
        return (self.cluster, f"{os.path.basename(self.file)}:{self.line0 + line - 1}")

    def _marks_between(self, a, b):
        ks = [k for k in sorted(self.marks) if a <= k < b and k not in self.used]
        self.used.update(ks)
        return [(k, self.marks[k]) for k in ks]

    def _steps(self, marks, pending):
        """Chain plain step / include marks; returns (entry, exits)."""
        entry = None
        for k, text in marks:
            if text.startswith("?"):
                raise ValueError(f"{self.file}:{self.line0 + k - 1}: '# flow: ?' must "
                                 "be just above an if, for or while")
            if text.startswith(">"):
                e, x = self._include(text[1:].strip())
                if e is None:
                    continue
            else:
                e = self.b.node("step", text, self._where(k))
                x = [(e, "")]
            self.b.link(pending, e)
            entry = entry or e
            pending = x
        return entry, pending

    def _include(self, qualname):
        if self.depth >= 1:
            return None, None
        func = _resolve(qualname)
        sub = _Flow(self.b, func, cluster=qualname.rsplit(".", 1)[-1], depth=self.depth + 1)
        body = ast.parse(sub.src).body[0].body
        e, x = sub.block(body, [], None, honor=False)
        x = x or []
        self.b.clusters.append(qualname)
        return e, x

    def block(self, stmts, pending, loop, honor, end_line=None):
        """Walk *stmts*; *pending* are dangling (node, label) edges into the
        block. Returns (entry, exits). *loop* = (head, breaks list)."""
        entry = None
        prev_end = 0      # earlier comments are already used: take the rest
        for s in stmts:
            start = self._first_line(s)
            marks = self._marks_between(prev_end, start)
            head = None
            if marks and marks[-1][1].startswith("?") and isinstance(s, (ast.If, ast.For, ast.While, ast.AsyncFor)):
                head = marks.pop()
            e, pending = self._steps(marks, pending)
            entry = entry or e
            e, pending = self.stmt(s, head, pending, loop, honor)
            entry = entry or e
            prev_end = s.end_lineno + 1
            if pending is None:          # control left the block
                return entry, None
        # comments after the last statement of the block (same indentation)
        if stmts and end_line:
            e, pending = self._steps(self._marks_between(prev_end, end_line), pending)
            entry = entry or e
        return entry, pending

    @staticmethod
    def _first_line(s):
        return min([s.lineno] + [d.lineno for d in getattr(s, "decorator_list", [])])

    def stmt(self, s, head, pending, loop, honor):
        b = self.b
        if head is not None and isinstance(s, ast.If):
            k, text = head
            d = b.node("decision", text[1:].strip(), self._where(k))
            b.link(pending, d)
            ye, yx = self.block(s.body, [(d, "yes")], loop, True, self._else_line(s))
            exits = list(yx or [])
            if s.orelse:
                ne, nx = self.block(s.orelse, [(d, "no")], loop, True, s.end_lineno + 1)
                exits += nx or []
            else:
                exits.append((d, "no"))
            return d, exits
        if head is not None:              # marked loop
            k, text = head
            h = b.node("loop", text[1:].strip(), self._where(k))
            b.link(pending, h)
            breaks = []
            be, bx = self.block(s.body, [(h, "next")], (h, breaks), True, s.end_lineno + 1)
            b.link(bx or [], h, back=True)
            return h, [(h, "done")] + breaks
        if honor and isinstance(s, ast.Continue) and loop:
            b.link(pending, loop[0], back=True)
            return None, None
        if honor and isinstance(s, ast.Break) and loop:
            loop[1].extend(pending)
            return None, None
        if honor and isinstance(s, (ast.Return, ast.Raise)):
            b.link(pending, "END")
            return None, None
        # transparent compound statements
        entry = None
        for field in ("body", "orelse", "handlers", "finalbody"):
            for part in getattr(s, field, []) or []:
                body = part.body if isinstance(part, ast.ExceptHandler) else [part]
                e, pending2 = self.block(body, pending, loop, False)
                if e is not None:
                    entry = entry or e
                    pending = pending2
        if entry is None:
            return None, pending
        return entry, pending

    def _else_line(self, s):
        """Line of the ``else:``/``elif`` of *s* (comments above it close the
        "yes" branch, comments below it open the "no" branch)."""
        if not s.orelse:
            return s.body[-1].end_lineno + 1
        lines = self.src.split("\n")
        for k in range(s.body[-1].end_lineno + 1, s.orelse[0].lineno + 1):
            if lines[k - 1].strip().startswith(("else", "elif")):
                return k
        return s.orelse[0].lineno


def flow_dot(qualname, title=None):
    """DOT source of the flow chart of the function *qualname*."""
    func = _resolve(qualname)
    b = _Builder()
    f = _Flow(b, func)
    body = ast.parse(f.src).body[0].body
    entry, exits = f.block(body, [("START", "")], None, honor=True)
    b.link(exits or [], "END")
    if not f.marks:
        raise ValueError(f"{qualname} has no '# flow:' comment")
    lost = set(f.marks) - f.used
    if lost:
        raise ValueError(f"{qualname}: '# flow:' comments not placed (lines "
                         f"{sorted(f.line0 + k - 1 for k in lost)} of {f.file})")
    lines = [
        "digraph flow {",
        '  rankdir=TB; bgcolor="transparent"; nodesep=0.3; ranksep=0.3;',
        '  node [fontname="Helvetica", fontsize=10, margin="0.12,0.04"];',
        '  edge [color="#4a7ab5", arrowsize=0.6, fontname="Helvetica", fontsize=9, fontcolor="#555555"];',
        f'  START [label="{title or "start"}", {_STYLE["end"]}];',
        f'  END [label="end", {_STYLE["end"]}];',
    ]
    clusters = {}
    for cl, txt in b.nodes:
        clusters.setdefault(cl, []).append(txt)
    for cl, txts in clusters.items():
        if cl is None:
            lines += ["  " + t for t in txts]
        else:
            lines += [f'  subgraph "cluster_{cl}" {{',
                      f'    label="{cl}()"; fontname="Helvetica"; fontsize=10;'
                      ' style="rounded,dashed"; color="#9bb3d1";']
            lines += ["    " + t for t in txts] + ["  }"]
    seen = set()
    for s, t, lab, back in b.edges:
        if (s, t, lab) in seen:
            continue
        seen.add((s, t, lab))
        attrs = ([f'label="{lab}"'] if lab else []) + (
            ['constraint=false', 'style=dashed'] if back else [])
        lines.append(f'  {s} -> {t}' + (f' [{", ".join(attrs)}];' if attrs else ";"))
    lines.append("  { rank=sink; END; }")
    lines.append("}")
    return "\n".join(lines)
