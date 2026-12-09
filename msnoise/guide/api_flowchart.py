# Documentation module: the text below is the page "Flow charts API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.flowchart

Flow charts of the workflow steps, drawn from ``# flow:`` comments in the code.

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
'''
