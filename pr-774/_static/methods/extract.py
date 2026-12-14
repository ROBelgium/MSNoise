"""Extract the figures of the "How dv/v is measured" pages from the executed
notebook ``nb_methods_statistics``.

Rerun after a result changes: execute the notebook (or take it from the
published docs: ``git clone --depth 1 --branch gh-pages
https://github.com/ROBelgium/MSNoise ghp``), then
``python doc/.static/methods/extract.py <dir with nb_methods_statistics.ipynb>``
(writes next to this file). Check that the numbers in the captions of
``msnoise/guide/methods_*.py`` still match the notebook output.
"""
import base64
import io
import json
import os
import sys

from PIL import Image

# output name: index of the image output in the notebook (1-based)
FIGURES = {"fits": 1, "phasor": 2, "errors": 3, "tests": 4}
WIDTH = 1100


def main(nbdir):
    nb = json.load(open(os.path.join(nbdir, "nb_methods_statistics.ipynb"),
                        encoding="utf-8"))
    images = [o["data"]["image/png"] for c in nb["cells"] for o in c.get("outputs", [])
              if "image/png" in o.get("data", {})]
    here = os.path.dirname(os.path.abspath(__file__))
    for name, i in FIGURES.items():
        im = Image.open(io.BytesIO(base64.b64decode(images[i - 1]))).convert("RGB")
        if im.width > WIDTH:
            im = im.resize((WIDTH, round(im.height * WIDTH / im.width)), Image.LANCZOS)
        out = os.path.join(here, f"{name}.png")
        im.quantize(256).save(out, optimize=True)
        print(f"{name}: {im.size}, {os.path.getsize(out) // 1024} kB")


if __name__ == "__main__":
    main(sys.argv[1])
