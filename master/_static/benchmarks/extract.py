"""Extract the benchmark figures of the docs from the published, executed notebooks.

Rerun after a notebook result changes:
``git clone --depth 1 --branch gh-pages https://github.com/ROBelgium/MSNoise ghp``
then ``python doc/.static/benchmarks/extract.py ghp/master/notebooks`` (writes next
to this file). Check that the captions in the step pages and in the docstring of
``msnoise.demo`` still match the numbers of the notebooks.
"""
import base64
import io
import json
import os
import sys

from PIL import Image

# output name: (notebook unit or name, index of the image output in the notebook, 1-based)
FIGURES = {
    "unit_01_gap_spectrum": ("01", 1),
    "unit_02_ccf_vs_truth": ("02", 2),
    "unit_03_stack_snr": ("nb_tutorial_stacking", 3),
    "unit_04_labels": ("04", 1),
    "unit_05_mwcs_delays": ("05", 2),
    "unit_05_dtt_fit": ("05", 3),
    "unit_05_low_snr": ("05", 4),
    "unit_06_stretching": ("06", 1),
    "unit_07_coherence_delays": ("07", 1),
    "unit_07_dvv_per_frequency": ("07", 3),
    "unit_08_methods": ("08", 2),
    "unit_08_spectral_change": ("08", 3),
    "unit_09_rolling_measures": ("09", 1),
    "unit_09_reconstruction": ("09", 3),
    "unit_09_waveform": ("09", 6),
    "unit_10_psd": ("10", 1),
    "unit_11_ac_ringing": ("11", 1),
    "unit_99_end_to_end": ("99", 2),
}
CROP_BOTTOM = {"unit_08_spectral_change": 28}   # overlapping date labels
NO_QUANTIZE = {"unit_07_coherence_delays"}       # colour maps band when quantized
MAX_WIDTH = 1100


def images(nb_dir, unit):
    prefix = f"nb_unit_{unit}_" if unit.isdigit() else unit
    fn = next(f for f in os.listdir(nb_dir)
              if f.startswith(prefix) and f.endswith(".ipynb"))
    nb = json.load(open(os.path.join(nb_dir, fn), encoding="utf-8"))
    return [base64.b64decode(o["data"]["image/png"])
            for c in nb["cells"] if c["cell_type"] == "code"
            for o in c.get("outputs", []) if "image/png" in o.get("data", {})]


def main(nb_dir, out):
    cache = {}
    for name, (unit, k) in FIGURES.items():
        imgs = cache.setdefault(unit, images(nb_dir, unit))
        im = Image.open(io.BytesIO(imgs[k - 1])).convert("RGB")
        if name in CROP_BOTTOM:
            im = im.crop((0, 0, im.size[0], im.size[1] - CROP_BOTTOM[name]))
        if im.size[0] > MAX_WIDTH:
            im = im.resize((MAX_WIDTH, round(im.size[1] * MAX_WIDTH / im.size[0])),
                           Image.LANCZOS)
        if name not in NO_QUANTIZE:
            im = im.quantize(colors=256, method=Image.Quantize.MEDIANCUT,
                             dither=Image.Dither.NONE)
        path = os.path.join(out, f"{name}.png")
        im.save(path, optimize=True)
        print(f"{name}: {im.size}, {os.path.getsize(path) // 1024} kB")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2
         else os.path.dirname(os.path.abspath(__file__)))
