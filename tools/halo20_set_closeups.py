"""
HALO20 coast close-ups with the same four rows as the MAS10 set (tools/mas10_set.py):
M2.1 + aspect RCS, the realistic version, M1, M1 + noise. Redraw only, from saved runs:
  results/coast_scene/halo20/coast/runs/{ships_flat,land_flat,ships_coh,land_coh}
  results/coast_scene/halo20/coast_m1/runs/{m1,m1_noise}
The realistic version is rebuilt exactly as tools/halo20_coast.py does (same blur, seed 11).

    python3 tools/halo20_set_closeups.py

Output: results/coast_scene/halo20/coast_m1/closeups_4rows.png
"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_coast as coast      # noqa: E402
import halo20_look as smudge      # noqa: E402

COAST = os.path.join(coast.halo20_setup.OUT, "coast", "runs")
M1 = os.path.join(coast.halo20_setup.OUT, "coast_m1", "runs")


def load(d, name):
    p = os.path.join(d, name)
    return np.load(os.path.join(p, "power_000.npy")).astype(float), json.load(open(os.path.join(p, "meta.json")))["bin_m"]


def main():
    land = coast.build_land()
    coast.find_landmarks(land)
    (sf, bin_m), (lf, _), (sc, _), (lc, _) = (load(COAST, n) for n in ("ships_flat", "land_flat", "ships_coh", "land_coh"))
    (m1, _), (m1n, _) = load(M1, "m1"), load(M1, "m1_noise")
    blur, _ = smudge.sub_kernel()
    noise = np.random.default_rng(11).exponential(smudge.NOISE_W, sf.shape)
    floor = 10 * np.log10(smudge.NOISE_W) - 10
    pictures = {"M2.1 + aspect RCS": sf + lf,
                "+ coherent, blur, noise": smudge.spread(sc + lc, blur) + noise,
                "M1": m1, "M1 + noise": m1n}
    coast.OUTPUT_DIR = os.path.join(coast.halo20_setup.OUT, "coast_m1")
    counts = {k: smudge.to_counts(p, floor) for k, p in pictures.items()}
    coast.save_closeups(counts, bin_m)
    src = os.path.join(coast.OUTPUT_DIR, "closeups.png")
    dst = os.path.join(coast.OUTPUT_DIR, "closeups_4rows.png")
    os.replace(src, dst)
    print("wrote", dst)


if __name__ == "__main__":
    main()
