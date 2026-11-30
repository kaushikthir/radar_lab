"""
MAS10 coast: the same picture with and without coherent summing (W-band version of
tools/coherent_compare.py).

    python3 tools/mas10_coherent_compare.py

Only ONE thing differs between the two pictures:
  coherent      echoes in a range cell are added as waves (with phase), then squared
  not coherent  echoes are added as powers
Same for both: MAS10 settings, measured MAS10 antenna pattern, the Hann range blur (the
measured MAS10 blur has no phase, so coherent cannot run with it; both pictures use Hann so
only the summing differs), ships = W-band tables (sqrt f), land = SURF (two runs added),
the same receiver noise (5.2e-19 W, same seed), the same display floor (10 dB below the noise).
Scene: 0.4x coast, 1 km (as tools/mas10_set.py).
Output: results/coast_scene/mas10/coherent_compare/ (runs/, coherent_closeups.jpg, numbers printed).
"""

import copy
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mas10_coast as M           # noqa: E402
import halo20_look as smudge      # noqa: E402
import wiki_pair_grid             # noqa: E402

C = M.C
C.OUTPUT_DIR = os.path.join(M.H.LAB, "results", "coast_scene/mas10", "coherent_compare")
C.GEOMETRY_DIR = os.path.join(C.OUTPUT_DIR, "geom")
FLOOR_DBW = 10 * np.log10(M.NOISE_W) - 10

# feature, (range, bearing) or None = landmark name, close-up half size (0.4x the HALO20 boxes)
FEATURES = [("commando 8 m", (300, -30), 100), ("PHA 80 m", (520, 150), 180),
            ("FREMM 142 m", (580, 15), 180), ("DTMB 152 m", (880, -120), 115),
            ("island (land)", "island", 200), ("cliff headland (land)", "cliff headland", 180)]


def summing(config, coherent):
    c = copy.deepcopy(config)
    if coherent:
        c["measurement"].update(model="fmcw_hann_coherent")
    else:
        c["measurement"].update(model="direct", phase=False, accumulation="sum", psf="hann")
    return c


def main():
    os.makedirs(C.OUTPUT_DIR, exist_ok=True)
    land = C.build_land()
    C.find_landmarks(land)
    lt = C.make_land_targets(C.write_land_in_bench_frame(land))
    st = C.make_ship_targets()
    surf, ships, _ = M.configs(M.DEFAULT_TABLES)
    noise = None
    power = {}
    for coherent in (False, True):
        tag = "coherent" if coherent else "not_coherent"
        p_ships, bin_m = C.scan_with_bench(f"ships_{tag}", summing(ships, coherent), st + lt)
        p_land, _ = C.scan_with_bench(f"land_{tag}", summing(surf, coherent), lt)
        if noise is None:
            noise = np.random.default_rng(11).exponential(M.NOISE_W, p_ships.shape)
        power[tag] = (p_ships, p_land)
    counts = {t: smudge.to_counts(s + l + noise, FLOOR_DBW) for t, (s, l) in power.items()}

    landmarks = {name: (r, b) for name, r, b in C.LANDMARKS}
    panels = []
    for label, where, half in FEATURES:
        r, b = landmarks[where] if isinstance(where, str) else where
        for tag, word in (("not_coherent", "not coherent"), ("coherent", "coherent")):
            panels.append((f"{label} · {word}", counts[tag], r, b, half))
    wiki_pair_grid.save(panels, bin_m, os.path.join(C.OUTPUT_DIR, "coherent_closeups.jpg"))

    # totals per ship (ships run) and for land: coherent minus not coherent
    def window(p, r, b, half):
        n = p.shape[0]
        k = int(round((b % 360) / 360 * n))
        w = int(np.ceil(np.degrees(np.arctan(half / r)) / 360 * n))
        rows = [(k + i) % n for i in range(-w, w + 1)]
        return p[rows, max(0, int((r - half) / bin_m)):int((r + half) / bin_m)]

    for label, where, half in FEATURES[:4]:
        r, b = where
        a, c = window(power["not_coherent"][0], r, b, half), window(power["coherent"][0], r, b, half)
        print(f"{label:14s} total {10 * np.log10(c.sum() / a.sum()):+5.1f} dB   peak {10 * np.log10(c.max() / a.max()):+5.1f} dB")
    print(f"{'land':14s} total {10 * np.log10(power['coherent'][1].sum() / power['not_coherent'][1].sum()):+5.1f} dB")
    print("wrote", os.path.join(C.OUTPUT_DIR, "coherent_closeups.jpg"))


if __name__ == "__main__":
    main()
