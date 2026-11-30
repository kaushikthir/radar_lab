"""
Fog recording: the support ship (AIS 235008177, ~28 m per Navtech) seen
from behind as it pulls away from the test vessel (AIS 232040743).

    python3 tools/fog.py track
"""

import json
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # tools/ (archived script)
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import colraw  # noqa: E402
import pictures as P  # noqa: E402

LAB = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FOG = os.path.join(LAB, "..", "coleraw_recordings", "open_sea", "Fog",
                   "fog-detection_1_20260304135331195_ED7417.colraw")
OUT = os.path.join(LAB, "results", "archive", "fog")


def track():
    os.makedirs(OUT, exist_ok=True)
    last = (920.0, 271.0)
    points = []
    for k, (cfg, t, image, filled) in enumerate(colraw.rotations(FOG)):
        d = np.nan_to_num(P.real_db(image, filled), nan=-99.0)
        n, bin_m = cfg.azimuth_samples, cfg.bin_size_m
        rng, brg = last
        row0 = int(brg / (360.0 / n))
        rows = [(row0 + i) % n for i in range(-6, 7)]
        lo, hi = int((rng - 25) / bin_m), min(d.shape[1], int((rng + 25) / bin_m))
        if hi - lo < 50:
            break
        w = ndimage.uniform_filter(d[rows, lo:hi], (1, 15))
        a, b = np.unravel_index(np.argmax(w), w.shape)
        az, bn = rows[a], lo + b
        peak = d[rows, lo:hi].max()
        # Blob: cells within 20 dB of the strongest cell near the track point,
        # connected to it.
        sub = d[rows, max(lo, bn - 120):min(hi, bn + 120)]
        pa, pb = np.unravel_index(np.argmax(sub), sub.shape)
        mask = sub >= sub[pa, pb] - 20
        labels, _ = ndimage.label(mask, structure=np.ones((3, 3)))
        own = labels == labels[pa, pb]
        total = 10 * np.log10(np.sum(10 ** (sub[own] / 10)))
        points.append({"rotation": k, "time": t, "range_m": bn * bin_m,
                       "bearing_deg": az * 360.0 / n, "peak_db": float(peak),
                       "total_db": float(total), "cells": int(own.sum()),
                       "az_cells": int(own.any(axis=1).sum())})
        if w[a, b] > 3.0:
            last = (bn * bin_m, az * 360.0 / n)
    json.dump(points, open(os.path.join(OUT, "track.json"), "w"))
    r = np.array([p["range_m"] for p in points])
    pk = np.array([p["peak_db"] for p in points])
    print(f"{len(points)} rotations, range {r[0]:.0f} -> {r[-1]:.0f} m, "
          f"{points[-1]['time'] - points[0]['time']:.0f} s")
    for lo in range(900, 1200, 50):
        m = (r >= lo) & (r < lo + 50)
        if m.sum():
            print(f"  {lo}-{lo + 50} m: {m.sum():3d} rotations, peak median {np.median(pk[m]):5.1f} dB "
                  f"(10-90% {np.percentile(pk[m], 10):5.1f}..{np.percentile(pk[m], 90):5.1f}), "
                  f"az cells {np.median([p['az_cells'] for p, k in zip(points, m) if k]):.0f}")


if __name__ == "__main__":
    {"track": track}[sys.argv[1]]()
