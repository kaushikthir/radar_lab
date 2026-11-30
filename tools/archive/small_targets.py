"""
Follow small compact objects (kayaks, paddleboards, buoys, small boats)
through a recording and measure how their brightness changes with range.

    python3 tools/small_targets.py            # all recordings below
    python3 tools/small_targets.py kayak_pb

Per rotation: cells more than DETECT_DB above the background are grouped;
groups that are small (not a riverbank or harbour wall) become detections.
Detections are linked from rotation to rotation by nearest neighbour in
the radar picture. For each track that spans at least a factor of 2 in
range, the peak brightness is fitted against log2(range): the slope is
dB per doubling of range. Physics for a fixed small target: about -12.

Output: results/archive/small_targets/<name>_tracks.json, summary.txt, plots.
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
REC = os.path.join(LAB, "..", "coleraw_recordings")
OUT = os.path.join(LAB, "results", "archive", "small_targets")
FILES = {
    "kayak_pb": "kayaks, paddleboards and swimmers/Approaching a Kayaker (LHS) and Paddleboarder (RHS)/"
                "KayakLPBR-run3_1_20221114151107005_E2FEBC.colraw",
    "kayak": "kayaks, paddleboards and swimmers/Approaching Kayak on left of Vessel/"
             "1962-2x4-1-44-kayak1_1_20221114155848008_1E534A.colraw",
    "buoy": "inland_waterways/Vessel looping a Buoy far from any other detectable objects/"
            "Radar_1_20220727074809056_C90E68.colraw",
    "moored": "inland_waterways/passing small_moored_boats_in_water/ConvertedFromCPR_1_20240822104526009_CBED38.colraw",
}
DETECT_DB = 15.0
MAX_EXTENT_M = 12.0     # bigger than this in x or y: a bank or wall, not a small object
MIN_RANGE_M = 8.0       # own boat and its wake
GATE_M = 4.0            # max movement between rotations (4 Hz)
MAX_MISSES = 8


def detections(d, bin_m):
    n, bins = d.shape
    mask = np.nan_to_num(d, nan=-99) > DETECT_DB
    mask[:, : int(MIN_RANGE_M / bin_m)] = False
    labels, count = ndimage.label(mask, structure=np.ones((3, 3)))
    if count == 0:
        return []
    out = []
    for i, sl in enumerate(ndimage.find_objects(labels), start=1):
        rows = np.arange(sl[0].start, sl[0].stop)
        cols = np.arange(sl[1].start, sl[1].stop)
        own = labels[sl] == i
        r_mid = (cols.mean() + 0.5) * bin_m
        depth = len(cols) * bin_m
        width = len(rows) * np.radians(360.0 / n) * r_mid
        if depth > MAX_EXTENT_M or width > MAX_EXTENT_M or own.sum() < 3:
            continue
        vals = np.where(own, d[sl], -np.inf)
        a, b = np.unravel_index(np.argmax(vals), vals.shape)
        az, bn = rows[a], cols[b]
        rng = (bn + 0.5) * bin_m
        brg = (az + 0.5) * 360.0 / n
        x, y = P.polar_xy(rng, brg)
        total = 10 * np.log10(np.sum(10 ** (d[sl][own] / 10)))
        out.append({"x": x, "y": y, "range_m": rng, "bearing_deg": brg,
                    "peak_db": float(vals[a, b]), "total_db": float(total),
                    "cells": int(own.sum()), "az_cells": int(own.any(axis=1).sum()),
                    "depth_m": depth})
    return out


def track(name):
    path = os.path.join(REC, FILES[name])
    live, done = [], []
    k = 0
    for k, (cfg, t, image, filled) in enumerate(colraw.rotations(path)):
        found = detections(P.real_db(image, filled), cfg.bin_size_m)
        used = set()
        for tr in sorted(live, key=lambda q: -len(q["points"])):
            last = tr["points"][-1]
            best, dist = None, GATE_M * (1 + tr["misses"])
            for j, f in enumerate(found):
                if j in used:
                    continue
                dd = np.hypot(f["x"] - last["x"], f["y"] - last["y"])
                if dd < dist:
                    best, dist = j, dd
            if best is None:
                tr["misses"] += 1
            else:
                used.add(best)
                tr["misses"] = 0
                tr["points"].append(dict(found[best], rotation=k))
        for j, f in enumerate(found):
            if j not in used:
                live.append({"misses": 0, "points": [dict(f, rotation=k)]})
        done += [tr for tr in live if tr["misses"] > MAX_MISSES]
        live = [tr for tr in live if tr["misses"] <= MAX_MISSES]
    done += live
    tracks = [tr["points"] for tr in done if len(tr["points"]) >= 40]
    os.makedirs(OUT, exist_ok=True)
    json.dump(tracks, open(os.path.join(OUT, f"{name}_tracks.json"), "w"))
    return tracks, k + 1


def fit(points, key="peak_db"):
    r = np.array([p["range_m"] for p in points])
    v = np.array([p[key] for p in points])
    slope, offset = np.polyfit(np.log2(r), v, 1)
    return slope, offset, r.min(), r.max()


def summarise(names):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lines = ["Small objects followed through the 2022 recordings (flat background)",
             f"detect > {DETECT_DB:.0f} dB above background, size < {MAX_EXTENT_M:.0f} m; "
             "tracks seen for >= 40 rotations and over >= 2x in range", "",
             "recording  track  rotations  range_m          peak_dB med  dB/doubling (peak)  (total)"]
    fig, ax = plt.subplots(figsize=(9, 6))
    slopes = []
    for name in names:
        tracks, rotations = track(name)
        lines.append(f"{name}: {rotations} rotations, {len(tracks)} tracks of 40+ rotations")
        for i, pts in enumerate(tracks):
            s, o, lo, hi = fit(pts)
            if hi / lo < 2.0:
                continue
            st, _, _, _ = fit(pts, "total_db")
            slopes.append((name, i, s, st, lo, hi, len(pts)))
            lines.append(f"{name:9s}  {i:5d}  {len(pts):9d}  {lo:6.1f} -> {hi:6.1f}  "
                         f"{np.median([p['peak_db'] for p in pts]):11.1f}  {s:+18.1f}  {st:+7.1f}")
            r = np.array([p["range_m"] for p in pts])
            v = np.array([p["peak_db"] for p in pts])
            line, = ax.plot(r, v, ".", ms=2, alpha=0.4)
            rr = np.array([lo, hi])
            ax.plot(rr, s * np.log2(rr) + o, "-", color=line.get_color(), lw=2,
                    label=f"{name} #{i}: {s:+.1f} dB/doubling")
    if slopes:
        med = np.median([q[2] for q in slopes])
        lines += ["", f"median slope over {len(slopes)} tracks: {med:+.1f} dB per doubling "
                      "(physics for a fixed small target: -12; real windfarm towers: -6)"]
    rr = np.array([10, 300])
    ax.plot(rr, -12 * np.log2(rr / 10) + 50, "k--", lw=1.5, label="physics: -12 dB/doubling")
    ax.set_xscale("log")
    ax.set(xlabel="range [m]", ylabel="peak, dB above background",
           title="Small objects in the 2022 recordings: brightness vs range")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "brightness_vs_range.png"), dpi=80)
    text = "\n".join(lines)
    open(os.path.join(OUT, "summary.txt"), "w").write(text + "\n")
    print(text)


if __name__ == "__main__":
    summarise(sys.argv[1:] or list(FILES))
