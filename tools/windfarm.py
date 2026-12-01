"""
Windfarm (Rampion, MAS10 at ~4 m) tower tracks from the recording.

    python3 tools/windfarm.py track

Each tower is followed from rotation to rotation (search window around
its last position). Per rotation: range, bearing, peak dB above the
range background, and the blob's summed power above background
(cells within 20 dB of the peak, connected to it). dB above background
cancels the radar's range-dependent receiver gain, since the thermal
noise itself does not depend on range.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import colraw  # noqa: E402
import common  # noqa: E402

WINDFARM = os.path.join(LAB, "..", "coleraw_recordings", "open_sea", "Offshore windfarm dataset",
                        "Run1-backside-blade_2_20241018091310958_98E963.colraw")
DB_PER_COUNT = 0.5

# Starting points (range m, bearing deg) from the first rotations.
STARTS = {"approached": (310.0, 2.7), "t542": (542.0, 239.4), "t514": (514.0, 145.8),
          "t874": (874.5, 301.5), "t794": (794.1, 81.0)}


def excess_linear(image, filled):
    counts = image.astype(float)
    background = np.median(counts[filled], axis=0)
    excess_db = (counts - background[None, :]) * DB_PER_COUNT
    excess_db[~filled] = -np.inf
    return excess_db


def track():
    tracks = {name: [] for name in STARTS}
    last = dict(STARTS)
    for rotation, (cfg, t, image, filled) in enumerate(colraw.rotations(WINDFARM)):
        n = cfg.azimuth_samples
        bin_m = cfg.bin_size_m
        excess = excess_linear(image, filled)
        for name, (rng, bearing) in list(last.items()):
            if rng is None:
                continue
            row0 = int(round(bearing / (360.0 / n)))
            rows = [(row0 + d) % n for d in range(-8, 9)]
            lo = max(int(5.0 / bin_m), int((rng - 12.0) / bin_m))
            hi = int((rng + 12.0) / bin_m)
            window = excess[rows, lo:hi]
            r, b = np.unravel_index(np.argmax(window), window.shape)
            peak = window[r, b]
            if peak < 20.0:
                continue
            az, bn = rows[r], lo + b
            mask = excess >= peak - 20.0
            labels, _ = ndimage.label(mask, structure=np.ones((3, 3)))
            own = labels == labels[az, bn]
            total = 10 * np.log10(np.sum(10 ** (excess[own] / 10)))
            az_rows = np.where(own.any(axis=1))[0]
            tracks[name].append({
                "rotation": rotation, "time": t, "range_m": bn * bin_m,
                "bearing_deg": az * 360.0 / n, "peak_db": float(peak),
                "total_db": float(total), "cells": int(own.sum()),
                "az_cells": int(len(az_rows)),
            })
            last[name] = (bn * bin_m, az * 360.0 / n)
    out = os.path.join(LAB, "results", "archive", "windfarm")
    os.makedirs(out, exist_ok=True)
    json.dump(tracks, open(os.path.join(out, "tracks.json"), "w"))
    for name, points in tracks.items():
        if not points:
            print(name, "lost")
            continue
        r = np.array([p["range_m"] for p in points])
        print(f"{name:10s} {len(points):4d} rotations, range {r.max():6.1f} -> {r.min():6.1f} m")


NOISE_W = 5.2e-19  # MAS10 thermal noise per bin, fitted to the datasheet SNR
RANGES = [16, 23, 32, 45, 64, 90, 128, 180, 256, 362, 512, 724, 900]
# Tower model: transition piece 5 m wide to 20 m, tower 4 m wide to 84 m
# (typical V112 monopile figures; Rampion's are not published).
TOWER = [{"cylinder": [2.5, 20.0], "z_m": 0.0}, {"cylinder": [2.0, 64.0], "z_m": 20.0}]

# Sim base: MAS10 antenna, measured PSF, constant 10 m^2 RCS, 55x81 grid.
SIM_BASE = {
    "sensor": {"carrier_frequency_hz": 76500000000.0, "max_range_m": 1000.0,
               "range_bin_size_m": 0.155, "azimuth_count": 400, "rotation_rate_hz": 2.0},
    "antenna": {"model": "mas10_estimated", "horizontal_beamwidth_deg": 1.8,
                "vertical_beamwidth_deg": 16.0},
    "simulation_assumptions": {"transmit_power_w": 0.00038, "boresight_gain_linear": 1047.0,
                               "scattering_model": "constant_rcs", "constant_rcs_m2": 10.0},
    "numerical_sampling": {"horizontal_half_span_deg": 2.7, "vertical_half_span_deg": 8.0,
                           "horizontal_samples": 55, "vertical_samples": 81},
    "measurement": {"psf": "mas10_measured"},
    "noise": {"model": "none"},
    "clutter": {"model": "none"},
    "intensity_mapping": {"db_per_count": 0.5, "db_offset": -192.0},
}
SURF = {"simulation_assumptions__scattering_model": "surf",
        "simulation_assumptions__surf_diffuse": 0.05,
        "simulation_assumptions__surf_specular": 1.0,
        "simulation_assumptions__surf_exponent": 32.0,
        "simulation_assumptions__surf_reflectance": 1.0}


def real_curve():
    tracks = json.load(open(os.path.join(LAB, "results", "archive", "windfarm", "tracks.json")))
    points = np.array([(p["range_m"], p["total_db"], p["peak_db"])
                       for ps in tracks.values() for p in ps])
    curve = []
    for r in RANGES:
        m = (points[:, 0] > r / 1.2) & (points[:, 0] < r * 1.2)
        if m.sum() >= 3:
            # dB above the median background -> W: median of exponential
            # noise power is ln2 * mean.
            curve.append((r, np.median(points[m, 1]) + 10 * np.log10(np.log(2) * NOISE_W),
                          np.median(points[m, 2]) + 10 * np.log10(np.log(2) * NOISE_W)))
    return np.array(curve)


def sim_curve(name, changes):
    cfg = common.make_config(name, SIM_BASE, **changes)
    targets = []
    for i, r in enumerate(RANGES):
        for part in TOWER:
            t = dict(part)
            t.update(range_m=float(r), bearing_deg=27.0 * i)
            targets.append(t)
    power, meta = common.run(name, {"config": cfg, "radar_height_m": 4.0, "rotations": 1,
                                    "targets": targets})
    curve = []
    for i, r in enumerate(RANGES):
        found = common.peak_near(power, meta, r - 2.5, 27.0 * i, search_m=6)
        if found is None:
            curve.append((r, np.nan, np.nan))
            continue
        b = common.blob(power, meta, *found)
        curve.append((r, b["total_dbw"], float(common.db(power[found]))))
    return np.array(curve), meta


def compare():
    real = real_curve()
    cases = {
        "V0 constant RCS": {"numerical_sampling__mode": "targeted"},
        "EXT-SURF n32 A0.05": dict(SURF, numerical_sampling__mode="targeted"),
        "EXT-SURF n8 A0.05": dict(SURF, numerical_sampling__mode="targeted",
                                  simulation_assumptions__surf_exponent=8.0),
        "EXT-SURF n2 A0": dict(SURF, numerical_sampling__mode="targeted",
                               simulation_assumptions__surf_exponent=2.0,
                               simulation_assumptions__surf_diffuse=0.0),
    }
    lines = ["E. Windfarm tower: blob total power [dBW] vs range, radar 4 m",
             "   real = dB above background + ln2 * 5.2e-19 W (MAS10 noise fitted to the datasheet SNR)",
             "", "range_m   real   " + "  ".join(f"{k:>18s}" for k in cases)]
    sims = {k: sim_curve("wf_" + k.replace(" ", "_"), v)[0] for k, v in cases.items()}
    real_map = {int(r): v for r, v, _ in real}
    for i, r in enumerate(RANGES):
        rv = real_map.get(r, np.nan)
        lines.append(f"{r:7d}  {rv:6.1f}   " + "  ".join(
            f"{sims[k][i, 1]:8.1f} ({sims[k][i, 1] - rv:+5.1f})" for k in cases))
    lines.append("")
    def slope(curve, lo=40, hi=950):
        m = (curve[:, 0] > lo) & (curve[:, 0] < hi) & np.isfinite(curve[:, 1])
        return np.polyfit(np.log2(curve[m, 0]), curve[m, 1], 1)[0]
    lines.append(f"dB per doubling 40-900 m: real {slope(real):+.1f}, " +
                 ", ".join(f"{k} {slope(sims[k]):+.1f}" for k in cases))
    common.report("windfarm", lines)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(real[:, 0], real[:, 1], "ko-", lw=2, label="real MAS10 towers")
    for k, c in sims.items():
        ax.plot(c[:, 0], c[:, 1], "--o", label=k)
    ax.set_xscale("log")
    ax.set(xlabel="range [m]", ylabel="blob total power [dBW]", title="Windfarm tower brightness vs range")
    ax.grid(alpha=0.3, which="both")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(LAB, "results", "archive", "windfarm", "brightness_vs_range.png"), dpi=80)


if __name__ == "__main__":
    {"track": track, "compare": compare}[sys.argv[1]]()
