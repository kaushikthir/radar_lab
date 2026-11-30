"""
radar_lab experiments: run radar_bench scenes and compare with the
MAS10 recordings.

    python3 tools/lab.py point      # A: point-target response vs real towers
    python3 tools/lab.py commando   # B: commando blob size vs range/heading
    python3 tools/lab.py rays       # C: ray-density convergence and cost

Results (tables, plots, raw .npy) go to results/<experiment>/.
"""

import json
import math
import os
import subprocess
import sys

import numpy as np

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(LAB, "build", "radar_bench")
COMMANDO = os.path.join(LAB, "assets", "models",
                        "commando", "meshes", "commando.dae")
RECORDINGS = os.path.join(LAB, "..", "coleraw_recordings")
WINDFARM = os.path.join(RECORDINGS, "open_sea", "Offshore windfarm dataset",
                        "Run1-backside-blade_2_20241018091310958_98E963.colraw")
# experiments/feature_ladder: each config adds one feature to the one before.
CONFIGS = ["1_baseline", "2_mas10_antenna", "3_measured_range_blur", "4_surf_scattering",
           "5_targeted_rays", "6_surf_diffuse"]
AZ_HALF = 6
RANGE_HALF = 40

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def facing(bearing_deg, aspect_deg):
    """Compass heading that shows the radar a given side of the boat:
    aspect 0 = bow towards the radar, 90 = broadside, 180 = stern-on."""
    return (bearing_deg + 180.0 + aspect_deg) % 360.0


def run(name, scene):
    """Write the scene, run the bench, return (power W array, meta)."""
    scene_dir = os.path.join(LAB, "results", "lab_runs", "scenes")
    os.makedirs(scene_dir, exist_ok=True)
    path = os.path.join(scene_dir, name + ".json")
    json.dump(scene, open(path, "w"), indent=2)
    out = os.path.join(LAB, "results", "archive", "runs", name)
    result = subprocess.run([BENCH, path, out], capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(result.stderr)
    meta = json.load(open(os.path.join(out, "meta.json")))
    return np.load(os.path.join(out, "power_000.npy")).astype(float), meta


def config_path(name):
    return os.path.join(LAB, "experiments", "feature_ladder", name + ".json")


def db(x):
    with np.errstate(divide="ignore"):
        return 10.0 * np.log10(x)


def peak_near(power, meta, range_m, bearing_deg, search_m=12.0, search_cells=6):
    n, bins = power.shape
    bin_m = meta["bin_m"]
    centre = int(round(bearing_deg / (360.0 / n))) % n
    rows = [(centre + d) % n for d in range(-search_cells, search_cells + 1)]
    lo = max(0, int((range_m - search_m) / bin_m))
    hi = min(bins, int((range_m + search_m) / bin_m) + 1)
    window = power[rows, lo:hi]
    if window.max() <= 0:
        return None
    r, b = np.unravel_index(np.argmax(window), window.shape)
    return rows[r], lo + b


def profiles(power, az, b):
    n = power.shape[0]
    peak = power[az, b]
    rows = [(az + d) % n for d in range(-AZ_HALF, AZ_HALF + 1)]
    az_profile = db(np.array([power[r, max(0, b - 1): b + 2].max() for r in rows]) / peak)
    range_profile = db(power[az, b - RANGE_HALF: b + RANGE_HALF + 1] / peak)
    return az_profile, range_profile


def blob(power, meta, az, b, drop_db=20.0):
    """Extent of the cells within drop_db of the peak, connected to it."""
    from scipy import ndimage

    n = power.shape[0]
    peak = power[az, b]
    mask = power >= peak * 10 ** (-drop_db / 10)
    labels, _ = ndimage.label(mask, structure=np.ones((3, 3)))
    own = labels == labels[az, b]
    rows = np.where(own.any(axis=1))[0]
    cols = np.where(own.any(axis=0))[0]
    # Azimuth span with wrap-around.
    rows_sorted = np.sort(rows)
    gaps = np.diff(np.r_[rows_sorted, rows_sorted[0] + n])
    az_cells = n - gaps.max() + 1 if len(rows) > 1 else 1
    return {
        "az_deg": az_cells * 360.0 / n,
        "range_m": (cols.max() - cols.min() + 1) * meta["bin_m"],
        "cells": int(own.sum()),
        "total_dbw": float(db(power[own].sum())),
    }


def widths(profile, centre, step):
    out = []
    for drop in (3.0, 10.0, 20.0):
        left = right = centre
        while left > 0 and profile[left - 1] >= -drop:
            left -= 1
        while right < len(profile) - 1 and profile[right + 1] >= -drop:
            right += 1
        out.append((right - left + 1) * step)
    return out


def fmt_profile(p, centre):
    return " ".join(f"{v:6.1f}" if np.isfinite(v) else "  -inf" for v in p[centre - 3: centre + 4])


# ------------------------------------------------------------------
# A: point-target response
# ------------------------------------------------------------------

def experiment_point():
    import colraw  # noqa: F401
    import point_response

    rng = np.random.default_rng(7)
    targets = []
    for i in range(40):
        targets.append({
            "cylinder": [3.0, 20.0],
            "range_m": float(rng.uniform(200, 900)),
            "bearing_deg": float(9.0 * i + rng.uniform(-0.45, 0.45)),
        })

    print("real MAS10 towers (windfarm) ...")
    real_az, real_rg, info = point_response.real_profiles([WINDFARM])
    real = (np.median(real_az, axis=0), np.median(real_rg, axis=0))
    print(f"  {len(info)} returns")

    rows = {"REAL MAS10": real}
    for name in CONFIGS:
        power, meta = run(f"point_{name}", {
            "config": config_path(name), "radar_height_m": 2.0, "rotations": 1,
            "targets": targets})
        az_list, rg_list = [], []
        for t in targets:
            found = peak_near(power, meta, t["range_m"], t["bearing_deg"])
            if found is None:
                continue
            a, r = profiles(power, *found)
            az_list.append(a)
            rg_list.append(r)
        rows[name] = (np.median(az_list, axis=0), np.median(rg_list, axis=0))
        print(f"  {name}: {len(az_list)}/{len(targets)} targets seen")

    lines = ["A. Point-target response, dB vs peak (median over targets)", "",
             "AZIMUTH  cells -3..+3 (0.9 deg)                 widths -3/-10/-20 dB [deg]"]
    for name, (a, _) in rows.items():
        w = widths(a, AZ_HALF, 0.9)
        lines.append(f"  {name:21s} {fmt_profile(a, AZ_HALF)}   {w[0]:4.1f} {w[1]:4.1f} {w[2]:4.1f}")
    lines += ["", "RANGE    bins -3..+3 (0.155 m)                 widths -3/-10/-20 dB [m]"]
    for name, (_, r) in rows.items():
        w = widths(r, RANGE_HALF, 0.1551)
        lines.append(f"  {name:21s} {fmt_profile(r, RANGE_HALF)}   {w[0]:4.2f} {w[1]:4.2f} {w[2]:4.2f}")
    report("point", lines)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    x_az = np.arange(-AZ_HALF, AZ_HALF + 1) * 0.9
    x_rg = np.arange(-RANGE_HALF, RANGE_HALF + 1) * 0.1551
    for name, (a, r) in rows.items():
        style = "k-o" if name.startswith("REAL") else "--"
        axes[0].plot(x_az, np.maximum(a, -60), style, label=name)
        axes[1].plot(x_rg, np.maximum(r, -60), style, label=name)
    axes[0].set(title="Azimuth response", xlabel="deg from peak", ylabel="dB vs peak", ylim=(-50, 3))
    axes[1].set(title="Range response", xlabel="m from peak", ylim=(-50, 3), xlim=(-4, 4))
    for ax in axes:
        ax.legend()
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(LAB, "results", "archive", "point", "point_response.png"), dpi=80)


# ------------------------------------------------------------------
# B: commando blob vs range and heading
# ------------------------------------------------------------------

def experiment_commando():
    ranges = [100, 200, 400, 600, 800]
    headings = [0, 45, 90]
    lines = ["B. Commando (8.0 x 3.1 x 3.7 m) blob, cells within 20 dB of the peak",
             "   heading 0 = bow towards the radar, 90 = broadside", "",
             "config                range  hdg   peak_dBW  az_span_deg  range_span_m  cells  total_dBW"]
    for name in CONFIGS:
        for heading in headings:
            targets = [{"mesh": COMMANDO, "range_m": r, "bearing_deg": 72.0 * i,
                        "heading_deg": facing(72.0 * i, heading)} for i, r in enumerate(ranges)]
            power, meta = run(f"commando_{name}_{heading}", {
                "config": config_path(name), "radar_height_m": 2.0, "rotations": 1,
                "targets": targets})
            for t in targets:
                found = peak_near(power, meta, t["range_m"], t["bearing_deg"], search_m=8)
                if found is None:
                    lines.append(f"{name:21s} {t['range_m']:5.0f}  {heading:3d}   not seen")
                    continue
                b = blob(power, meta, *found)
                lines.append(
                    f"{name:21s} {t['range_m']:5.0f}  {heading:3d}   {db(power[found]):8.1f}"
                    f"  {b['az_deg']:11.1f}  {b['range_m']:12.2f}  {b['cells']:5d}  {b['total_dbw']:9.1f}")
        lines.append("")
    report("commando", lines)


# ------------------------------------------------------------------
# C: ray density
# ------------------------------------------------------------------

def experiment_rays():
    grids = [(21, 21), (33, 41), (55, 81), (81, 121), (111, 161), (161, 241)]
    ranges = [100, 400, 800]
    variant = sys.argv[2] if len(sys.argv) > 2 else "3_measured_range_blur"
    base = json.load(open(config_path(variant)))
    lines = [f"C. Ray density ({variant}, +-2.7 x +-8 deg), commando at 45 deg heading",
             "   error vs the densest grid; time = one full rotation on 16 threads", "",
             "grid      rays/az  time_s   " + "  ".join(f"peak@{r}m  tot@{r}m" for r in ranges)]
    results = {}
    for nh, nv in grids:
        c = json.loads(json.dumps(base))
        c["name"] = f"rays_{variant}_{nh}x{nv}"
        c["numerical_sampling"]["horizontal_samples"] = nh
        c["numerical_sampling"]["vertical_samples"] = nv
        path = os.path.join(LAB, "results", "lab_runs", "configs")
        os.makedirs(path, exist_ok=True)
        cfg = os.path.join(path, f"rays_{variant}_{nh}x{nv}.json")
        json.dump(c, open(cfg, "w"), indent=2)
        targets = [{"mesh": COMMANDO, "range_m": r, "bearing_deg": 120.0 * i,
                    "heading_deg": facing(120.0 * i, 45.0)} for i, r in enumerate(ranges)]
        power, meta = run(f"rays_{variant}_{nh}x{nv}", {"config": cfg, "radar_height_m": 2.0,
                                              "rotations": 1, "targets": targets})
        values = []
        for t in targets:
            found = peak_near(power, meta, t["range_m"], t["bearing_deg"], search_m=8)
            if found is None:
                values.append((math.nan, math.nan))
                continue
            b = blob(power, meta, *found)
            values.append((db(power[found]), b["total_dbw"]))
        results[(nh, nv)] = (values, meta["timing"][0]["wall_ms"] / 1000.0)
    reference = results[grids[-1]][0]
    for (nh, nv), (values, seconds) in results.items():
        cells = "  ".join(f"{v[0] - ref[0]:+7.2f}  {v[1] - ref[1]:+7.2f}"
                          for v, ref in zip(values, reference))
        lines.append(f"{nh:3d}x{nv:<4d}  {nh * nv:7d}  {seconds:6.2f}   {cells}")
    report(f"rays_{variant}", lines)


# ------------------------------------------------------------------
# D: targeted sampling vs a dense grid, and the range law with EXT-SURF
# ------------------------------------------------------------------

def make_config(name, base="3_measured_range_blur", **changes):
    c = json.load(open(config_path(base)))
    c["name"] = name
    for key, value in changes.items():
        section, field = key.split("__")
        c[section][field] = value
    path = os.path.join(LAB, "results", "lab_runs", "configs", name + ".json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(c, open(path, "w"), indent=2)
    return path


def measure_targets(power, meta, targets):
    out = []
    for t in targets:
        found = peak_near(power, meta, t["range_m"], t["bearing_deg"], search_m=8)
        if found is None:
            out.append((math.nan, math.nan))
            continue
        b = blob(power, meta, *found)
        out.append((float(db(power[found])), b["total_dbw"]))
    return out


SURF = {"simulation_assumptions__scattering_model": "surf",
        "simulation_assumptions__surf_diffuse": 0.05,
        "simulation_assumptions__surf_specular": 1.0,
        "simulation_assumptions__surf_exponent": 32.0,
        "simulation_assumptions__surf_reflectance": 1.0}


def experiment_targeted():
    ranges = [100, 400, 800]
    targets = [{"mesh": COMMANDO, "range_m": r, "bearing_deg": 120.0 * i,
                "heading_deg": facing(120.0 * i, 45.0)} for i, r in enumerate(ranges)]
    lines = ["D1. Targeted sampling vs dense grid (161x241), commando at 45 deg heading",
             "    dB difference from the dense grid (peak / blob total)", "",
             "scattering    sampling            rays/rot   time_s   " +
             "  ".join(f"peak@{r}m  tot@{r}m" for r in ranges)]
    for scattering, extra in (("constant_rcs", {}), ("surf", SURF)):
        ref_cfg = make_config(f"ref_{scattering}", **extra,
                              numerical_sampling__horizontal_samples=161,
                              numerical_sampling__vertical_samples=241)
        ref_power, ref_meta = run(f"ref_{scattering}", {
            "config": ref_cfg, "radar_height_m": 2.0, "rotations": 1, "targets": targets})
        reference = measure_targets(ref_power, ref_meta, targets)
        cases = [("grid 55x81", {"numerical_sampling__mode": "grid"})]
        for spacing in (0.4, 0.2, 0.1, 0.05):
            cases.append((f"targeted {spacing} m", {"numerical_sampling__mode": "targeted",
                                                    "numerical_sampling__target_ray_spacing_m": spacing}))
        for label, changes in cases:
            name = f"tgt_{scattering}_{label.replace(' ', '_')}"
            cfg = make_config(name, **extra, **changes)
            power, meta = run(name, {"config": cfg, "radar_height_m": 2.0,
                                     "rotations": 1, "targets": targets})
            values = measure_targets(power, meta, targets)
            cells = "  ".join(f"{v[0] - r[0]:+7.2f}  {v[1] - r[1]:+7.2f}"
                              for v, r in zip(values, reference))
            timing = meta["timing"][0]
            lines.append(f"{scattering:12s}  {label:18s}  {timing['rays']:9d}  "
                         f"{timing['wall_ms'] / 1000:6.2f}   {cells}")
        lines.append(f"{scattering:12s}  {'dense grid (ref)':18s}  "
                     f"{ref_meta['timing'][0]['rays']:9d}  "
                     f"{ref_meta['timing'][0]['wall_ms'] / 1000:6.2f}   " +
                     "  ".join(f"{r[0]:7.1f}  {r[1]:7.1f}" for r in reference) + "   (absolute dBW)")
        lines.append("")

    # Range law: same commando at doubling ranges, targeted 0.1 m.
    lines += ["D2. Brightness vs range, targeted 0.1 m (a fixed-size target should lose",
              "    ~12 dB per doubling of range, R^-4)", "",
              "scattering    heading  " + "  ".join(f"{r:>6d}m" for r in (100, 200, 400, 800)) +
              "   dB per doubling (fit, blob total)"]
    law_ranges = [100, 200, 400, 800]
    for scattering, extra in (("constant_rcs", {}), ("surf", SURF)):
        cfg = make_config(f"law_{scattering}", **extra, numerical_sampling__mode="targeted",
                          numerical_sampling__target_ray_spacing_m=0.1)
        for heading in (0, 45, 90):
            t = [{"mesh": COMMANDO, "range_m": r, "bearing_deg": 90.0 * i,
                  "heading_deg": facing(90.0 * i, heading)} for i, r in enumerate(law_ranges)]
            power, meta = run(f"law_{scattering}_{heading}", {
                "config": cfg, "radar_height_m": 2.0, "rotations": 1, "targets": t})
            values = measure_targets(power, meta, t)
            totals = np.array([v[1] for v in values])
            slope = np.polyfit(np.log2(law_ranges), totals, 1)[0]
            lines.append(f"{scattering:12s}  {heading:7d}  " +
                         "  ".join(f"{v:7.1f}" for v in totals) + f"   {slope:+6.1f}")
    report("targeted", lines)


def report(experiment, lines):
    out = os.path.join(LAB, "results", experiment)
    os.makedirs(out, exist_ok=True)
    text = "\n".join(lines)
    open(os.path.join(out, "summary.txt"), "w").write(text + "\n")
    print(text)


if __name__ == "__main__":
    {"point": experiment_point, "commando": experiment_commando,
     "rays": experiment_rays, "targeted": experiment_targeted}[sys.argv[1]]()
