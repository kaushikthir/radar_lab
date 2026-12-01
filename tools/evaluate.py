"""
Accuracy of effect combinations against the real MAS10 recordings,
following the user's module plan (M2 base, M2.1 target, M2.2 path,
M2.3 image).

    python3 tools/evaluate.py

Every combination runs the same two lab scenes:
  windfarm  towers (5 m to 20 m + 4 m to 84 m) at 16-900 m, radar 4 m
  fog ship  commando x3.5 (~28 m stand-in) seen from astern / quarter at
            the real ship's range, radar 1.5 m
and is scored on (real values MEASURED from the recordings, see notes):
  tower level   RMS error of blob total power vs range, 45-900 m [dB]
  tower slope   dB per range doubling, 45-900 m (real -5.8)
  fog ship      peak dB above background, sim minus real median
  range width   -10 dB width of the tower response (real 1.24 m)
  azimuth +-1   level one azimuth cell off the peak (real -6.5 dB)
  runtime       wall time of one windfarm rotation [ms]
Absolute levels rest on the noise power 5.2e-19 W, fitted to Navtech's
SNR figures (an estimate): real "dB above background" is converted to
watts with it, exactly as tools/windfarm.py does.

Output: results/effect_combinations_vs_real_mas10/ (PNG charts, metrics.json, summary.md).
"""

import copy
import json
import math
import os
import re
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402
import windfarm as wf  # noqa: E402

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(LAB, "build", "radar_bench")
BASE = os.path.join(LAB, "fmcw_radar", "configs", "radar.json")
OUT = os.path.join(LAB, "results", "effect_combinations_vs_real_mas10")
ASPECT_TABLE = os.path.join(LAB, "results", "extensions_switch_ppis",
                            "commando_aspect_rcs_300m.json")

NOISE_W = wf.NOISE_W
BG_DB = 10 * math.log10(math.log(2) * NOISE_W)  # median background [dBW]
SHIP_SCALE = 3.5
REAL_RANGE_W10 = 1.24   # measured, windfarm towers
REAL_AZ1_DB = -6.5      # measured, windfarm towers (-6 / -7 either side)
REAL_SLOPE = -5.8       # measured, windfarm towers 40-900 m

# Validated categorical order (dataviz reference palette, light mode).
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300",
          "#6250d6", "#e34948"]
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"


def load_jsonc(path):
    return json.loads(re.sub(r"//[^\n]*", "", open(path).read()))


def with_changes(base, changes):
    c = copy.deepcopy(base)
    for key, value in changes.items():
        section, field = key.split(".")
        c[section][field] = value
    return c


# (label, module, changes to the src radar.json, noisy)
V0 = {"antenna.model": "constant", "numerical_sampling.horizontal_half_span_deg": 0.9,
      "simulation_assumptions.scattering_model": "constant_rcs", "measurement.psf": "none"}
ANT = {"simulation_assumptions.scattering_model": "constant_rcs", "measurement.psf": "none"}
ANT_PSF = {"simulation_assumptions.scattering_model": "constant_rcs"}
COMBOS = [
    ("V0 base", "M2", V0, False),
    ("+ MAS10 antenna", "M2.1", ANT, False),
    ("+ measured PSF", "M2.3", ANT_PSF, False),
    ("+ surface response (src today)", "M2.1", {}, False),
    ("aspect RCS instead of surface", "M2.1",
     {"simulation_assumptions.scattering_model": "aspect_rcs"}, False),
    ("src + multipath, rough sea", "M2.2",
     {"multipath.enabled": True, "multipath.sea_mirror": True,
      "multipath.sea_rms_height_m": 0.1}, False),
    ("src + multipath, calm sea", "M2.2",
     {"multipath.enabled": True, "multipath.sea_mirror": True,
      "multipath.sea_rms_height_m": 0.0}, False),
    ("src + weather (clear air)", "M2.2", {"weather.enabled": True}, False),
    ("src + phase + coherent", "M2.2", {"measurement.model": "fmcw_hann_coherent",
                                         "measurement.psf": "hann"}, False),
    ("src + receiver noise", "M2.3", {"noise.model": "thermal"}, True),
    ("src + noise + sea clutter", "M2.3", {"noise.model": "thermal",
                                           "clutter.model": "sea_git",
                                           "clutter.sea_state": 2}, True),
]


def run_bench(name, config, targets, height):
    d = os.path.join(OUT, "runs", name)
    os.makedirs(d, exist_ok=True)
    cfg_path = os.path.join(d, "radar.json")
    json.dump(config, open(cfg_path, "w"), indent=1)
    scene = {"config": cfg_path, "radar_height_m": height, "rotations": 1, "targets": targets}
    scene_path = os.path.join(d, "scene.json")
    json.dump(scene, open(scene_path, "w"), indent=1)
    r = subprocess.run([BENCH, scene_path, d], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(name + ": " + r.stderr[-1500:])
    return (np.load(os.path.join(d, "power_000.npy")).astype(float),
            np.load(os.path.join(d, "counts_000.npy")),
            json.load(open(os.path.join(d, "meta.json"))))


def tower_targets(ranges):
    out = []
    for i, r in enumerate(ranges):
        for part in wf.TOWER:
            t = dict(part, name="tower", range_m=float(r), bearing_deg=27.0 * i)
            out.append(t)
    return out


def ship_targets(range_m):
    s = SHIP_SCALE
    return [{"mesh": common.COMMANDO, "scale": [s, s, s], "name": "ship", "range_m": range_m,
             "bearing_deg": b, "heading_deg": common.facing(b, aspect)}
            for b, aspect in ((0.0, 180.0), (120.0, 150.0))]


def measure(power, counts, meta, range_m, bearing_deg, noisy, search_m=6.0):
    """(peak, total) in dB above the median background, as for the real
    recording: noise-free runs use the fitted background level."""
    if noisy:
        ex = wf.excess_linear(counts, np.ones(counts.shape[0], bool))
        lin = 10 ** (ex / 10)
        found = common.peak_near(lin, meta, range_m, bearing_deg, search_m=search_m)
        if found is None:
            return math.nan, math.nan
        from scipy import ndimage
        peak = ex[found]
        # Only near the target, like the real tracker's search window;
        # otherwise a weak target's 20 dB region runs through the noise.
        n = ex.shape[0]
        near = np.zeros(ex.shape, bool)
        rows = [(found[0] + d) % n for d in range(-8, 9)]
        b0 = max(0, found[1] - int(15 / meta["bin_m"]))
        b1 = found[1] + int(15 / meta["bin_m"]) + 1
        near[np.ix_(rows, np.arange(b0, min(b1, ex.shape[1])))] = True
        mask = (ex >= peak - 20.0) & near
        labels, _ = ndimage.label(mask, structure=np.ones((3, 3)))
        own = labels == labels[found]
        return float(peak), float(10 * np.log10(np.sum(lin[own])))
    found = common.peak_near(power, meta, range_m, bearing_deg, search_m=search_m)
    if found is None:
        return math.nan, math.nan
    b = common.blob(power, meta, *found)
    return float(common.db(power[found])) - BG_DB, b["total_dbw"] - BG_DB


def point_shape(power, meta, range_m, bearing_deg):
    found = common.peak_near(power, meta, range_m, bearing_deg, search_m=6)
    az_p, rg_p = common.profiles(power, *found)
    w3, w10, w20 = common.widths(rg_p, common.RANGE_HALF, meta["bin_m"])
    az1 = 0.5 * (az_p[common.AZ_HALF - 1] + az_p[common.AZ_HALF + 1])
    return w10, float(az1)


def aspect_tables(base):
    """sigma for aspect_rcs: towers from SURF at 362 m (one value, a
    cylinder looks the same from every side); ship = commando table
    (SURF, 300 m) scaled by area, x3.5^2."""
    flat = with_changes(base, {"simulation_assumptions.scattering_model": "aspect_rcs"})
    flat["aspect_rcs"]["default"] = [[0, 1.0], [180, 1.0]]
    surf_p, _, meta = run_bench("cal_tower_surf", base, tower_targets([362]), 4.0)
    unit_p, _, _ = run_bench("cal_tower_unit", flat, tower_targets([362]), 4.0)
    sigma_tower = surf_p.sum() / unit_p.sum()  # per tower part
    ship = [[a, s * SHIP_SCALE ** 2] for a, s in json.load(open(ASPECT_TABLE))]
    return {"tower": [[0, sigma_tower], [180, sigma_tower]], "ship": ship}, sigma_tower


def slope(ranges, levels):
    m = np.isfinite(levels)
    return float(np.polyfit(np.log2(ranges[m]), levels[m], 1)[0])


def main():
    os.makedirs(OUT, exist_ok=True)
    base = load_jsonc(BASE)

    real = wf.real_curve()                      # range, total dBW, peak dBW
    keep = real[:, 0] >= 45
    real_r, real_total = real[keep, 0], real[keep, 1]
    fog = json.load(open(os.path.join(LAB, "results", "archive", "fog", "track.json")))
    fog_in = [p for p in fog if p["range_m"] < 990]
    fog_peak = float(np.median([p["peak_db"] for p in fog_in]))
    fog_p10, fog_p90 = np.percentile([p["peak_db"] for p in fog_in], [10, 90])
    fog_range = float(np.median([p["range_m"] for p in fog_in]))

    tables, sigma_tower = aspect_tables(base)
    ranges = np.array(wf.RANGES, float)
    results = []
    for label, module, changes, noisy in COMBOS:
        cfg = with_changes(base, changes)
        cfg["aspect_rcs"]["models"] = tables
        tag = re.sub(r"[^a-z0-9]+", "_", label.lower()).strip("_")
        p, c, meta = run_bench("wf_" + tag, cfg, tower_targets(ranges), 4.0)
        totals = np.array([measure(p, c, meta, r - 2.5, 27.0 * i, noisy)[1]
                           for i, r in enumerate(ranges)]) + BG_DB
        sim_at_real = np.interp(np.log(real_r), np.log(ranges), totals)
        err = sim_at_real - real_total
        shape = (math.nan, math.nan) if noisy else point_shape(p, meta, 256 - 2.5, 27.0 * 8)
        sp, sc, smeta = run_bench("fog_" + tag, cfg, ship_targets(fog_range), 1.5)
        ship = [measure(sp, sc, smeta, fog_range, t["bearing_deg"], noisy, search_m=20)[0]
                for t in ship_targets(fog_range)]
        results.append({
            "label": label, "module": module, "noisy": noisy,
            "tower_total_dbw": totals.tolist(),
            "tower_rms_db": float(np.sqrt(np.nanmean(err ** 2))),
            "tower_bias_db": float(np.nanmean(err)),
            "tower_slope": slope(ranges[ranges >= 45], totals[ranges >= 45]),
            "ship_peak_db": float(np.nanmean(ship)),
            "range_w10_m": shape[0], "az1_db": shape[1],
            "runtime_ms": float(meta["timing"][0]["wall_ms"]),
        })
        print(f"{label:34s} rms {results[-1]['tower_rms_db']:5.1f} dB  slope "
              f"{results[-1]['tower_slope']:+5.1f}  ship {results[-1]['ship_peak_db']:5.1f} dB  "
              f"w10 {shape[0]:.2f} m  az1 {shape[1]:+.1f} dB  {results[-1]['runtime_ms']:.0f} ms")

    reference = {"real_ranges_m": real_r.tolist(), "real_total_dbw": real_total.tolist(),
                 "real_slope": slope(real_r, real_total), "fog_peak_db": fog_peak,
                 "fog_p10": float(fog_p10), "fog_p90": float(fog_p90), "fog_range_m": fog_range,
                 "fog_points": len(fog_in), "sigma_tower_part_m2": sigma_tower,
                 "ranges_m": ranges.tolist()}
    json.dump({"reference": reference, "results": results},
              open(os.path.join(OUT, "metrics.json"), "w"), indent=1)
    charts(reference, results)


def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def charts(ref, results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK2,
                         "figure.facecolor": SURFACE})

    # 1. Tower brightness vs range: real + the M2 -> M2.1/M2.3 ladder.
    ladder = [r for r in results if r["label"] in (
        "V0 base", "+ MAS10 antenna", "+ measured PSF", "+ surface response (src today)",
        "aspect RCS instead of surface", "src + multipath, calm sea")]
    fig, ax = plt.subplots(figsize=(9, 5.2))
    style(ax)
    ax.plot(ref["real_ranges_m"], ref["real_total_dbw"], "-o", color=INK, lw=2.5, ms=6,
            label="real MAS10 towers (measured)", zorder=5)
    for k, r in enumerate(ladder):
        note = "  (same total as antenna: PSF only spreads it)" if r["label"] == "+ measured PSF" else ""
        ax.plot(ref["ranges_m"], r["tower_total_dbw"], "--o" if note else "-o", color=SERIES[k],
                lw=2, ms=4, label=f"{r['module']}  {r['label']}{note}")
    ax.set_xscale("log")
    ax.set_xticks([16, 32, 64, 128, 256, 512, 900])
    ax.set_xticklabels(["16", "32", "64", "128", "256", "512", "900"])
    ax.axvspan(10, 45, color=GRID, alpha=0.5, lw=0)
    ax.text(21, ax.get_ylim()[0] + 2, "not scored\n(< 45 m)", color=INK2, fontsize=8, ha="center")
    ax.set(xlabel="range [m]", ylabel="tower echo, total power [dBW]", xlim=(14, 1000))
    ax.set_title("Windfarm tower brightness vs range: real vs each model step", loc="left")
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "tower_brightness_vs_range.png"), dpi=110)
    plt.close(fig)

    # 2. Scorecard: errors per combination and metric (absolute error shades).
    cols = [("tower level\nRMS error [dB]", lambda r: r["tower_rms_db"], 0.0, "{:.1f}"),
            ("tower slope\n[dB/doubling]", lambda r: r["tower_slope"], ref["real_slope"], "{:+.1f}"),
            ("fog ship peak\nabove bg [dB]", lambda r: r["ship_peak_db"], ref["fog_peak_db"], "{:.1f}"),
            ("range width\n-10 dB [m]", lambda r: r["range_w10_m"], REAL_RANGE_W10, "{:.2f}"),
            ("azimuth level\n+-1 cell [dB]", lambda r: r["az1_db"], REAL_AZ1_DB, "{:+.1f}")]
    n, m = len(results), len(cols)
    err = np.full((n, m), np.nan)
    for i, r in enumerate(results):
        for j, (_, f, real, _) in enumerate(cols):
            v = f(r)
            err[i, j] = abs(v - real) if np.isfinite(v) else np.nan
    scale = np.nanmax(err, axis=0)
    shade = err / np.where(scale > 0, scale, 1)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("seq", ["#fcfcfb", "#86b6ef", "#1c5cab"])
    fig, ax = plt.subplots(figsize=(10.5, 0.42 * n + 1.8))
    ax.imshow(np.nan_to_num(shade, nan=0), cmap=cmap, vmin=0, vmax=1.15, aspect="auto")
    for i, r in enumerate(results):
        for j, (_, f, real, fmt) in enumerate(cols):
            v = f(r)
            txt = fmt.format(v) if np.isfinite(v) else "n/a"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.5,
                    color="#ffffff" if np.isfinite(shade[i, j]) and shade[i, j] > 0.6 else INK)
    ax.set_xticks(range(m))
    ax.set_xticklabels([f"{c[0]}\nreal {c[3].format(c[2]) if c[2] else '0'}" for c in cols],
                       fontsize=8)
    ax.xaxis.tick_top()
    ax.set_yticks(range(n))
    ax.set_yticklabels([f"{r['module']:5s} {r['label']}" for r in results], fontsize=8.5,
                       family="monospace")
    ax.set_xticks(np.arange(-0.5, m), minor=True)
    ax.set_yticks(np.arange(-0.5, n), minor=True)
    ax.grid(which="minor", color=SURFACE, lw=2)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Accuracy scorecard: darker = further from the real MAS10 (per column)",
                 loc="left", pad=48, fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "scorecard.png"), dpi=110)
    plt.close(fig)

    # 3. Fog ship level per combination vs the real spread.
    fig, ax = plt.subplots(figsize=(8, 0.38 * n + 1.4))
    style(ax)
    y = np.arange(n)[::-1]
    ax.axvspan(ref["fog_p10"], ref["fog_p90"], color="#cde2fb", lw=0,
               label=f"real, 10-90 % of {ref['fog_points']} rotations")
    ax.axvline(ref["fog_peak_db"], color=INK, lw=2, label=f"real median {ref['fog_peak_db']:.1f} dB")
    ax.plot([r["ship_peak_db"] for r in results], y, "o", color=SERIES[0], ms=8,
            label="sim (28 m commando stand-in)")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['module']} {r['label']}" for r in results], fontsize=8)
    ax.set_xlabel("support ship, peak dB above background at ~%.0f m" % ref["fog_range_m"])
    ax.set_title("Fog recording: support ship brightness", loc="left")
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fog_ship.png"), dpi=110)
    plt.close(fig)

    # 4. Runtime per combination.
    fig, ax = plt.subplots(figsize=(8, 0.38 * n + 1.2))
    style(ax)
    ax.barh(y, [r["runtime_ms"] for r in results], color=SERIES[0], height=0.6)
    for yi, r in zip(y, results):
        ax.text(r["runtime_ms"], yi, f"  {r['runtime_ms']:.0f}", va="center", fontsize=8, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['module']} {r['label']}" for r in results], fontsize=8)
    ax.set_xlabel("wall time per rotation, windfarm scene (13 towers) [ms]")
    ax.set_title("Cost per rotation (one radar, lab bench)", loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "runtime.png"), dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()
