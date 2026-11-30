"""Simulated vs real MAS10: the same measurement on the Navtech recordings and on library output.

    python3 results/sim_vs_real_mas10/analyse.py [near_range] [beam] [background] [clutter]

Real: ~/lotusim_ws/coleraw_recordings (8-bit counts, 0.5 dB per count; "excess" = dB above the
per-range median over the received spokes of that rotation, i.e. above the background).
Sim: library output (power_000.npy) from existing runs, plus one tower run made here with the
MAS10 M2.1 settings of the coast switch test (measured antenna table, measured range blur, SURF).
Outputs: figures *.jpg and numbers.json in this folder.
"""
import json, math, os, subprocess, sys
import numpy as np
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); LAB = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(LAB, "tools"))
import colraw  # noqa: E402
REC = os.path.expanduser("~/lotusim_ws/coleraw_recordings")
BERTHING = f"{REC}/Berthing/Berthing manoeuvres next to a Jetty/Radar_1_20220727062221449_96FCCC.colraw"
WINDFARM = f"{REC}/open_sea/Offshore windfarm dataset/Run1-backside-blade_2_20241018091310958_98E963.colraw"
FOG = [os.path.join(d, f) for d, _, fs in os.walk(f"{REC}/open_sea/Fog") for f in fs if f.endswith(".colraw")][0]
CANAL = os.path.join(LAB, "results", "canal", "v3_tests_capture", "runs")
SWITCH = os.path.join(LAB, "results", "coast_scene", "mas10", "switch_test", "runs")
NOISE_W = 5.2e-19
BG, FG, MU = "#0d1117", "#e6edf3", "#9198a1"
NUM = os.path.join(HERE, "numbers.json")
numbers = json.load(open(NUM)) if os.path.exists(NUM) else {}


def excess_db(img, filled):
    db = img.astype(float) * 0.5
    bg = np.median(db[filled], axis=0)
    return db - bg[None, :], bg


def style(ax, title):
    ax.set_facecolor(BG); ax.set_title(title, color=FG, loc="left", fontsize=10.5)
    ax.tick_params(colors=MU)
    for s in ax.spines.values():
        s.set_color("#30363d")


def ppi(ax, val, bm, half, vmin, vmax, valid=None):
    x = np.linspace(-half, half, 600); X, Y = np.meshgrid(x, -x)
    az = ((np.degrees(np.arctan2(X, Y)) % 360) / 360 * val.shape[0]).astype(int) % val.shape[0]
    b = np.minimum((np.hypot(X, Y) / bm).astype(int), val.shape[1] - 1)
    v = val[az, b] if valid is None else np.where(valid[az], val[az, b], np.nan)
    ax.imshow(v, extent=[-half, half, -half, half], cmap="inferno", vmin=vmin, vmax=vmax)
    ax.plot(0, 0, "^", color="#39d0ff", ms=6); ax.set_xticks([]); ax.set_yticks([])


# ------------------------------------------------------------------ A. near range: rings?
def coherence(lit, filled, bm, r0, r1):
    """Per range cell, the fraction of received spokes that are lit. Rings = the same range lit on all spokes."""
    f = lit[filled].mean(0); r = (np.arange(len(f)) + 0.5) * bm
    k = (r >= r0) & (r < r1)
    return r[k], f[k]


def near_range():
    frames, maxcoh = {}, []
    for i, (cfg, t, img, filled) in enumerate(colraw.rotations(BERTHING)):
        if i % 10:
            continue
        ex, _ = excess_db(img, filled)
        r, f = coherence(ex > 6.0, filled, cfg.bin_size_m, 15, 80)
        maxcoh.append(float(f.max()))
        if i in (400, 600):
            frames[i] = (ex, filled, cfg.bin_size_m)
    sim = {}
    for v in ["full", "no_flat"]:
        p = np.load(os.path.join(CANAL, f"mas10_{v}", "power_000.npy")).astype(float)
        bm = json.load(open(os.path.join(CANAL, f"mas10_{v}", "meta.json")))["bin_m"]
        filled = np.ones(p.shape[0], bool)
        r, f = coherence(p > 4 * NOISE_W, filled, bm, 15, 80)
        sim[v] = (p, bm, r, f)
    numbers["near_range"] = {
        "real_berthing_rotations_checked": len(maxcoh),
        "real_max_spoke_fraction_lit_15_80m": {"median": float(np.median(maxcoh)), "max": float(np.max(maxcoh))},
        "sim_canal_full_max_spoke_fraction_lit_15_80m": float(sim["full"][3].max()),
        "sim_canal_no_flat_max_spoke_fraction_lit_15_80m": float(sim["no_flat"][3].max()),
        "lit": "real: > 6 dB above the per-range background; sim: > 6 dB above the MAS10 noise mean (5.2e-19 W)"}
    fig = plt.figure(figsize=(17, 5.6), facecolor=BG)
    ax = fig.add_subplot(1, 4, 1); ex, filled, bm = frames[600]; ppi(ax, ex, bm, 80, 0, 40, filled)
    style(ax, "Real MAS10, berthing next to a jetty\n(rotation 600, dB above background)")
    ax = fig.add_subplot(1, 4, 2); ex, filled, bm = frames[400]; ppi(ax, ex, bm, 80, 0, 40, filled)
    style(ax, "Real MAS10, same recording, rotation 400:\nradial sidelobe spokes from the jetty")
    ax = fig.add_subplot(1, 4, 3); p, bm, _, _ = sim["full"]
    ppi(ax, 10 * np.log10(np.maximum(p, 1e-40) / NOISE_W), bm, 80, 0, 40)
    style(ax, "Simulated MAS10, canal v3 full\n(dB above noise mean): rings on flat ground")
    ax = fig.add_subplot(1, 4, 4); style(ax, "Fraction of spokes lit at each range, 15-80 m")
    for v, col in [("full", "#f0a24a"), ("no_flat", "#9198a1")]:
        _, _, r, f = sim[v]; ax.plot(r, f, color=col, lw=1, label=f"sim canal {v}")
    cfg_bm = frames[600][2]; ex, filled, _ = frames[600]
    r, f = coherence(ex > 6.0, filled, cfg_bm, 15, 80); ax.plot(r, f, color="#39d0ff", lw=1, label="real berthing, rotation 600")
    ax.set_ylim(0, 1.02); ax.set_xlabel("range [m]", color=MU); ax.legend(facecolor=BG, labelcolor=FG, edgecolor="#30363d", fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "near_range_rings.jpg"), dpi=85, facecolor=BG)


# ------------------------------------------------------------------ B + D. towers: beam spread and range fall-off
TOWER = [{"cylinder": [2.5, 20.0], "z_m": 0.0}, {"cylinder": [2.0, 64.0], "z_m": 20.0}]   # tools/windfarm.py
TOWER_RANGES = [32, 64, 128, 256, 316, 512, 540, 790, 880]


def tower_run():
    d = os.path.join(HERE, "runs", "towers"); os.makedirs(d, exist_ok=True)
    cfg = json.load(open(os.path.join(SWITCH, "baseline", "radar.json")))
    json.dump(cfg, open(os.path.join(d, "radar.json"), "w"), indent=1)
    targets = []
    for k, rng in enumerate(TOWER_RANGES):
        for part in TOWER:
            targets.append({**part, "name": f"tower_{rng}", "range_m": float(rng), "bearing_deg": 40.0 * k})
    json.dump({"config": os.path.join(d, "radar.json"), "radar_height_m": 4.0, "rotations": 1, "targets": targets},
              open(os.path.join(d, "scene.json"), "w"), indent=1)
    r = subprocess.run([os.path.join(LAB, "build", "radar_bench"), os.path.join(d, "scene.json"), d], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return np.load(os.path.join(d, "power_000.npy")).astype(float), json.load(open(os.path.join(d, "meta.json")))["bin_m"]


def blob(db, az0, rng, bm):
    """Same as tools/windfarm.py track(): peak in a window, then the connected cells within 20 dB of it."""
    n = db.shape[0]; rows = [(az0 + d) % n for d in range(-8, 9)]
    lo, hi = max(int(5 / bm), int((rng - 12) / bm)), int((rng + 12) / bm)
    w = db[rows, lo:hi]; r, b = np.unravel_index(np.argmax(w), w.shape); peak = w[r, b]
    own = ndimage.label(db >= peak - 20, structure=np.ones((3, 3)))[0]
    own = own == own[rows[r], lo + b]
    az_rows = np.where(own.any(1))[0]; rcells = np.where(own.any(0))[0]
    return {"az_cells": int(len(az_rows)), "range_extent_m": float((rcells.max() - rcells.min() + 1) * bm),
            "total_db": float(10 * np.log10(np.sum(10 ** (db[own] / 10)))), "peak_db": float(peak)}


def beam():
    p, bm = tower_run(); db = 10 * np.log10(np.maximum(p, 1e-40))
    sim = {rng: blob(db, int(round(40.0 * k / 0.9)), rng, bm) for k, rng in enumerate(TOWER_RANGES)}
    tracks = json.load(open(os.path.join(LAB, "results", "archive", "windfarm", "tracks.json")))
    pts = [(q["range_m"], q["az_cells"], q["total_db"], q["cells"]) for v in tracks.values() for q in v]
    pts = np.array(pts)
    bins = [(20, 45), (45, 90), (90, 180), (180, 360), (360, 600), (600, 950)]
    real_az = []
    for a, b in bins:
        k = (pts[:, 0] >= a) & (pts[:, 0] < b)
        if k.sum():
            real_az.append(((a + b) / 2, float(np.median(pts[k, 1])), int(k.sum())))
    # range fall-off of the approached turbine: total dB vs log2 range (real: dB above background, sim: dBW)
    app = np.array([(q["range_m"], q["total_db"]) for q in tracks["approached"]])
    k = (app[:, 0] > 40) & (app[:, 0] < 300)
    real_slope = float(np.polyfit(np.log2(app[k, 0]), app[k, 1], 1)[0])
    sr = np.array([(rng, sim[rng]["total_db"]) for rng in TOWER_RANGES if 40 < rng < 300 or rng in (64, 128, 256)])
    sim_slope = float(np.polyfit(np.log2(sr[:, 0]), sr[:, 1], 1)[0])
    numbers["beam"] = {"spoke_deg": 0.9, "real_az_cells_median_by_range": real_az,
                       "sim_az_cells": {str(r): sim[r]["az_cells"] for r in TOWER_RANGES},
                       "sim_range_extent_m": {str(r): round(sim[r]["range_extent_m"], 2) for r in TOWER_RANGES},
                       "fall_off_db_per_doubling_40_300m": {"real_approached_turbine": round(real_slope, 1), "sim_tower": round(sim_slope, 1)}}
    fig = plt.figure(figsize=(14, 5), facecolor=BG)
    ax = fig.add_subplot(1, 2, 1); style(ax, "Across-beam extent within 20 dB of the echo's own peak")
    ax.scatter(pts[:, 0], pts[:, 1] * 0.9, s=4, color="#39d0ff", alpha=0.25, label="real turbines, every rotation")
    ax.plot([x for x, _, _ in real_az], [m * 0.9 for _, m, _ in real_az], "o-", color="#39d0ff", label="real, median by range")
    ax.plot(TOWER_RANGES, [sim[r]["az_cells"] * 0.9 for r in TOWER_RANGES], "s-", color="#f0a24a", label="sim tower (M2.1 MAS10)")
    ax.set_xlabel("range [m]", color=MU); ax.set_ylabel("extent [deg] (spokes x 0.9)", color=MU); ax.set_ylim(0, 8)
    ax.legend(facecolor=BG, labelcolor=FG, edgecolor="#30363d", fontsize=8)
    ax = fig.add_subplot(1, 2, 2); style(ax, "Total echo vs range (each curve relative to its value near 128 m)")
    ra = app[np.argsort(app[:, 0])]; ref_r = ra[np.argmin(np.abs(ra[:, 0] - 128)), 1]
    ax.plot(ra[:, 0], ra[:, 1] - ref_r, ".", ms=2, color="#39d0ff", alpha=0.5, label=f"real approached turbine ({real_slope:.1f} dB/doubling, 40-300 m)")
    s128 = sim[128]["total_db"]
    ax.plot(TOWER_RANGES, [sim[r]["total_db"] - s128 for r in TOWER_RANGES], "s-", color="#f0a24a", label=f"sim tower ({sim_slope:.1f} dB/doubling)")
    ax.set_xscale("log"); ax.set_xlabel("range [m]", color=MU); ax.set_ylabel("dB", color=MU)
    ax.legend(facecolor=BG, labelcolor=FG, edgecolor="#30363d", fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "beam_and_falloff.jpg"), dpi=85, facecolor=BG)


# ------------------------------------------------------------------ C. background vs range
def background():
    curves = {}
    for name, path in [("wind farm", WINDFARM), ("fog", FOG)]:
        acc, n = None, 0
        for i, (cfg, t, img, filled) in enumerate(colraw.rotations(path, max_rotations=200)):
            if i % 10:
                continue
            _, bg = excess_db(img, filled)
            acc = bg if acc is None else acc + bg; n += 1
        r = (np.arange(len(acc)) + 0.5) * cfg.bin_size_m
        curves[name] = (r, acc / n)
    p = np.load(os.path.join(SWITCH, "noise", "power_000.npy")).astype(float)
    bm = json.load(open(os.path.join(SWITCH, "noise", "meta.json")))["bin_m"]
    sim_r = (np.arange(p.shape[1]) + 0.5) * bm; sim_bg = 10 * np.log10(np.median(p, 0))
    def at(r, v, x): return float(np.interp(x, r, v))
    numbers["background"] = {k: {"rise_50_to_900m_db": round(at(r, v, 900) - at(r, v, 50), 1)} for k, (r, v) in curves.items()}
    numbers["background"]["sim_noise_run"] = {"rise_50_to_900m_db": round(at(sim_r, sim_bg, 900) - at(sim_r, sim_bg, 50), 1)}
    fig, ax = plt.subplots(figsize=(8, 4.6), facecolor=BG); style(ax, "Background (median over spokes) vs range, relative to 50 m")
    for (k, (r, v)), col in zip(curves.items(), ["#39d0ff", "#3fb950"]):
        ax.plot(r, v - at(r, v, 50), color=col, lw=1, label=f"real MAS10, {k}")
    ax.plot(sim_r, sim_bg - at(sim_r, sim_bg, 50), color="#f0a24a", lw=1.2, label="sim MAS10, receiver noise switch")
    ax.set_xlim(20, 1000); ax.set_xlabel("range [m]", color=MU); ax.set_ylabel("dB", color=MU)
    ax.legend(facecolor=BG, labelcolor=FG, edgecolor="#30363d", fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "background_vs_range.jpg"), dpi=85, facecolor=BG)


# ------------------------------------------------------------------ E. sea clutter near the radar
def clutter():
    """Sea clutter shows as graininess, not as level (the real background rises with range, see
    background()). Measure the spread at each range: 90th percentile minus median over spokes, in dB.
    Pure receiver noise (exponential power) gives 10*log10(ln 10 / ln 2) = 5.2 dB."""
    acc, n = None, 0
    for i, (cfg, t, img, filled) in enumerate(colraw.rotations(FOG, max_rotations=200)):
        if i % 10:
            continue
        db = img[filled].astype(float) * 0.5
        sp = np.percentile(db, 90, axis=0) - np.median(db, axis=0)
        acc = sp if acc is None else acc + sp; n += 1
    r = (np.arange(len(acc)) + 0.5) * cfg.bin_size_m; real = acc / n
    def spread(path, add_noise):
        pc = np.load(os.path.join(SWITCH, path, "power_000.npy")).astype(float)
        bm = json.load(open(os.path.join(SWITCH, path, "meta.json")))["bin_m"]
        if add_noise:
            pc = pc + np.random.default_rng(1).exponential(NOISE_W, pc.shape)
        db = 10 * np.log10(np.maximum(pc, 1e-40))
        return (np.arange(pc.shape[1]) + 0.5) * bm, np.percentile(db, 90, axis=0) - np.median(db, axis=0)
    cr, cs = spread("clutter", True)            # clutter + receiver noise
    nr, nsp = spread("noise", False)            # receiver noise only
    k = lambda rr, a, b: (rr > a) & (rr < b)
    numbers["clutter"] = {"spread_p90_minus_median_db": {
        "real_fog_20_100m": round(float(np.median(real[k(r, 20, 100)])), 1), "real_fog_100_250m": round(float(np.median(real[k(r, 100, 250)])), 1),
        "real_fog_400_900m": round(float(np.median(real[k(r, 400, 900)])), 1),
        "sim_clutter_plus_noise_20_100m": round(float(np.median(cs[k(cr, 20, 100)])), 1), "sim_clutter_plus_noise_100_250m": round(float(np.median(cs[k(cr, 100, 250)])), 1),
        "sim_noise_only": round(float(np.median(nsp[k(nr, 20, 900)])), 1)}, "sim_sea_state": 3}
    fig, ax = plt.subplots(figsize=(8, 4.6), facecolor=BG); style(ax, "Graininess vs range: 90th percentile minus median over spokes")
    ax.plot(r, real, color="#39d0ff", lw=1, label="real MAS10, fog recording")
    ax.plot(cr, cs, color="#f0a24a", lw=1.1, label="sim MAS10, sea clutter (state 3) + receiver noise")
    ax.plot(nr, nsp, color=MU, lw=0.8, label="sim MAS10, receiver noise only")
    ax.axhline(5.2, color=MU, lw=0.6, ls=":"); ax.set_xlim(10, 900); ax.set_xlabel("range [m]", color=MU); ax.set_ylabel("dB", color=MU)
    ax.legend(facecolor=BG, labelcolor=FG, edgecolor="#30363d", fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "clutter_near_radar.jpg"), dpi=85, facecolor=BG)


if __name__ == "__main__":
    todo = sys.argv[1:] or ["near_range", "beam", "background", "clutter"]
    for t in todo:
        globals()[t](); json.dump(numbers, open(NUM, "w"), indent=1); print(t, json.dumps(numbers.get(t, {}))[:600], flush=True)
