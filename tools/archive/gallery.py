"""
Pictures of the lab scenes and what each radar model makes of them,
next to the real MAS10 recordings.

    python3 tools/gallery.py            # all sections
    python3 tools/gallery.py ships fog  # some sections

Output: results/archive/gallery/*.png and results/archive/gallery/numbers.json.

Models compared:
    V0        the spec baseline: box beam, constant RCS, one bin per return
    LOTUSim   what src/ runs today: + antenna pattern + measured range spread
    Lab       LOTUSim + rays aimed at targets + EXT-SURF surface scattering
"""

import json
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # tools/ (archived script)
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import colraw  # noqa: E402
import lab  # noqa: E402
import pictures as P  # noqa: E402

OUT = os.path.join(lab.LAB, "results", "archive", "gallery")
FOG = os.path.join(lab.RECORDINGS, "open_sea", "Fog", "fog-detection_1_20260304135331195_ED7417.colraw")
NUMBERS = {}

MODELS = {
    "V0": lambda name: lab.config_path("v0"),
    "LOTUSim": lambda name: lab.config_path("ant_psf"),
    "Lab": lambda name: lab.make_config(name + "_lab", **dict(lab.SURF, numerical_sampling__mode="targeted")),
}


def local_view(polar_db, bin_m, range_m, bearing_deg, half_m, pixels=240):
    """Window around a target as the radar sees it: radar below, range upward."""
    n, bins = polar_db.shape
    u = np.linspace(-half_m, half_m, pixels)
    v = np.linspace(half_m, -half_m, pixels)
    U, V = np.meshgrid(u, v)
    r = np.hypot(range_m + V, U)
    az = (bearing_deg + np.degrees(np.arctan2(U, range_m + V))) % 360.0
    row = np.floor(az / (360.0 / n)).astype(int) % n
    col = np.floor(r / bin_m).astype(int)
    out = np.full(U.shape, np.nan)
    ok = col < bins
    out[ok] = polar_db[row[ok], col[ok]]
    return out, (-half_m, half_m, -half_m, half_m)


def outline(ax, tri, range_m, bearing_deg):
    """Footprint of the target's triangles, in the same radar-below frame."""
    from scipy.spatial import ConvexHull
    pts = tri[:, :9].reshape(-1, 3)
    x, y = pts[:, 0], -pts[:, 2]
    b = np.radians(bearing_deg)
    u = x * np.cos(b) - y * np.sin(b)
    v = x * np.sin(b) + y * np.cos(b) - range_m
    xy = np.c_[u, v]
    hull = ConvexHull(xy)
    loop = np.r_[hull.vertices, hull.vertices[:1]]
    ax.plot(xy[loop, 0], xy[loop, 1], color="cyan", lw=0.8, alpha=0.8)


def crop(ax, polar_db, bin_m, range_m, bearing_deg, half_m, title, tri=None):
    img, extent = local_view(polar_db, bin_m, range_m, bearing_deg, half_m)
    ax.set_facecolor("black")
    im = ax.imshow(np.clip(img, *P.SCALE_DB), extent=extent, cmap="inferno",
                   vmin=P.SCALE_DB[0], vmax=P.SCALE_DB[1], interpolation="nearest")
    if tri is not None and len(tri):
        outline(ax, tri, range_m, bearing_deg)
        ax.set_xlim(-half_m, half_m)
        ax.set_ylim(-half_m, half_m)
    ax.set_title(title, fontsize=8)
    ax.tick_params(labelsize=6)
    return im


def half_for(range_m):
    return max(12.0, 0.035 * range_m)


def run_scene(name, model, targets, height):
    power, meta = lab.run(f"gal_{name}_{model}", {
        "config": MODELS[model](f"gal_{name}"), "radar_height_m": height,
        "rotations": 1, "targets": targets})
    tri = np.load(os.path.join(lab.LAB, "results", "archive", "runs", f"gal_{name}_{model}", "triangles.npy"))
    return power, meta, tri


def blob_numbers(power, meta, range_m, bearing_deg):
    found = lab.peak_near(power, meta, range_m, bearing_deg, search_m=10)
    if found is None:
        return None
    b = lab.blob(power, meta, *found)
    return {"peak_db_above_noise": float(P.sim_db(power[found[0]:found[0] + 1, found[1]:found[1] + 1])[0, 0]),
            "total_db_above_noise": b["total_dbw"] - 10 * np.log10(np.log(2) * P.NOISE_W),
            "az_deg": b["az_deg"], "range_m": b["range_m"]}


def colourbar(fig, im, axes):
    cb = fig.colorbar(im, ax=axes, shrink=0.8, pad=0.01)
    cb.set_label("dB above background noise", fontsize=8)


# ------------------------------------------------------------------
# 1. The scene: what the commando looks like and where things are
# ------------------------------------------------------------------

def scene_pictures(tri, targets, height, name, title):
    fig = plt.figure(figsize=(15, 5.2))
    # Close-up of the first target.
    ax = fig.add_subplot(1, 3, 1, projection="3d")
    t0 = tri[tri[:, 9] == 0]
    lo, hi = P.draw_triangles(ax, t0, height, colour_by_target=False)
    P.equal_3d(ax, lo, hi)
    ax.view_init(elev=18, azim=-60)
    ax.set_title(f"target close-up ({len(t0)} triangles)", fontsize=9)
    ax.tick_params(labelsize=6)
    # Plan view of the whole scene.
    ax = fig.add_subplot(1, 3, 2)
    for i, t in enumerate(targets):
        x, y = P.polar_xy(t["range_m"], t["bearing_deg"])
        ax.plot(x, y, "s", ms=6, color=plt.cm.tab10(i % 10))
        ax.annotate(f"{t['range_m']:.0f} m", (x, y), fontsize=7, xytext=(4, 4),
                    textcoords="offset points")
    ax.plot(0, 0, "k^", ms=9)
    ax.annotate("radar", (0, 0), fontsize=8, xytext=(4, -10), textcoords="offset points")
    r = max(t["range_m"] for t in targets) * 1.1
    ax.set(xlim=(-r, r), ylim=(-r, r), aspect="equal", xlabel="m", ylabel="m",
           title="plan view (targets not to scale)")
    ax.grid(alpha=0.3)
    ax.tick_params(labelsize=7)
    # Side view: radar height, beam, target height.
    ax = fig.add_subplot(1, 3, 3)
    rmax = max(t["range_m"] for t in targets)
    rr = np.linspace(0, rmax * 1.05, 200)
    ax.fill_between(rr, height - rr * np.tan(np.radians(8)), height + rr * np.tan(np.radians(8)),
                    color="orange", alpha=0.15, label="beam +-8 deg (datasheet)")
    ax.axhline(0, color="tab:blue", lw=1.5, label="sea")
    ax.plot(0, height, "k^", ms=9, label=f"radar at {height} m")
    tz = tri[:, 1:9:3].max() + height
    for i, t in enumerate(targets):
        top = tri[tri[:, 9] == i][:, [1, 4, 7]].max() + height
        ax.plot([t["range_m"]] * 2, [0, top], lw=4, color=plt.cm.tab10(i % 10))
    ax.set(xlim=(0, rmax * 1.05), ylim=(-2, max(tz, height) * 3 + 5), xlabel="range [m]",
           ylabel="height [m]", title="side view (beam is cut off by the sea)")
    ax.legend(fontsize=7, loc="upper left")
    ax.grid(alpha=0.3)
    ax.tick_params(labelsize=7)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{name}_scene.png"), dpi=80)
    plt.close(fig)


def model_grid(name, targets, height, title, noise=True):
    """Rows: models; columns: targets. Returns per-model numbers."""
    fig, axes = plt.subplots(len(MODELS), len(targets),
                             figsize=(2.9 * len(targets) + 1, 2.9 * len(MODELS) + 0.6), squeeze=False)
    numbers, tri = {}, None
    for i, model in enumerate(MODELS):
        power, meta, tri = run_scene(name, model, targets, height)
        d = P.sim_db(power, noise=noise)
        numbers[model] = {"ms_per_rotation": meta["timing"][0]["wall_ms"],
                          "rays_per_rotation": meta["timing"][0]["rays"], "targets": []}
        for j, t in enumerate(targets):
            n = blob_numbers(power, meta, t["range_m"], t["bearing_deg"])
            numbers[model]["targets"].append(n)
            label = f"{model}  {t['range_m']:.0f} m"
            if n:
                label += f"\npeak {n['peak_db_above_noise']:.0f} dB, {n['az_deg']:.1f} deg x {n['range_m']:.1f} m"
            im = crop(axes[i, j], d, meta["bin_m"], t["range_m"], t["bearing_deg"],
                      half_for(t["range_m"]), label, tri[tri[:, 9] == j])
    colourbar(fig, im, axes)
    fig.suptitle(title + "\n(radar is below each picture, range goes up, axes in metres; cyan = the boat's real outline)",
                 fontsize=10)
    fig.savefig(os.path.join(OUT, f"{name}_models.png"), dpi=80)
    plt.close(fig)
    return numbers, tri


def ships():
    targets = [{"mesh": lab.COMMANDO, "range_m": r, "bearing_deg": b, "heading_deg": lab.facing(b, 45.0)}
               for r, b in [(100, 0), (200, 90), (400, 180), (800, 270)]]
    numbers, tri = model_grid("ships", targets, 2.0, "Commando (8 m boat) at 100 / 200 / 400 / 800 m, bow 45 deg off the radar")
    scene_pictures(tri, targets, 2.0, "ships", "Scene 1: commando line-up, radar 2 m above the sea")
    NUMBERS["ships"] = numbers

    # Same boat, same range, turned to four headings.
    heads = [0, 45, 90, 180]
    targets = [{"mesh": lab.COMMANDO, "range_m": 200.0, "bearing_deg": 90.0 * i,
                "heading_deg": lab.facing(90.0 * i, h)} for i, h in enumerate(heads)]
    numbers, _ = model_grid("headings", targets, 2.0,
                            "Commando at 200 m: bow-on / 45 deg / broadside / stern-on")
    NUMBERS["headings"] = numbers


# ------------------------------------------------------------------
# 2. Windfarm towers: real vs sim at the same ranges
# ------------------------------------------------------------------

def windfarm():
    import windfarm as wf
    tracks = json.load(open(os.path.join(lab.LAB, "results", "archive", "windfarm", "tracks.json")))
    wanted = [("approached", 40), ("approached", 75), ("approached", 135), ("approached", 314),
              ("t542", 540), ("t874", 879)]
    picks = []
    for name, r in wanted:
        p = min(tracks[name], key=lambda q: abs(q["range_m"] - r))
        picks.append(p)
    by_rotation = {p["rotation"]: None for p in picks}
    for k, (cfg, t, image, filled) in enumerate(colraw.rotations(wf.WINDFARM)):
        if k in by_rotation:
            by_rotation[k] = (cfg, P.real_db(image, filled))
        if k > max(by_rotation):
            break

    targets = []
    for i, p in enumerate(picks):
        for part in wf.TOWER:
            t = dict(part)
            t.update(range_m=float(p["range_m"]), bearing_deg=60.0 * i)
            targets.append(t)
    rows = ["real"] + list(MODELS)
    fig, axes = plt.subplots(len(rows), len(picks), figsize=(2.9 * len(picks) + 1, 2.9 * len(rows) + 0.6))
    numbers = {"real": [p["peak_db"] for p in picks]}
    for j, p in enumerate(picks):
        cfg, d = by_rotation[p["rotation"]]
        im = crop(axes[0, j], d, cfg.bin_size_m, p["range_m"], p["bearing_deg"], half_for(p["range_m"]),
                  f"REAL  {p['range_m']:.0f} m\npeak {p['peak_db']:.0f} dB")
    tri = None
    for i, model in enumerate(MODELS, start=1):
        power, meta, tri = run_scene("windfarm", model, targets, 4.0)
        d = P.sim_db(power, noise=True)
        numbers[model] = []
        for j, p in enumerate(picks):
            n = blob_numbers(power, meta, p["range_m"] - 2.5, 60.0 * j)
            numbers[model].append(n["peak_db_above_noise"] if n else None)
            im = crop(axes[i, j], d, meta["bin_m"], p["range_m"], 60.0 * j, half_for(p["range_m"]),
                      f"{model}  {p['range_m']:.0f} m" + (f"\npeak {n['peak_db_above_noise']:.0f} dB" if n else ""))
    colourbar(fig, im, axes)
    fig.suptitle("Wind-turbine tower, real MAS10 (top) vs sim, radar 4 m. Sim has receiver noise added "
                 "only so it looks like the real display", fontsize=10)
    fig.savefig(os.path.join(OUT, "windfarm_models.png"), dpi=80)
    plt.close(fig)
    towers = tri.copy()
    towers[:, 9] = np.floor(towers[:, 9] / len(wf.TOWER))
    scene_pictures(towers, [{"range_m": p["range_m"], "bearing_deg": 60.0 * j}
                                                            for j, p in enumerate(picks)],
                   4.0, "windfarm", "Scene 2: wind-turbine tower (5 m base to 20 m, 4 m tower to 84 m), radar 4 m")
    NUMBERS["windfarm"] = numbers


# ------------------------------------------------------------------
# 3. Fog: 28 m support ship at about 930 m to port
# ------------------------------------------------------------------

def fog():
    real = []
    for k, (cfg, t, image, filled) in enumerate(colraw.rotations(FOG)):
        if k % 25 == 0:
            d = P.real_db(image, filled)
            n, bin_m = cfg.azimuth_samples, cfg.bin_size_m
            rows = [int(a / (360 / n)) for a in np.arange(255, 290, 0.9)]
            lo, hi = int(850 / bin_m), int(1020 / bin_m)
            w = np.nan_to_num(d[rows, lo:hi], nan=-99)
            # Strongest thing near 930 m to port; smooth over 3 m so a lone
            # noise spike doesn't win.
            from scipy.ndimage import uniform_filter
            a, b = np.unravel_index(np.argmax(uniform_filter(w, (1, 20))), w.shape)
            real.append((k, d, bin_m, (lo + b) * bin_m, rows[a] * 360 / n, w[a, b]))
        if len(real) >= 4:
            break
    # 28 m: the commando scaled 3.5x is the nearest mesh we have.
    s = 3.5
    heads = [0, 45, 90]
    rng = float(np.median([r[3] for r in real]))
    targets = [{"mesh": lab.COMMANDO, "range_m": rng, "bearing_deg": 120.0 * i,
                "heading_deg": lab.facing(120.0 * i, h), "scale": [s, s, s]} for i, h in enumerate(heads)]
    cols = max(len(real), len(heads))
    fig, axes = plt.subplots(1 + len(MODELS), cols, figsize=(2.9 * cols + 1, 2.9 * (1 + len(MODELS)) + 0.6),
                             squeeze=False)
    half = 45.0
    for j, (k, d, bin_m, r, b, peak) in enumerate(real):
        im = crop(axes[0, j], d, bin_m, r, b, half, f"REAL rotation {k}\n{r:.0f} m, {b:.0f} deg")
    numbers = {"real_range_m": rng}
    tri = None
    for i, model in enumerate(MODELS, start=1):
        power, meta, tri = run_scene("fog", model, targets, 1.5)
        d = P.sim_db(power, noise=True)
        numbers[model] = []
        for j, (t, h) in enumerate(zip(targets, heads)):
            n = blob_numbers(power, meta, t["range_m"], t["bearing_deg"])
            numbers[model].append(n)
            im = crop(axes[i, j], d, meta["bin_m"], t["range_m"], t["bearing_deg"], half,
                      tri=tri[tri[:, 9] == j], title=f"{model}  heading {h} deg" + (f"\npeak {n['peak_db_above_noise']:.0f} dB" if n else ""))
        for j in range(len(heads), cols):
            axes[i, j].axis("off")
    colourbar(fig, im, axes)
    fig.suptitle(f"Fog recording: 28 m support ship at {rng:.0f} m (top, real) vs a 28 m stand-in "
                 "(commando x3.5), radar 1.5 m", fontsize=10)
    fig.savefig(os.path.join(OUT, "fog_models.png"), dpi=80)
    plt.close(fig)
    scene_pictures(tri, targets, 1.5, "fog", "Scene 3: 28 m stand-in ship at ~930 m, radar 1.5 m")
    NUMBERS["fog"] = numbers


def overview():
    """Full real PPIs, for orientation."""
    import windfarm as wf
    fig, axes = plt.subplots(1, 2, figsize=(14, 7))
    for ax, (path, title) in zip(axes, [(wf.WINDFARM, "Windfarm recording (radar ~4 m)"),
                                        (FOG, "Fog recording (ship ~930 m to port)")]):
        for cfg, t, image, filled in colraw.rotations(path, max_rotations=1):
            im = P.show(ax, P.real_db(image, filled), cfg.bin_size_m, (0, 0), 1100, 800, title)
            ax.grid(alpha=0.25, color="w")
    colourbar(fig, im, axes)
    fig.savefig(os.path.join(OUT, "real_overview.png"), dpi=80)
    plt.close(fig)


SECTIONS = {"overview": overview, "ships": ships, "windfarm": windfarm, "fog": fog}

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "numbers.json")
    if os.path.exists(path):
        NUMBERS.update(json.load(open(path)))
    for s in sys.argv[1:] or SECTIONS:
        print("section", s, flush=True)
        SECTIONS[s]()
        json.dump(NUMBERS, open(path, "w"), indent=1, default=float)
