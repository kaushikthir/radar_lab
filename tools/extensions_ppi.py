"""
PPI pictures and target numbers for the 2026-11 extensions, one per switch.

    python3 tools/extensions_ppi.py

Base config: fmcw_radar/configs/radar.json (the src radar.json, all new
switches off). Variants switch on one extension each. Same scene for all:
radar 2 m above a flat sea, six targets (see TARGETS). Output in
results/extensions_switch_ppis/ppi/: one PNG per variant, ppi_grid.png, and
targets.csv (peak dB and power-weighted range per target and variant).
"""

import copy
import csv
import json
import os
import re
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppi_render as R  # noqa: E402

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(LAB, "build", "radar_bench")
BASE = os.path.join(LAB, "fmcw_radar", "configs", "radar.json")
OUT = os.path.join(LAB, "results", "extensions_switch_ppis", "ppi")
COMMANDO = os.path.join(LAB, "assets", "models",
                        "commando", "meshes", "commando.dae")
ASPECT_TABLE = os.path.join(LAB, "results", "extensions_switch_ppis",
                            "commando_aspect_rcs_300m.json")


def facing(bearing_deg, aspect_deg):
    """Compass heading showing the radar a given side: 0 bow-on, 180 stern."""
    return (bearing_deg + 180.0 + aspect_deg) % 360.0


# label, range, bearing, aspect, extra target keys
TARGETS = [
    ("commando moving away 10 m/s", 300, 0, 180,
     {"mesh": COMMANDO, "name": "commando", "speed_mps": 10.0}),
    ("commando broadside", 150, 60, 90, {"mesh": COMMANDO, "name": "commando"}),
    ("commando bow-on", 600, -40, 0, {"mesh": COMMANDO, "name": "commando"}),
    ("box ship 8x3x3.5 m", 450, 140, 45, {"box": [8, 3, 3.5]}),
    # The bench trihedral opens towards its stern quarter: aspect 135 faces
    # the opening at the radar.
    ("corner reflector 0.5 m", 200, -110, 135, {"trihedral": 0.5}),
    ("tower 2.5 m x 20 m", 850, 100, 0, {"cylinder": [2.5, 20]}),
]


def load_jsonc(path):
    text = re.sub(r"//[^\n]*", "", open(path).read())
    return json.loads(text)


def variants(base):
    out = {"all off": copy.deepcopy(base)}

    c = copy.deepcopy(base)
    c["weather"].update(enabled=True, rain_rate_mm_h=20.0)
    out["weather: rain 20 mm/h"] = c

    c = copy.deepcopy(base)
    c["doppler"]["enabled"] = True
    out["doppler (up-chirp, 1.25 ms)"] = c

    c = copy.deepcopy(base)
    c["simulation_assumptions"]["scattering_model"] = "aspect_rcs"
    c["aspect_rcs"]["models"] = {"commando": json.load(open(ASPECT_TABLE))}
    out["aspect_rcs (commando table; others 100 m2)"] = c

    c = copy.deepcopy(base)
    c["multipath"].update(enabled=True, max_bounces=3, sea_mirror=True,
                          sea_rms_height_m=0.1)
    out["multipath 3 bounces, sea rms 0.1 m"] = c

    c = copy.deepcopy(base)
    c["multipath"].update(enabled=True, max_bounces=3, sea_mirror=True,
                          sea_rms_height_m=0.0)
    out["multipath 3 bounces, flat calm sea"] = c
    return out


def slug(name):
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


def run(name, config):
    d = os.path.join(OUT, slug(name))
    os.makedirs(d, exist_ok=True)
    cfg_path = os.path.join(d, "radar.json")
    json.dump(config, open(cfg_path, "w"), indent=1)
    targets = []
    for _, rng, brg, aspect, extra in TARGETS:
        t = {"range_m": rng, "bearing_deg": brg, "heading_deg": facing(brg, aspect)}
        t.update(extra)
        targets.append(t)
    scene = {"config": cfg_path, "radar_height_m": 2.0, "rotations": 1,
             "targets": targets}
    scene_path = os.path.join(d, "scene.json")
    json.dump(scene, open(scene_path, "w"), indent=1)
    r = subprocess.run([BENCH, scene_path, d], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(name + ": " + r.stderr[-2000:])
    return (np.load(os.path.join(d, "power_000.npy")).astype(float),
            np.load(os.path.join(d, "counts_000.npy")),
            json.load(open(os.path.join(d, "meta.json"))), d)


def measure(power, bin_m, rng, brg):
    """Peak power [dBW] and power-weighted range [m] near a target."""
    n_az = power.shape[0]
    k = int(round((brg % 360) / 360 * n_az))
    rows = [(k + i) % n_az for i in range(-8, 9)]
    b0, b1 = int((rng - 25) / bin_m), int((rng + 25) / bin_m)
    win = power[rows, b0:b1]
    if win.max() <= 0:
        return float("nan"), float("nan")
    r = (np.arange(b0, b1) + 0.5) * bin_m
    centroid = float((win.sum(axis=0) * r).sum() / win.sum())
    return 10 * np.log10(win.max()), centroid


def main():
    os.makedirs(OUT, exist_ok=True)
    base = load_jsonc(BASE)
    rows = []
    panels = []
    for name, config in variants(base).items():
        power, counts, meta, d = run(name, config)
        cfg = SimpleNamespace(bin_size_m=meta["bin_m"], model=name)
        marks = [{"range_m": rng, "bearing_deg": brg % 360, "label": label,
                  "colour": (255, 80, 80) if i == 0 else (120, 200, 255),
                  "radius_m": 25}
                 for i, (label, rng, brg, _, _) in enumerate(TARGETS)]
        rgb = R.render(counts, np.ones(counts.shape[0], bool), cfg, marks=marks,
                       title=name, subtitle="lab bench, 1 rotation, radar 2 m",
                       size=760, zoom_m=12.0)
        png = os.path.join(OUT, slug(name) + ".png")
        R.save_png(rgb, png)
        panels.append(Image.open(png))
        for label, rng, brg, _, _ in TARGETS:
            peak, centroid = measure(power, meta["bin_m"], rng, brg)
            rows.append({"variant": name, "target": label,
                         "peak_dBW": round(peak, 2), "range_m": round(centroid, 3)})
        print("done", name)

    w, h = panels[0].size
    grid = Image.new("RGB", (2 * w, 3 * h), (0, 0, 0))
    for i, p in enumerate(panels):
        grid.paste(p, ((i % 2) * w, (i // 2) * h))
    grid.save(os.path.join(OUT, "ppi_grid.png"))

    with open(os.path.join(OUT, "targets.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)

    # Table: peak change vs "all off", and range shift.
    off = {r["target"]: r for r in rows if r["variant"] == "all off"}
    print(f"\n{'variant':44s} {'target':30s} {'peak dBW':>9s} {'vs off dB':>9s} {'range shift m':>13s}")
    for r in rows:
        o = off[r["target"]]
        print(f"{r['variant']:44s} {r['target']:30s} {r['peak_dBW']:9.1f} "
              f"{r['peak_dBW'] - o['peak_dBW']:9.1f} {r['range_m'] - o['range_m']:13.2f}")


if __name__ == "__main__":
    main()


def closeups():
    """Grid of close-ups: rows = variants, columns = targets, +-20 m each,
    common colour scale in dB above the 8-bit floor (0.5 dB per count)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(variants(load_jsonc(BASE)))
    half = 20.0
    w = 160
    fig, axes = plt.subplots(len(names), len(TARGETS),
                             figsize=(2.3 * len(TARGETS), 2.3 * len(names)))
    for i, name in enumerate(names):
        d = os.path.join(OUT, slug(name))
        counts = np.load(os.path.join(d, "counts_000.npy")).astype(float)
        bin_m = json.load(open(os.path.join(d, "meta.json")))["bin_m"]
        n_az = counts.shape[0]
        for j, (label, rng, brg, _, _) in enumerate(TARGETS):
            cx, cy = rng * np.sin(np.radians(brg)), rng * np.cos(np.radians(brg))
            v, u = np.mgrid[0:w, 0:w]
            x = cx + ((u + 0.5) / w * 2 - 1) * half
            y = cy - ((v + 0.5) / w * 2 - 1) * half
            az = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
            b = np.clip((np.hypot(x, y) / bin_m).astype(int), 0, counts.shape[1] - 1)
            ax = axes[i, j]
            im = ax.imshow(counts[az, b] * 0.5, cmap="inferno", vmin=0, vmax=70,
                           extent=[-half, half, -half, half])
            ax.set_xticks([]); ax.set_yticks([])
            if i == 0:
                ax.set_title(label, fontsize=8)
            if j == 0:
                ax.set_ylabel(name, fontsize=7)
    fig.colorbar(im, ax=axes, shrink=0.5, label="dB above the 8-bit floor (-192 dBW)")
    fig.suptitle("Close-ups +-20 m (north up, radar below/left as seen from the centre)",
                 fontsize=10)
    path = os.path.join(OUT, "closeups.png")
    fig.savefig(path, dpi=110)
    print("wrote", path)


if __name__ == "__main__" and "--closeups" in sys.argv:
    closeups()
