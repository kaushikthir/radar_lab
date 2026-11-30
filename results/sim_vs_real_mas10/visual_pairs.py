"""Side-by-side PPI crops, real MAS10 vs simulated MAS10, same scale and colour scale.
Both shown as dB above the median at that range (over all spokes), 0-40 dB.

    python3 results/sim_vs_real_mas10/visual_pairs.py
"""
import json, math, os, subprocess, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); LAB = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(LAB, "tools"))
import colraw  # noqa: E402
REC = os.path.expanduser("~/lotusim_ws/coleraw_recordings")
WINDFARM = f"{REC}/open_sea/Offshore windfarm dataset/Run1-backside-blade_2_20241018091310958_98E963.colraw"
FOG = [os.path.join(d, f) for d, _, fs in os.walk(f"{REC}/open_sea/Fog") for f in fs if f.endswith(".colraw")][0]
SWITCH = os.path.join(LAB, "results", "coast_scene", "mas10", "switch_test", "runs")
MODELS = os.path.join(LAB, "assets", "models")
BG, FG = "#0d1117", "#e6edf3"

# what to show: (key, title, real source, (range, bearing) centre, box half-size m)
SHIP = (918.0, 270.9)          # fog support ship, AIS-identified, rotation 0
NEAR_T = (314.1, 2.7)          # wind farm, approached turbine, rotation 0
FAR_T = (879.1, 302.4)         # wind farm, turbine t874, rotation 0
WATER = (600.0, 200.0)         # wind farm, open water patch
PAIRS = [
    ("ship", "Ship about 28 m long, about 918 m away", "fog", SHIP, 45),
    ("tower_near", "Wind turbine tower, 314 m", "windfarm", NEAR_T, 30),
    ("tower_far", "Wind turbine tower, 879 m", "windfarm", FAR_T, 30),
    ("water", "Open water, 600 m (noise)", "windfarm", WATER, 30),
    ("near_sea", "Sea within 150 m of the radar (clutter)", "fog", None, 150),
]


def real_frame(path):
    for cfg, t, img, filled in colraw.rotations(path, max_rotations=1):
        db = img.astype(float) * 0.5
        return db - np.median(db[filled], 0)[None, :], cfg.bin_size_m, filled


def sim_frame():
    d = os.path.join(HERE, "runs", "visual_scene"); os.makedirs(d, exist_ok=True)
    cfg = json.load(open(os.path.join(SWITCH, "baseline", "radar.json")))
    cfg["noise"] = json.load(open(os.path.join(SWITCH, "noise", "radar.json")))["noise"]
    cfg["clutter"] = json.load(open(os.path.join(SWITCH, "clutter", "radar.json")))["clutter"]
    json.dump(cfg, open(os.path.join(d, "radar.json"), "w"), indent=1)
    tower = [{"cylinder": [2.5, 20.0], "z_m": 0.0}, {"cylinder": [2.0, 64.0], "z_m": 20.0}]
    targets = [{"mesh": os.path.join(MODELS, "commando", "meshes", "commando.dae"), "scale": [3.5, 3.5, 3.5],
                "name": "ship_28m", "range_m": SHIP[0], "bearing_deg": SHIP[1], "heading_deg": 0.0}]
    for (rng, brg), n in [(NEAR_T, "tower_near"), (FAR_T, "tower_far")]:
        targets += [{**p, "name": n, "range_m": rng, "bearing_deg": brg} for p in tower]
    json.dump({"config": os.path.join(d, "radar.json"), "radar_height_m": 4.0, "rotations": 1, "targets": targets},
              open(os.path.join(d, "scene.json"), "w"), indent=1)
    r = subprocess.run([os.path.join(LAB, "build", "radar_bench"), os.path.join(d, "scene.json"), d], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    p = np.load(os.path.join(d, "power_000.npy")).astype(float)
    db = 10 * np.log10(np.maximum(p, 1e-40))
    return db - np.median(db, 0)[None, :], json.load(open(os.path.join(d, "meta.json")))["bin_m"], np.ones(p.shape[0], bool)


def crop(ax, ex, bm, filled, centre, half):
    if centre is None:
        cx = cy = 0.0
    else:
        rng, brg = centre; cx, cy = rng * math.sin(math.radians(brg)), rng * math.cos(math.radians(brg))
    x = np.linspace(cx - half, cx + half, 400); y = np.linspace(cy + half, cy - half, 400)
    X, Y = np.meshgrid(x, y)
    az = ((np.degrees(np.arctan2(X, Y)) % 360) / 360 * ex.shape[0]).astype(int) % ex.shape[0]
    b = np.minimum((np.hypot(X, Y) / bm).astype(int), ex.shape[1] - 1)
    v = np.where(filled[az], ex[az, b], np.nan)
    ax.imshow(v, extent=[-half, half, -half, half], cmap="inferno", vmin=0, vmax=40)
    ax.set_xticks([]); ax.set_yticks([])
    ax.text(0.02, 0.02, f"{2 * half:.0f} m across", transform=ax.transAxes, color=FG, fontsize=8)


def jetty_pair():
    """Real berthing next to a jetty (rotation 600) vs simulated canal v3 full (flat ground in), 80 m around the radar."""
    path = f"{REC}/Berthing/Berthing manoeuvres next to a Jetty/Radar_1_20220727062221449_96FCCC.colraw"
    for i, (cfg, t, img, filled) in enumerate(colraw.rotations(path, max_rotations=601)):
        if i == 600:
            db = img.astype(float) * 0.5; real = (db - np.median(db[filled], 0)[None, :], cfg.bin_size_m, filled)
    run = os.path.join(LAB, "results", "canal", "v3_tests_capture", "runs", "mas10_full")
    p = np.load(os.path.join(run, "power_000.npy")).astype(float)
    p = p + np.random.default_rng(1).exponential(5.2e-19, p.shape)          # MAS10 receiver noise, for the same display
    db = 10 * np.log10(p); sim = (db - np.median(db, 0)[None, :], json.load(open(os.path.join(run, "meta.json")))["bin_m"], np.ones(p.shape[0], bool))
    fig, axs = plt.subplots(1, 2, figsize=(8.4, 4.4), facecolor=BG)
    crop(axs[0], *real, None, 80); axs[0].set_title("Real MAS10: berthing next to a jetty", color=FG, fontsize=10)
    crop(axs[1], *sim, None, 80); axs[1].set_title("Simulated MAS10: canal, flat ground in", color=FG, fontsize=10)
    fig.suptitle("Structures and ground within 80 m of the radar", color=FG, fontsize=11)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "pair_near_structures.jpg"), dpi=85, facecolor=BG); plt.close(fig)


def main():
    jetty_pair()
    real = {"windfarm": real_frame(WINDFARM), "fog": real_frame(FOG)}
    sim = sim_frame()
    for key, title, src, centre, half in PAIRS:
        fig, axs = plt.subplots(1, 2, figsize=(8.4, 4.4), facecolor=BG)
        crop(axs[0], *real[src], centre, half); axs[0].set_title("Real MAS10", color=FG, fontsize=10)
        crop(axs[1], *sim, centre, half); axs[1].set_title("Simulated MAS10", color=FG, fontsize=10)
        fig.suptitle(title, color=FG, fontsize=11)
        plt.tight_layout(); plt.savefig(os.path.join(HERE, f"pair_{key}.jpg"), dpi=85, facecolor=BG); plt.close(fig)
        print("wrote", f"pair_{key}.jpg")


if __name__ == "__main__":
    main()
