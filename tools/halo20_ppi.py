"""
Simrad HALO20 (X-band) in the lab: PPI pictures of the LOTUSim ships.

    python3 tools/halo20_ppi.py

Config = the lab radar.json (fmcw_radar/configs/radar.json) with the HALO20
values below. Source of each value (labels as in the claude_notes rules):
  [Navico]   Navico "Halo20, 20+ and 24 Dome Radars Installation Manual"
             988-12307-003 (2019), technical specifications p. 27
  [derived]  computed from [Navico] values
  [assumed]  our choice, not from Navico

  carrier 9.41 GHz          [Navico] band 9.4-9.5 GHz; 9.41 = our RCS tables
  bandwidth 48 MHz          [Navico] "sweep bandwidth 48 MHz max"
  range bin 3.1228 m        [derived] c / (2 x 48 MHz), best range resolution
  beam 4.9 deg H x 25 deg V [Navico] -3 dB, constant-gain antenna
  gain 337 (25.3 dBi)       [derived] 41253 / (4.9 x 25), rough
  peak power 10 W           [Navico] HALO20 (HALO20+ is 25 W)
  rotation 24 rpm = 0.4 Hz  [Navico] 20-24 rpm
  polarisation H            [Navico]; only used by multipath/clutter (off)
  2048 azimuths             [assumed] Navico spoke count as used by the
                            open-source radar_pi plugin, not in the manual
  max range 3000 m          [assumed] lab scene size (HALO20: 24 NM)
  display floor -160 dBW    [derived, rough] thermal noise with NF 5 dB
                            [Navico] after compressing a 64 us pulse
  radar height 4 m          [assumed] small-boat mast
The lab chain is FMCW (dechirp + FFT); the HALO20 uses pulse compression.
With the same 48 MHz bandwidth and a Hann window both give the same range
response, so the picture is a fair stand-in. Noise and clutter are off.

Variants: scattering "surf" (as LOTUSim today) and "aspect_rcs" with the
MATLAB X-band tables (results/ship_rcs/xband_tables_matlab, 0.5 deg grazing).
Output: results/coast_scene/halo20/: one PPI per variant, closeups.png,
targets.csv, and each run's radar.json/scene.json/meta.json.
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppi_render as R  # noqa: E402

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(LAB, "build", "radar_bench")
BASE = os.path.join(LAB, "fmcw_radar", "configs", "radar.json")
OUT = os.path.join(LAB, "results", "coast_scene/halo20")
MODELS = os.path.join(LAB, "assets", "models")   # our own copies (assets/), no link to LOTUSim
TABLES = os.path.join(LAB, "results", "ship_rcs/xband_tables_matlab", "aspect_rcs_xband_el0p5.json")
# DTMB: the LOTUSim .dae loads upside down and mostly under water; use the upright,
# floating copy that matches the MATLAB RCS table (tools/make_dtmb_upright.py)
DTMB_UPRIGHT = os.path.join(MODELS, "dtmb_hull", "meshes", "dtmb_upright.stl")
C = 299792458.0
B = 48e6

# label, mesh (as Gazebo loads it), sdf scale, aspect_rcs name, true bow
# direction in the model frame (deg counter-clockwise from +X), range, bearing,
# true aspect (0 bow-on, 90 broadside, 180 stern-on)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scenes  # noqa: E402
SHIPS = scenes.ships("open_sea_halo20")   # defined in assets/scenes/open_sea_halo20.json


def load_jsonc(path):
    return json.loads(re.sub(r"//[^\n]*", "", open(path).read()))


def halo20(base):
    c = copy.deepcopy(base)
    c["name"] = "Simrad HALO20 (X-band) lab approximation"
    c["sensor"].update(carrier_frequency_hz=9.41e9, max_range_m=3000.0,
                       range_bin_size_m=C / (2 * B), azimuth_count=2048, rotation_rate_hz=0.4)
    c["antenna"].update(model="constant", horizontal_beamwidth_deg=4.9, vertical_beamwidth_deg=25.0)
    c["simulation_assumptions"].update(transmit_power_w=10.0, boresight_gain_linear=337.0)
    c["numerical_sampling"].update(horizontal_half_span_deg=2.45, vertical_half_span_deg=12.5,
                                   mode="targeted", target_ray_spacing_m=0.25,
                                   max_rays_per_azimuth=20000)
    c["measurement"].update(model="direct", phase=False, accumulation="sum", psf="hann")
    c["waveform"].update(bandwidth_hz=B, chirp_duration_s=64e-6, adc_sample_count=8192, fft_size=8192)
    c["noise"]["model"] = "none"
    c["clutter"]["model"] = "none"
    c["multipath"]["polarisation"] = "H"
    c["intensity_mapping"].update(db_per_count=0.5, db_offset=-160.0)
    return c


def variants(base):
    h = halo20(base)
    out = {"HALO20, SURF (as LOTUSim today)": h}
    a = copy.deepcopy(h)
    a["simulation_assumptions"]["scattering_model"] = "aspect_rcs"
    tables = json.load(open(TABLES))["models"] if os.path.exists(TABLES) else {}
    a["aspect_rcs"]["models"] = tables
    missing = [s[3] for s in SHIPS if s[3] not in tables]
    name = "HALO20, aspect_rcs (MATLAB X-band tables)"
    if missing:
        name += " - placeholder 100 m2 for " + ", ".join(missing)
    out[name] = a
    return out


def slug(name):
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")[:60]


def heading(bearing, aspect, bow_ccw):
    """Heading of the model +X axis (clockwise from radar bow) that shows the
    radar the given true aspect, for a bow at bow_ccw deg CCW from +X."""
    bow_heading = (bearing + 180.0 + aspect) % 360.0
    return (bow_heading + bow_ccw) % 360.0


def run(name, config):
    d = os.path.join(OUT, slug(name))
    os.makedirs(d, exist_ok=True)
    cfg_path = os.path.join(d, "radar.json")
    json.dump(config, open(cfg_path, "w"), indent=1)
    targets = [{"mesh": os.path.join(MODELS, mesh), "scale": [s, s, s], "name": nm,
                "range_m": rng, "bearing_deg": brg, "heading_deg": heading(brg, asp, bow)}
               for _, mesh, s, nm, bow, rng, brg, asp in SHIPS]
    scene = {"config": cfg_path, "radar_height_m": 4.0, "rotations": 1, "targets": targets}
    scene_path = os.path.join(d, "scene.json")
    json.dump(scene, open(scene_path, "w"), indent=1)
    scenes.record_assets(d, targets)
    r = subprocess.run([BENCH, scene_path, d], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(name + ": " + r.stderr[-2000:])
    print(r.stdout.strip())
    return (np.load(os.path.join(d, "power_000.npy")).astype(float),
            np.load(os.path.join(d, "counts_000.npy")),
            json.load(open(os.path.join(d, "meta.json"))), d)


def measure(power, bin_m, rng, brg, half_m):
    n_az = power.shape[0]
    k = int(round((brg % 360) / 360 * n_az))
    w = int(np.ceil(6.0 / 360 * n_az))   # +-6 deg
    rows = [(k + i) % n_az for i in range(-w, w + 1)]
    b0, b1 = max(0, int((rng - half_m) / bin_m)), int((rng + half_m) / bin_m)
    win = power[rows, b0:b1]
    if win.max() <= 0:
        return float("nan"), float("nan")
    return 10 * np.log10(win.max()), 10 * np.log10(win.sum())


def geometry_check(d):
    """z extent of each target as the bench (= gz-common, like Gazebo) loaded it."""
    tri = np.load(os.path.join(d, "triangles.npy"))
    meta = json.load(open(os.path.join(d, "meta.json")))
    h = meta["radar_height_m"]
    out = []
    for i, t in enumerate(meta["targets"]):
        sel = tri[tri[:, 9] == i]
        z = sel[:, [1, 4, 7]] + h          # radar frame y up; sea at y = -h
        out.append((t["name"], len(sel), float(z.min()), float(z.max())))
    return out


def closeups(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(results)
    fig, axes = plt.subplots(len(names), len(SHIPS), figsize=(2.6 * len(SHIPS), 2.8 * len(names)),
                             squeeze=False)
    w = 200
    for i, name in enumerate(names):
        counts, bin_m = results[name]
        n_az = counts.shape[0]
        for j, (label, _, s, _, _, rng, brg, asp) in enumerate(SHIPS):
            half = max(60.0, 0.12 * rng)
            cx, cy = rng * np.sin(np.radians(brg)), rng * np.cos(np.radians(brg))
            v, u = np.mgrid[0:w, 0:w]
            x = cx + ((u + 0.5) / w * 2 - 1) * half
            y = cy - ((v + 0.5) / w * 2 - 1) * half
            az = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
            b = np.clip((np.hypot(x, y) / bin_m).astype(int), 0, counts.shape[1] - 1)
            ax = axes[i, j]
            im = ax.imshow(counts[az, b] * 0.5, cmap="inferno", vmin=0, vmax=80,
                           extent=[-half, half, -half, half])
            ax.set_xticks([]); ax.set_yticks([])
            if i == 0:
                ax.set_title(f"{label}\n{rng} m, aspect {asp}°", fontsize=8)
            if j == 0:
                ax.set_ylabel(name.split(" - ")[0], fontsize=7)
    fig.colorbar(im, ax=axes, shrink=0.6, label="dB above the display floor (-160 dBW)")
    fig.suptitle("HALO20 lab, close-ups (north up; box size grows with range: 4.9° beam smears in azimuth)",
                 fontsize=10)
    path = os.path.join(OUT, "closeups.png")
    fig.savefig(path, dpi=110)
    return path


def main():
    os.makedirs(OUT, exist_ok=True)
    base = load_jsonc(BASE)
    rows, results = [], {}
    for name, config in variants(base).items():
        power, counts, meta, d = run(name, config)
        results[name] = (counts.astype(float), meta["bin_m"])
        cfg = SimpleNamespace(bin_size_m=meta["bin_m"], model=name)
        marks = [{"range_m": rng, "bearing_deg": brg % 360, "label": label,
                  "colour": (120, 200, 255), "radius_m": 60}
                 for label, _, _, _, _, rng, brg, _ in SHIPS]
        rgb = R.render(counts, np.ones(counts.shape[0], bool), cfg, marks=marks, title=name,
                       subtitle="lab bench, HALO20 settings, 1 rotation, radar 4 m",
                       size=900, zoom_m=0)
        R.save_png(rgb, os.path.join(OUT, slug(name) + ".png"))
        for label, _, _, nm, _, rng, brg, asp in SHIPS:
            peak, total = measure(power, meta["bin_m"], rng, brg, 120)
            rows.append({"variant": name, "ship": label, "range_m": rng, "aspect_deg": asp,
                         "peak_dBW": round(peak, 1), "total_dBW": round(total, 1)})
        for g in geometry_check(d):
            print(f"  loaded {g[0]:10s} {g[1]:6d} tris, z {g[2]:7.2f} .. {g[3]:6.2f} m (sea at 0)")
    with open(os.path.join(OUT, "targets.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    for r in rows:
        print(f"{r['variant'][:45]:45s} {r['ship']:16s} peak {r['peak_dBW']:7.1f} dBW  total {r['total_dBW']:7.1f} dBW")
    print("wrote", closeups(results))


if __name__ == "__main__":
    main()
