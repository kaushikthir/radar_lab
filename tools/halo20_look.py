"""
HALO20 lab pictures, step by step towards a realistic look.

    python3 tools/halo20_look.py

Same scene and HALO20 settings as tools/halo20_ppi.py (5 LOTUSim ships,
radar 4 m, scattering aspect_rcs with the MATLAB X-band tables). Four steps,
each adding one change, all lab-side (nothing in src):

  A  as before: flat 4.9 deg beam (full gain inside +-2.45 deg, none outside),
     powers summed, no noise.
  B  + soft beam. The bench runs with a beam exactly one azimuth step wide
     (360/2048 deg), so every scatterer lands in one azimuth; each rotation is
     then spread over azimuth with a two-way HALO20-like beam:
       one-way gain g(t) = Gaussian with 4.9 deg -3 dB width [Navico width],
       floored at -25 dB within +-10 deg and -30 dB outside [assumed typical
       shape, under the Navico sidelobe limits -18 / -23 dB]; two-way = g^2.
     Adding powers this way is exact for incoherent summing.
  C  + speckle: coherent summing with phase (measurement fmcw_hann_coherent)
     over a flat 2.4 deg sub-beam (so the speckle changes as the beam sweeps),
     then spread with a narrower Gaussian so the total two-way width matches B
     (approximation: inside the sub-beam all scatterers get equal weight).
  D  + receiver noise: exponential power per cell, mean N = k T F / tau with
     T 290 K, F 5 dB [Navico NF], tau 10 us [assumed medium pulse] =
     1.3e-15 W (-149 dBW) [derived]; added after the beam, as in a receiver.
  E  = D with SURF instead of the MATLAB tables (LOTUSim today, made to look real).

Output: results/coast_scene/halo20/look/: one PPI per step, steps_grid.png
(close-ups of every ship per step), look.csv.
"""

import copy
import csv
import json
import os
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_ppi as H  # noqa: E402
import ppi_render as R  # noqa: E402

OUT = os.path.join(H.OUT, "look")
K, T0 = 1.380649e-23, 290.0
NOISE_W = K * T0 * 10 ** 0.5 / 10e-6
N_AZ = 2048
STEP = 360.0 / N_AZ


SUB = 2.4   # flat coherent sub-beam width for step C [deg]


def beam_kernel(width=4.9):
    """Two-way power pattern over azimuth offsets (in azimuth steps), peak 1."""
    half = int(np.ceil(30.0 / STEP))
    t = np.arange(-half, half + 1) * STEP
    g = np.exp(-4 * np.log(2) * t ** 2 / width ** 2)            # one-way power gain
    floor = np.where(np.abs(t) <= 10, 10 ** -2.5, 10 ** -3.0)
    g = np.maximum(g, floor)
    return g ** 2


def sub_kernel():
    """Kernel for step C: flat SUB-deg box (from the bench) convolved with this
    gives about the same two-way pattern as beam_kernel(); scaled so the
    combined peak is 1."""
    target = beam_kernel()
    nbox = int(round(SUB / STEP))
    box = np.ones(nbox)
    best = None
    for w in np.arange(1.0, 4.9, 0.05):
        k = beam_kernel(w)
        comb = np.convolve(box, k, mode="same")
        comb /= comb.max()
        hw = lambda a: (a >= 0.5).sum()  # noqa: E731
        err = abs(hw(comb) - hw(target))
        if best is None or err < best[0]:
            best = (err, w, k / np.convolve(box, k, mode="same").max())
    return best[2], best[1]


def spread(power, kernel):
    """Circular convolution along azimuth (rows)."""
    n = power.shape[0]
    half = len(kernel) // 2
    out = np.zeros_like(power)
    for i, w in enumerate(kernel):
        out += w * np.roll(power, i - half, axis=0)
    return out


def configs(base):
    h = H.halo20(base)
    tables = json.load(open(H.TABLES))["models"] if os.path.exists(H.TABLES) else {}
    h["simulation_assumptions"]["scattering_model"] = "aspect_rcs"
    h["aspect_rcs"]["models"] = tables
    narrow = copy.deepcopy(h)
    narrow["antenna"]["horizontal_beamwidth_deg"] = STEP
    narrow["numerical_sampling"]["horizontal_half_span_deg"] = STEP / 2
    coh = copy.deepcopy(h)
    coh["antenna"]["horizontal_beamwidth_deg"] = SUB
    coh["numerical_sampling"]["horizontal_half_span_deg"] = SUB / 2
    coh["measurement"].update(model="fmcw_hann_coherent")
    surf = copy.deepcopy(coh)
    surf["simulation_assumptions"]["scattering_model"] = "surf"
    missing = [s[3] for s in H.SHIPS if s[3] not in tables]
    return {"flat": h, "narrow": narrow, "coherent": coh, "surf_coherent": surf}, missing


def bench(tag, config):
    d = os.path.join(OUT, "runs", tag)
    os.makedirs(d, exist_ok=True)
    cfg_path = os.path.join(d, "radar.json")
    json.dump(config, open(cfg_path, "w"), indent=1)
    targets = [{"mesh": os.path.join(H.MODELS, mesh), "scale": [s, s, s], "name": nm,
                "range_m": rng, "bearing_deg": brg, "heading_deg": H.heading(brg, asp, bow)}
               for _, mesh, s, nm, bow, rng, brg, asp in H.SHIPS]
    scene_path = os.path.join(d, "scene.json")
    json.dump({"config": cfg_path, "radar_height_m": 4.0, "rotations": 1, "targets": targets},
              open(scene_path, "w"), indent=1)
    r = subprocess.run([H.BENCH, scene_path, d], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(tag + ": " + r.stderr[-2000:])
    print(tag, r.stdout.strip().splitlines()[-1])
    meta = json.load(open(os.path.join(d, "meta.json")))
    return np.load(os.path.join(d, "power_000.npy")).astype(float), meta["bin_m"]


def to_counts(power, floor_dbw):
    """8-bit display: 0.5 dB per count above floor_dbw."""
    db = 10 * np.log10(np.maximum(power, 1e-30))
    return np.clip(np.round((db - floor_dbw) / 0.5), 0, 255).astype(np.uint8)


def main():
    os.makedirs(OUT, exist_ok=True)
    cfgs, missing = configs(H.load_jsonc(H.BASE))
    raw = {tag: bench(tag, c) for tag, c in cfgs.items()}
    bin_m = raw["flat"][1]
    kern = beam_kernel()
    ksub, wsub = sub_kernel()
    print(f"step C: {SUB} deg coherent sub-beam + Gaussian {wsub:.2f} deg one-way")
    rng = np.random.default_rng(7)
    noise = lambda shape: rng.exponential(NOISE_W, shape)  # noqa: E731
    floor = 10 * np.log10(NOISE_W) - 10           # display floor 10 dB under the noise mean
    steps = {
        "A  flat beam, no noise (before)": raw["flat"][0],
        "B  + soft 4.9° beam": spread(raw["narrow"][0], kern),
        "C  + speckle (coherent)": spread(raw["coherent"][0], ksub),
    }
    steps["D  + receiver noise (all four)"] = steps["C  + speckle (coherent)"] + noise(raw["flat"][0].shape)
    steps["E  as D, but SURF (LOTUSim today)"] = spread(raw["surf_coherent"][0], ksub) + noise(raw["flat"][0].shape)

    rows, closeup = [], {}
    for name, p in steps.items():
        counts = to_counts(p, floor)
        closeup[name] = counts
        cfg = SimpleNamespace(bin_size_m=bin_m, model=name)
        marks = [{"range_m": r_, "bearing_deg": b_ % 360, "label": lab, "colour": (120, 200, 255), "radius_m": 80}
                 for lab, _, _, _, _, r_, b_, _ in H.SHIPS]
        sub = "HALO20 lab, radar 4 m, MATLAB X-band tables" + (
            f" (100 m2 placeholder: {', '.join(missing)})" if missing else "")
        rgb = R.render(counts, np.ones(counts.shape[0], bool), cfg, marks=marks, title=name,
                       subtitle=sub, size=900, zoom_m=0)
        R.save_png(rgb, os.path.join(OUT, H.slug(name) + ".png"))
        for lab, _, _, _, _, r_, b_, asp in H.SHIPS:
            peak, total = H.measure(p, bin_m, r_, b_, 120)
            rows.append({"step": name, "ship": lab, "peak_dBW": round(peak, 1), "total_dBW": round(total, 1)})
    with open(os.path.join(OUT, "look.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    grid(closeup, bin_m)
    print(f"noise mean {NOISE_W:.2e} W ({10*np.log10(NOISE_W):.1f} dBW); display floor {floor:.1f} dBW")


def grid(closeup, bin_m):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(closeup)
    fig, axes = plt.subplots(len(names), len(H.SHIPS), figsize=(2.5 * len(H.SHIPS), 2.5 * len(names)),
                             squeeze=False)
    w = 220
    for i, name in enumerate(names):
        counts = closeup[name].astype(float)
        bg = np.median(counts, axis=0)
        n_az = counts.shape[0]
        for j, (lab, _, _, _, _, rng, brg, asp) in enumerate(H.SHIPS):
            half = max(80.0, 0.11 * rng)
            cx, cy = rng * np.sin(np.radians(brg)), rng * np.cos(np.radians(brg))
            v, u = np.mgrid[0:w, 0:w]
            x = cx + ((u + 0.5) / w * 2 - 1) * half
            y = cy - ((v + 0.5) / w * 2 - 1) * half
            az = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
            b = np.clip((np.hypot(x, y) / bin_m).astype(int), 0, counts.shape[1] - 1)
            ax = axes[i, j]
            im = ax.imshow((counts[az, b] - bg[b]) * 0.5, cmap="inferno", vmin=0, vmax=60,
                           extent=[-half, half, -half, half])
            ax.set_xticks([]); ax.set_yticks([])
            if i == 0:
                ax.set_title(f"{lab}\n{rng} m, aspect {asp}°, box ±{half:.0f} m", fontsize=7)
            if j == 0:
                ax.set_ylabel(name, fontsize=7)
    fig.colorbar(im, ax=axes, shrink=0.5, label="dB above background")
    fig.suptitle("HALO20 lab close-ups, one change per row (north up)", fontsize=10)
    fig.savefig(os.path.join(OUT, "steps_grid.png"), dpi=105)


if __name__ == "__main__":
    main()
