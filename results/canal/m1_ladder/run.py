"""HALO20 canal ladder: start from M1 (blank) and add ONE thing per step, against the
real Simrad capture. Library runs only, no post-processing of the power.

Scene: the current canal v3 world (assets/worlds/canal_v3, east forest = jungle_forest since
2026-11-19), capture spot, no flat ground (parts tagged "flat" dropped; the rings are parked).
Radar config base: results/canal/v3_tests_capture/runs/halo20_no_flat/radar.json.
The first run (casuarina forest) is kept in casuarinas_2026-11-19/.

  0  M1            box beam 4.9 x 25 deg, constant RCS 10 m2 per object, no range PSF,
                   powers added, no noise  (tools/mas10_set.py "M1 / V0" choices, HALO20 values)
  1  + range PSF   psf hann
  2  + SURF        scattering_model surf instead of constant RCS
  3  + noise       thermal, 1.27e-15 W (the noise mean of the earlier canal figures)
  4  + coherent    phase + coherent summing (speckle can appear)
  5  + multipath   2 surfaces per path, calm-water mirror (rms 0.1 m)

Every step is cumulative. Panel labels are generated from the radar.json differences.
Display for every panel: white > 40 dB, blue > 30 dB above 1.27e-15 W (as before).
Metrics per picture and for the real capture (80-450 m from the radar): blob azimuth
width and range depth (all blobs below 20 deg x 60 m), hole fraction, lit area.

    python3 results/canal/m1_ladder/run.py [--redraw] [--scene canal_v3_south --out results/canal/m1_ladder_south]
"""
import copy, json, os, sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(LAB, "tools"))
import canal_scene as S  # noqa: E402

SRC = os.path.join(LAB, "results", "canal", "v3_tests_capture", "runs", "halo20_no_flat")
CAPTURE = "/home/kaushik/Downloads/1000060933.jpg"
NOISE = 1.27e-15
WHITE_DB, BLUE_DB = 40, 30
RX, RY, PX_M, W, H = 474, 259, 1.15, 947, 517
R_MIN, R_MAX = 80.0, 450.0
REDRAW = "--redraw" in sys.argv

import scenes  # noqa: E402
SCENE = sys.argv[sys.argv.index("--scene") + 1] if "--scene" in sys.argv else "canal_v3_capture"
OUT = os.path.abspath(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else HERE
os.makedirs(OUT, exist_ok=True)
S.OUT = OUT
S.RADAR_HEIGHT_M = scenes.radar_height(SCENE)
BASE = json.load(open(os.path.join(SRC, "radar.json")))
TARGETS = scenes.world_targets(SCENE, drop_tags=("flat",))


def ladder():
    c = copy.deepcopy(BASE)
    c["name"] = "HALO20 canal ladder"
    sa = c["simulation_assumptions"]
    sa["scattering_model"], sa["constant_rcs_m2"] = "constant_rcs", 10.0
    c["measurement"].update(model="direct", phase=False, accumulation="sum", psf="none")
    c["noise"]["model"] = "none"
    c["multipath"]["enabled"] = False
    steps = [("0_m1", "M1 (blank)", copy.deepcopy(c))]
    c["measurement"]["psf"] = "hann"
    steps.append(("1_psf", "+ range PSF (Hann)", copy.deepcopy(c)))
    sa = c["simulation_assumptions"]
    sa["scattering_model"] = "surf"
    steps.append(("2_surf", "+ SURF scattering", copy.deepcopy(c)))
    c["noise"]["model"] = "thermal"
    c["noise"]["parameters"]["power_w"] = NOISE
    steps.append(("3_noise", "+ thermal noise", copy.deepcopy(c)))
    c["measurement"].update(phase=True, accumulation="coherent")
    steps.append(("4_coherent", "+ coherent summing", copy.deepcopy(c)))
    c["multipath"].update(enabled=True, max_bounces=2, sea_mirror=True, sea_rms_height_m=0.1)
    steps.append(("5_multipath", "+ multipath", copy.deepcopy(c)))
    return steps


def flat(d, p=""):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flat(v, p + k + "."))
        elif not isinstance(v, list):
            out[p + k] = v
    return out


def diff(a, b):
    fa, fb = flat(a), flat(b)
    return [f"{k}: {fa.get(k)} → {fb.get(k)}" for k in sorted(fb) if fa.get(k) != fb.get(k) and k != "name"]


def addons(c):
    m, sa = c["measurement"], c["simulation_assumptions"]
    return {"beam": f"{c['antenna']['model']} {c['antenna']['horizontal_beamwidth_deg']}°×{c['antenna']['vertical_beamwidth_deg']}°",
            "scattering": sa["scattering_model"] + (f" {sa['constant_rcs_m2']} m²" if sa["scattering_model"] == "constant_rcs" else ""),
            "range PSF": m["psf"], "summing": m["accumulation"], "phase": m["phase"],
            "noise": c["noise"]["model"] + (f" {c['noise']['parameters']['power_w']:.3g} W" if c["noise"]["model"] != "none" else ""),
            "multipath": f"on, {c['multipath']['max_bounces']} surfaces, water mirror" if c["multipath"]["enabled"] else "off",
            "clutter": c["clutter"]["model"], "weather": c["weather"]["enabled"], "doppler": c["doppler"]["enabled"],
            "bandwidth": f"{c['waveform']['bandwidth_hz'] / 1e6:g} MHz ({c['sensor']['range_bin_size_m']:.2f} m)",
            "rays": f"{c['numerical_sampling']['mode']}, {c['numerical_sampling']['target_ray_spacing_m']} m, cap {c['numerical_sampling']['max_rays_per_azimuth']}"}


# ------------------------------------------------------------------ pictures + metrics
def frame(p, bin_m):
    db = 10 * np.log10(np.maximum(p, 1e-30) / NOISE)
    yy, xx = np.mgrid[0:H, 0:W]
    e, n = (xx - RX) * PX_M, (RY - yy) * PX_M
    az = ((np.degrees(np.arctan2(e, n)) % 360) / 360 * p.shape[0]).astype(int) % p.shape[0]
    b = (np.hypot(e, n) / bin_m).astype(int)
    ok = b < p.shape[1]
    v = np.full((H, W), -400.0)
    v[ok] = db[az[ok], b[ok]]
    img = np.zeros((H, W, 3), np.uint8)
    img[v > BLUE_DB] = (0, 0, 200)
    img[v > WHITE_DB] = (255, 255, 255)
    return img


def capture():
    img = np.array(Image.open(CAPTURE).convert("RGB").resize((W, H)))
    img[:9, :] = 0
    img[:, :16] = 0
    return img


YY, XX = np.mgrid[0:H, 0:W]
RNG = np.hypot((XX - RX) * PX_M, (RY - YY) * PX_M)
BRG = np.degrees(np.arctan2((XX - RX) * PX_M, (RY - YY) * PX_M)) % 360
RING = (RNG >= R_MIN) & (RNG <= R_MAX)


def lit(img):
    r, g, b = (img[..., i].astype(int) for i in range(3))
    return ((r > 150) & (g > 150) & (b > 150)) | ((b > 110) & (r < 90) & (g < 90))


def metrics(img):
    m = lit(img) & RING
    lab, _ = ndimage.label(m)
    w, d = [], []
    for i, sl in enumerate(ndimage.find_objects(lab), 1):
        k = lab[sl] == i
        if k.sum() < 8:
            continue
        bb = BRG[sl][k]
        bb = (bb - bb.mean() + 180) % 360 - 180
        aw, rd = float(np.ptp(bb)), float(np.ptp(RNG[sl][k]))
        if aw < 20 and rd < 60:
            w.append(aw)
            d.append(rd)
    filled = ndimage.binary_fill_holes(ndimage.binary_closing(m, iterations=4)) & RING
    holes = float((filled & ~m).sum() / max(filled.sum(), 1))
    return {"blobs": len(w), "widths": w, "depths": d,
            "width_med": float(np.median(w)) if w else None, "depth_med": float(np.median(d)) if d else None,
            "hole_fraction": holes, "lit_px": int(m.sum())}


def hist_png(path, real, sims, key, bins, xlabel):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, len(sims), figsize=(3.0 * len(sims), 2.4), sharey=True)
    for ax, (title, s) in zip(axs, sims):
        ax.hist(real[key], bins=bins, density=True, color="#9aa4b2", alpha=0.7, label="real")
        if s[key]:
            ax.hist(s[key], bins=bins, density=True, histtype="step", lw=2, color="#2a6fdb", label="sim")
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(xlabel, fontsize=8)
        ax.tick_params(labelsize=7)
    axs[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    steps = ladder()
    os.makedirs(os.path.join(OUT, "img"), exist_ok=True)
    real_img = capture()
    Image.fromarray(real_img).save(os.path.join(OUT, "img", "real.png"))
    real = metrics(real_img)
    out = {"real": {k: v for k, v in real.items() if k not in ("widths", "depths")}, "steps": []}
    print("real", out["real"])
    prev, sims = None, []
    for key, title, cfg in steps:
        run = os.path.join(OUT, "runs", key, "power_000.npy")
        p, bin_m = S.load_run(key) if (os.path.exists(run) and not REDRAW) else S.scan(key, cfg, TARGETS)
        img = frame(p, bin_m)
        Image.fromarray(img).save(os.path.join(OUT, "img", f"{key}.png"))
        m = metrics(img)
        sims.append((title, m))
        rec = {"key": key, "title": title, "changed": diff(prev, cfg) if prev else ["(start)"],
               "addons": addons(cfg), **{k: v for k, v in m.items() if k not in ("widths", "depths")}}
        out["steps"].append(rec)
        print(key, {k: rec[k] for k in ("changed", "blobs", "width_med", "depth_med", "hole_fraction", "lit_px")}, flush=True)
        prev = cfg
    hist_png(os.path.join(OUT, "img", "hist_width.png"), real, sims, "widths", np.arange(0, 20.5, 1), "blob width [deg]")
    hist_png(os.path.join(OUT, "img", "hist_depth.png"), real, sims, "depths", np.arange(0, 61, 3), "blob depth [m]")
    json.dump(out, open(os.path.join(OUT, "summary.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
