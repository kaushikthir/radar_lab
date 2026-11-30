"""Flat-ground isolation test: the ground rings problem on its own.

Scene: one flat square of ground, nothing else, radar 2.7 m above it (canal height).
Radar: the canal HALO20 / MAS10 settings with noise off and powers added, so the
picture is pure library output for flat ground.

Reference: the same model integrated exactly instead of with rays. SURF's dull term
gives each ray sigma = rho*D * R^2 * Omega (constant gamma, gamma = rho*D), so a strip
of ground between R and R + dR returns, for a beam theta wide in azimuth with flat gain G:

    P(R) dR = Pt G^2 lambda^2 gamma theta h dR / ((4 pi)^3 R^4)

That is what the library should give per range cell if its ray sum were exact. Any
gap between the two is a numerical error, not physics.

    python3 tools/ground_isolation.py [variant ...]      variants: see VARIANTS
"""
import copy, json, os, struct, subprocess, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import canal_scene as S
import halo20_ppi as H
import scenes

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "flat_ground_ray_sampling")
SCENE = "flat_ground"  # assets/scenes/flat_ground.json
HEIGHT = scenes.radar_height(SCENE)   # 2.7 m, the canal radar height
HALF = 600.0          # ground square half-size [m]


def plane_stl(path, half):
    tris = [((-half, -half, 0), (half, -half, 0), (half, half, 0)),
            ((-half, -half, 0), (half, half, 0), (-half, half, 0))]
    with open(path, "wb") as f:
        f.write(b"\0" * 80 + struct.pack("<I", len(tris)))
        for t in tris:
            f.write(struct.pack("<3f", 0, 0, 1) + b"".join(struct.pack("<3f", *v) for v in t) + b"\0\0")


def base_configs():
    cfgs = S.configs()
    out = {}
    for band, (cfg, _) in cfgs.items():
        c = copy.deepcopy(cfg)
        c["noise"]["model"] = "none"
        c["clutter"]["model"] = "none"
        c["measurement"]["phase"] = False
        # flat gain over the ray window for both radars, so the reference is exact
        # (the rings come from the ray sampling, not the antenna pattern)
        c["antenna"] = {"model": "constant",
                        "horizontal_beamwidth_deg": 2 * c["numerical_sampling"]["horizontal_half_span_deg"],
                        "vertical_beamwidth_deg": 2 * c["numerical_sampling"]["vertical_half_span_deg"]}
        out[band] = c
    return out


# variant -> function(config) -> config
VARIANTS = {
    "current": lambda c: c,
    "rays_x4": lambda c: {**c, "numerical_sampling": {**c["numerical_sampling"],
                          "vertical_samples": 4 * c["numerical_sampling"]["vertical_samples"]}},
    "footprint": lambda c: {**c, "numerical_sampling": {**c["numerical_sampling"], "footprint_spread": True}},
    "footprint_no_psf": lambda c: {**c, "measurement": {**c["measurement"], "psf": "none"},
                                   "numerical_sampling": {**c["numerical_sampling"], "footprint_spread": True}},
    "footprint_rays_x4": lambda c: {**c, "numerical_sampling": {**c["numerical_sampling"], "footprint_spread": True,
                                    "vertical_samples": 4 * c["numerical_sampling"]["vertical_samples"]}},
}


def run(band, variant, cfg, stl):
    d = os.path.join(OUT, "runs", f"{band}_{variant}")
    os.makedirs(d, exist_ok=True)
    json.dump(cfg, open(os.path.join(d, "radar.json"), "w"), indent=1)
    targets = [{"mesh": stl, "name": "ground", "range_m": 0.0}]
    scenes.record_assets(d, targets, SCENE)
    json.dump({"config": os.path.join(d, "radar.json"), "radar_height_m": HEIGHT, "rotations": 1,
               "targets": targets},
              open(os.path.join(d, "scene.json"), "w"), indent=1)
    r = subprocess.run([H.BENCH, os.path.join(d, "scene.json"), d], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])
    return np.load(os.path.join(d, "power_000.npy")).astype(float), json.load(open(os.path.join(d, "meta.json")))["bin_m"]


def reference(cfg, bin_m, n_bins):
    s, a = cfg["sensor"], cfg["simulation_assumptions"]
    lam = 299792458.0 / s["carrier_frequency_hz"]
    gamma = a["surf_reflectance"] * a["surf_diffuse"]
    theta = np.radians(2 * cfg["numerical_sampling"]["horizontal_half_span_deg"])
    G = a["boresight_gain_linear"]
    r0 = np.arange(n_bins) * bin_m
    r1 = r0 + bin_m
    r0 = np.maximum(r0, HEIGHT / np.sin(np.radians(cfg["numerical_sampling"]["vertical_half_span_deg"])))
    # integral of R^-4 over the cell
    integ = np.where(r1 > r0, (r0 ** -3 - r1 ** -3) / 3, 0.0)
    return a["transmit_power_w"] * G ** 2 * lam ** 2 * gamma * theta * HEIGHT * integ / (4 * np.pi) ** 3


def main():
    os.makedirs(OUT, exist_ok=True)
    stl = os.path.join(scenes.MODELS, scenes.load(SCENE)["models"][0]["mesh"])   # saved asset, not rebuilt
    wanted = sys.argv[1:] or list(VARIANTS)
    summary = {}
    bands = os.environ.get("BANDS", "halo20,mas10").split(",")
    for band, cfg in base_configs().items():
        if band not in bands:
            continue
        for v in wanted:
            p, bin_m = run(band, v, VARIANTS[v](copy.deepcopy(cfg)), stl)
            prof = p.mean(axis=0)                              # one spoke: average over azimuth
            ref = reference(cfg, bin_m, len(prof))
            np.save(os.path.join(OUT, "runs", f"{band}_{v}", "profile.npy"), np.c_[prof, ref])
            lo, hi = (20, 300) if band == "halo20" else (20, 300)
            k = (np.arange(len(prof)) * bin_m > lo) & (np.arange(len(prof)) * bin_m < hi) & (ref > 0)
            err = 10 * np.log10(np.maximum(prof[k], 1e-40) / ref[k])
            summary[f"{band}_{v}"] = {
                "cells_20_300m": int(k.sum()),
                "empty_cells_pct": round(100 * float((prof[k] < 1e-3 * ref[k]).mean()), 1),
                "cell_error_db_median": round(float(np.median(err)), 2),
                "cell_error_db_p5_p95": [round(float(np.percentile(err, 5)), 1), round(float(np.percentile(err, 95)), 1)],
                "total_power_error_db": round(float(10 * np.log10(prof[k].sum() / ref[k].sum())), 2),
            }
            print(band, v, summary[f"{band}_{v}"], flush=True)
    json.dump(summary, open(os.path.join(OUT, "summary_" + "_".join(wanted) + ".json"), "w"), indent=1)


if __name__ == "__main__":
    main()
