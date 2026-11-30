"""
MAS10 (W-band) coast pictures: the same set as the HALO20 ones on the Radar Lab Wiki.

    python3 tools/mas10_set.py            # run the bench and draw
    python3 tools/mas10_set.py --redraw   # redraw from the saved runs

Scene: the coast of tools/halo20_coast.py shrunk to 0.4x so it fits the MAS10's 1 km,
ships inside 1 km (as tools/mas10_coast.py). Radar 4 m.

  wiki HALO20 picture            MAS10 picture here
  M1                             m1: V0 settings (CONFIG_NOTES "V0"): flat 1.8 x 16 deg beam,
                                 constant_rcs 10 m2, psf none, powers summed, no noise
  M1 + noise                     m1_noise: + receiver noise, 5.2e-19 W [fitted to Navtech SNRs]
  Before (M2.1 + aspect RCS)     before: M2.1 = SURF land + measured MAS10 range blur + measured
                                 MAS10 antenna pattern (on by default in M2.1); ships = W-band
                                 tables, X-band MATLAB tables x sqrt(76.5/9.41) (+4.6 dB, Skolnik
                                 sqrt(f), extrapolated); two runs added (ships, land)
  After (+coherent, blur, noise) after: before + receiver noise. The beam blur is not needed (the
                                 real MAS10 pattern is in the library); coherent is refused with
                                 the measured range blur and double-counts with aspect RCS.
Display: dB above a floor 10 dB below the noise mean, 0-60 dB, wiki style (tools/wiki_ppi.py),
rings every 250 m.
Output: results/coast_scene/mas10/coast_set/ (ppi_m1.jpg, ppi_m1_noise.jpg, ppi_before.jpg,
ppi_after.jpg, closeups.png, runs/).
"""

import copy
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mas10_coast as M           # noqa: E402  sets the 0.4x scene and ships, W-band configs
import halo20_look as smudge      # noqa: E402  power -> counts
import wiki_ppi                   # noqa: E402

C = M.C
C.OUTPUT_DIR = os.path.join(M.H.LAB, "results", "coast_scene/mas10", "coast_set")
C.GEOMETRY_DIR = os.path.join(C.OUTPUT_DIR, "geom")
NOISE_W = M.NOISE_W
FLOOR_DBW = 10 * np.log10(NOISE_W) - 10

# short label and pixel offset of the text, as in the wiki's MAS10 picture
SHIP_LABELS = {"commando": ("commando", (-54, -11)), "fremm": ("FREMM", (80, -13)),
               "pha": ("PHA", (63, 31)), "dtmb_hull": ("DTMB", (-45, -64))}
LAND_LABELS = {"cliff headland": ("headland", (-59, -17)), "breakwater": ("breakwater", (54, -23)),
               "beach": ("beach", (0, 0)), "island": ("island", (76, 13))}


def labels():
    out = [(SHIP_LABELS[s[3]][0], s[5], s[6], "ship", SHIP_LABELS[s[3]][1]) for s in C.SHIPS if s[3] in SHIP_LABELS]
    out += [(LAND_LABELS[n][0], r, b, "land", LAND_LABELS[n][1]) for n, r, b in C.LANDMARKS if n in LAND_LABELS]
    return out


def m1_config():
    """MAS10 values (lab radar.json = src) with the M1 / V0 modelling choices."""
    c = M.H.load_jsonc(M.H.BASE)
    c["name"] = "MAS10, simulator version M1 (V0 baseline)"
    c["antenna"].update(model="constant", horizontal_beamwidth_deg=1.8, vertical_beamwidth_deg=16.0)
    c["numerical_sampling"].update(horizontal_half_span_deg=0.9, vertical_half_span_deg=8.0,
                                   max_rays_per_azimuth=60000)
    c["simulation_assumptions"].update(scattering_model="constant_rcs", constant_rcs_m2=10.0)
    c["measurement"].update(model="direct", phase=False, accumulation="sum", psf="none")
    c["noise"]["model"] = "none"
    c["clutter"]["model"] = "none"
    for addon in ("weather", "doppler", "multipath"):
        c[addon]["enabled"] = False
    return c


def load_run(name):
    d = os.path.join(C.OUTPUT_DIR, "runs", name)
    return np.load(os.path.join(d, "power_000.npy")).astype(float), json.load(open(os.path.join(d, "meta.json")))["bin_m"]


def main():
    os.makedirs(C.OUTPUT_DIR, exist_ok=True)
    land = C.build_land()
    C.find_landmarks(land)
    runs = ("m1", "before_ships", "before_land")
    if "--redraw" in sys.argv:
        power = {r: load_run(r) for r in runs}
    else:
        lt = C.make_land_targets(C.write_land_in_bench_frame(land))
        st = C.make_ship_targets()
        surf, ships, missing = M.configs(M.DEFAULT_TABLES)      # M2.1: SURF / W-band tables (sqrt f), measured PSF + antenna
        if missing:
            print("100 m2 placeholder (converted) for", missing)
        power = {"m1": C.scan_with_bench("m1", m1_config(), st + lt),
                 "before_ships": C.scan_with_bench("before_ships", ships, st + lt),
                 "before_land": C.scan_with_bench("before_land", surf, lt)}
    bin_m = power["m1"][1]
    rng = np.random.default_rng(17)
    noise = rng.exponential(NOISE_W, power["m1"][0].shape)
    before = power["before_ships"][0] + power["before_land"][0]
    pictures = {"m1": power["m1"][0], "m1_noise": power["m1"][0] + noise,
                "before": before, "after": before + noise}
    counts = {k: smudge.to_counts(p, FLOOR_DBW) for k, p in pictures.items()}
    lab = labels()
    for k, c in counts.items():
        wiki_ppi.save(c, bin_m, lab, os.path.join(C.OUTPUT_DIR, f"ppi_{k}.jpg"), ring_step_m=250.0)
        print(f"{k:9s} cells above floor {(c > 0).sum():8d}  brightest {c.max() * 0.5:5.1f} dB", flush=True)
    C.save_closeups({"M2.1 + aspect RCS": counts["before"], "+ receiver noise": counts["after"],
                     "M1": counts["m1"], "M1 + noise": counts["m1_noise"]}, bin_m)
    print("done", flush=True)


if __name__ == "__main__":
    main()
