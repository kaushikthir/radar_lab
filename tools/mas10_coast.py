"""
The coast scene of tools/halo20_coast.py, seen by the Navtech MAS10 (W-band).

    python3 tools/mas10_coast.py

Radar = the lab radar.json as it is (= src): 76.5 GHz, measured MAS10 antenna
pattern (mas10_estimated, matches real azimuth response ~1 dB), measured range
PSF (mas10_measured), 0.155 m bins, 400 azimuths, 2 Hz, 1000 m, 0.5 dB/count
from -192 dBW. The MAS10 already has a realistic beam shape and range blur in
the library, so no lab-side beam trick is needed here (unlike HALO20).

Scene: the same invented coast scaled by 0.4 horizontally (heights unchanged)
so it fits the MAS10's 1 km: shore ~0.8 km north, headland ~0.7 km, island
~0.6 km east; 4 m terrain grid. Radar 4 m [estimated windfarm mount, notes].
Ships moved inside 1 km.

Variants (noise added in Python after the radar, exponential power per cell,
mean 5.2e-19 W [derived: fit to Navtech SNR figures, notes C3]):
  1  as src today: SURF everywhere, no noise
  2  + receiver noise
  3  + noise, ships = W-band tables converted from the MATLAB X-band tables
     with Skolnik's sqrt(f) ship scaling (+4.6 dB, extrapolated past ~9 GHz)
     (results/ship_rcs/wband_tables_from_xband/convert_tables.py). Land stays SURF.
  4  as 3 with flat-panel f^2 scaling (+18.2 dB): upper bound.
  MATLAB at 76.5 GHz directly was tested and is not trustworthy on these
  meshes (ship_rcs/wband_tables_from_xband/diag/plate_wband.log).
No speckle: the measured PSF is a power response (coherent mode refused).

Output: results/coast_scene/mas10/coast/ (PPIs, closeups.png, scene_views.png,
scene_3d.html, runs/).
"""

import copy
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_coast as C  # noqa: E402
import halo20_look as L  # noqa: E402
import halo20_ppi as H  # noqa: E402

# --full: the full-size HALO20 coast and ships, MAS10 stretched to 3 km (lab only;
# the real MAS10 stops at ~1-1.2 km). Needs 32768 samples so 3 km is unambiguous.
FULL = "--full" in sys.argv
C.RADAR_HEIGHT_M = 4.0
if FULL:
    C.OUTPUT_DIR = os.path.join(H.LAB, "results", "coast_scene/mas10", "coast_3km")
else:
    C.COAST_SCALE = 0.4
    C.TERRAIN_GRID_M = 4.0
    C.TILE_SIZE_M = 120.0
    C.OUTPUT_DIR = os.path.join(H.LAB, "results", "coast_scene/mas10", "coast")
C.GEOMETRY_DIR = os.path.join(C.OUTPUT_DIR, "geom")
# label, mesh, scale, aspect name, bow CCW from +X, range, bearing, true aspect
import scenes  # noqa: E402
SHIPS_1KM = scenes.ships("coast_mas10")   # defined in assets/scenes/coast_mas10.json
if not FULL:
    C.SHIPS[:] = SHIPS_1KM
NOISE_W = 5.2e-19
FLOOR = -192.0
WTABLES = os.path.join(H.LAB, "results", "ship_rcs/wband_tables_from_xband", "aspect_rcs_wband_el0p5_n{}.json")
RATIO = 76.5 / 9.41
# W-band ship tables used by the MAS10 scripts: "navtech64" (Navtech x64, current default),
# "0p5" (Skolnik sqrt f) or "2" (flat-panel f^2).
DEFAULT_TABLES = "navtech64"


def configs(n="0p5"):
    base = H.load_jsonc(H.BASE)
    base["numerical_sampling"]["max_rays_per_azimuth"] = 400000 if FULL else 60000
    base["noise"]["model"] = "none"
    if FULL:
        base["sensor"]["max_range_m"] = 3000.0
        base["waveform"].update(adc_sample_count=32768, fft_size=32768)
    surf = copy.deepcopy(base)
    surf["simulation_assumptions"]["scattering_model"] = "surf"
    path = WTABLES.format(n)
    scaled = json.load(open(path))["models"] if os.path.exists(path) else {}
    missing = [s[3] for s in C.SHIPS if s[3] not in scaled]
    k = 64.0 if n == "navtech64" else RATIO ** (0.5 if n == "0p5" else 2.0)
    for m in missing:
        scaled[m] = [[0, 100.0 * k], [180, 100.0 * k]]
    ships = copy.deepcopy(base)
    ships["simulation_assumptions"]["scattering_model"] = "aspect_rcs"
    ships["aspect_rcs"]["models"] = scaled
    ships["aspect_rcs"]["default"] = [[0, 0.0], [180, 0.0]]
    return surf, ships, missing


def main():
    os.makedirs(C.OUTPUT_DIR, exist_ok=True)
    land = C.build_land()
    C.find_landmarks(land)
    print("land parts", len(land), "triangles", sum(len(t) for _, _, t in land), flush=True)
    print("landmarks", [(lab, round(r), round(b)) for lab, r, b in C.LANDMARKS], flush=True)
    ships = C.ships_in_world()
    C.save_scene_views(land, ships)
    C.save_scene_3d_html(land, ships)
    lt = C.make_land_targets(C.write_land_in_bench_frame(land))
    st = C.make_ship_targets()
    surf, aspect, missing = configs("0p5")
    _, aspect2, _ = configs("2")
    p_surf, bin_m = C.scan_with_bench("all_surf", surf, st + lt)
    p_ships, _ = C.scan_with_bench("ships_wband_sqrtf", aspect, st + lt)
    p_ships2, _ = C.scan_with_bench("ships_wband_f2", aspect2, st + lt)
    p_land, _ = C.scan_with_bench("land_surf", surf, lt)
    rng = np.random.default_rng(13)
    noise = rng.exponential(NOISE_W, p_surf.shape)
    images = {"1 as src today (SURF, no noise)": p_surf,
              "2 + receiver noise": p_surf + noise,
              "3 + noise, ships = W-band tables, sqrt(f) conversion": p_ships + p_land + noise,
              "4 + noise, ships = W-band tables, f^2 upper bound": p_ships2 + p_land + noise}
    sub = ("MAS10 lab STRETCHED to 3 km (real ~1 km), full-size coast" if FULL else
           "MAS10 lab (src config), radar 4 m, coast x0.4") + "; land SURF (uncalibrated)"
    counts = {}
    for name, p in images.items():
        c = L.to_counts(p, FLOOR)
        counts[name.split(" ")[0]] = c
        extra = f"; 100 m2 placeholder (converted): {', '.join(missing)}" if (missing and name[0] in "34") else ""
        C.save_ppi(c, bin_m, "MAS10 coast: " + name, sub + extra, os.path.join(C.OUTPUT_DIR, f"ppi_{name.split(' ')[0]}.png"))
    C.save_closeups({"1 SURF, no noise": counts["1"], "2 + noise": counts["2"],
                "3 tables sqrt(f)": counts["3"], "4 tables f^2": counts["4"]}, bin_m)
    print("done", flush=True)


if __name__ == "__main__":
    main()
