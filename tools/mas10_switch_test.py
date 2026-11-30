"""
Switch test, W-band: the MAS10 coast scene (0.4x, 1 km) with ONE library switch changed
at a time, against a reference: M2.1 with every switch off. Same method as
tools/switch_test.py (HALO20); library output only, no Python post-processing.

    python3 tools/mas10_switch_test.py

Reference (M2.1, all switches off): MAS10 settings (lab radar.json = src), SURF on
everything, measured MAS10 antenna pattern, measured MAS10 range blur, all extensions off.

Switches (one at a time; W-band values, mostly the library defaults at 76.5 GHz):
  aspect_rcs   ships = W-band tables (X-band MATLAB x sqrt(76.5/9.41)), land = SURF (two runs added)
  psf_none     no range spreading
  antenna_off  flat 1.8 x 16 deg beam instead of the measured pattern (HALO20 can't test this:
               it has no measured pattern)
  multipath    2 bounces + flat sea mirror; sea permittivity 9.50 - j18.39 (ITU-R P.527-6 at
               76.5 GHz, library default), polarisation H [MAS10 polarisation unknown]
  doppler      ships at 10 m/s along their bow; chirp 1.25 ms, 967 MHz up-sweep [assumed,
               library defaults; MAS10 values unknown]
  fog          0.5 g/m3 liquid water, gas 0.35 dB/km (ITU-R P.676 at 76.5 GHz)
  rain         20 mm/h, ITU-R P.838-3 at 76.5 GHz, H: k 1.1253, alpha 0.7188 (library defaults)
  coherent     phase + coherent sum. The measured range blur has no phase, so this switch
               also swaps it for the Hann blur (the only way the library allows coherent)
  clutter      sea_git, sea state 3, H, K-distribution (library defaults)
  noise        thermal, 5.2e-19 W [fitted to Navtech SNR figures]

Display floor: 10 dB below the noise mean (-192.8 dBW), 0.5 dB per count.
Output: results/coast_scene/mas10/switch_test/ (runs/, summary.json); picture by
tools/wiki_switch_grid.py --mas10.
"""

import copy
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mas10_coast as M           # noqa: E402  0.4x scene, ships inside 1 km, MAS10 configs

C = M.C
C.OUTPUT_DIR = os.path.join(M.H.LAB, "results", "coast_scene/mas10", "switch_test")
C.GEOMETRY_DIR = os.path.join(C.OUTPUT_DIR, "geom")
FLOOR_DBW = 10 * np.log10(M.NOISE_W) - 10
SHIP_SPEED_MPS = 10.0


def switch_configs(reference):
    def changed(edit):
        c = copy.deepcopy(reference)
        edit(c)
        return c

    def psf_none(c):
        c["measurement"]["psf"] = "none"

    def antenna_off(c):
        c["antenna"].update(model="constant", horizontal_beamwidth_deg=1.8, vertical_beamwidth_deg=16.0)
        c["numerical_sampling"].update(horizontal_half_span_deg=0.9, vertical_half_span_deg=8.0)

    def multipath(c):
        c["multipath"].update(enabled=True, max_bounces=2, sea_mirror=True, polarisation="H")

    def doppler(c):
        c["doppler"]["enabled"] = True

    def fog(c):
        c["weather"].update(enabled=True, rain_rate_mm_h=0.0, fog_liquid_water_g_m3=0.5)

    def rain(c):
        c["weather"].update(enabled=True, rain_rate_mm_h=20.0, fog_liquid_water_g_m3=0.0)

    def coherent(c):
        c["measurement"].update(model="fmcw_hann_coherent")

    def clutter(c):
        c["clutter"].update(model="sea_git", sea_state=3, polarisation="H")

    def noise(c):
        c["noise"]["model"] = "thermal"
        c["noise"]["parameters"]["power_w"] = M.NOISE_W

    return {n: changed(e) for n, e in
            [("psf_none", psf_none), ("antenna_off", antenna_off), ("multipath", multipath),
             ("doppler", doppler), ("fog", fog), ("rain", rain), ("coherent", coherent),
             ("clutter", clutter), ("noise", noise)]}


def main():
    os.makedirs(C.OUTPUT_DIR, exist_ok=True)
    land = C.build_land()
    C.find_landmarks(land)
    land_targets = C.make_land_targets(C.write_land_in_bench_frame(land))
    ship_targets = C.make_ship_targets()
    for t in ship_targets:
        t["speed_mps"] = SHIP_SPEED_MPS
    surf, ships, _ = M.configs(M.DEFAULT_TABLES)
    reference = copy.deepcopy(surf)
    everything = ship_targets + land_targets

    pictures = {}
    pictures["M2.1, all switches off"], bin_m = C.scan_with_bench("baseline", reference, everything)
    ships_only, _ = C.scan_with_bench("aspect_rcs_ships", ships, everything)
    land_only, _ = C.scan_with_bench("aspect_rcs_land", surf, land_targets)
    pictures["aspect_rcs (ships = W-band tables)"] = ships_only + land_only
    for name, config in switch_configs(reference).items():
        pictures[name], _ = C.scan_with_bench(name, config, everything)

    base = pictures["M2.1, all switches off"]
    eps = 10 ** (FLOOR_DBW / 10)
    rows = []
    for name, p in pictures.items():
        changed_cells = np.abs(10 * np.log10((p + eps) / (base + eps))) > 1.0
        rows.append((name, 10 * np.log10(p.sum() + 1e-300), 100 * changed_cells.mean()))
        print(f"{name:38s} total {rows[-1][1]:7.1f} dBW   cells changed >1 dB: {rows[-1][2]:5.1f} %", flush=True)
    json.dump([{"switch": n, "total_dBW": round(t, 2), "cells_changed_pct": round(c, 2)} for n, t, c in rows],
              open(os.path.join(C.OUTPUT_DIR, "summary.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
