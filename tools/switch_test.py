"""
Visual switch test, X-band: the HALO20 coast scene with ONE library switch
changed at a time, against a reference: M2.1 with every switch off.
(Not the lit review's "Baseline", which is M1/V0: constant RCS, no range blur.)

    python3 tools/switch_test.py

Purpose: see whether each switch makes a visible difference. NOT a comparison
with real data, and no Python post-processing (no blur, no Python noise):
every picture is the library output only.

Reference (M2.1, all switches off): HALO20 settings (tools/halo20_ppi.py), SURF on
everything, flat 4.9 deg antenna, Hann range response, all extensions off.

Switches (one at a time; X-band values where the default config has W-band ones):
  aspect_rcs   ships = MATLAB X-band tables, land = SURF (two runs added)
  psf_none     no range spreading (each echo in exactly one cell)
  multipath    2 bounces + flat sea mirror; sea permittivity ~60-j35 at 9.4 GHz
               [approximate, ITU-R P.527 curves], polarisation H [Navico]
  doppler      ships at 10 m/s along their bow; LFM slope = 48 MHz / 64 us
               [Navico max pulse; HALO is pulse compression, not FMCW]
  fog          0.5 g/m3 liquid water (thick fog), fog coefficient from the library
  rain         20 mm/h; ITU-R P.838-3 at ~9.4 GHz, H: k 0.0105, alpha 1.28
               [interpolated 9-10 GHz]; gas 0.01 dB/km [approximate, X-band]
  coherent     phase + coherent sum (fmcw_hann_coherent); everything is SURF here
  clutter      sea_git, sea state 3, H, K-distribution (library defaults)
  noise        thermal, 1.27e-15 W [derived: kT x NF 5 dB / 10 us pulse, as halo20_look]
Not tested: antenna (HALO20 has no measured pattern; the only table is the MAS10's).

Display: the same fixed floor for every picture (-160 dBW, 0.5 dB per count).
Difference maps: dB change against the M2.1 reference, per cell.
Output: results/coast_scene/halo20/switch_test/
"""

import copy
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_coast as coast      # noqa: E402
import halo20_look as smudge      # noqa: E402

coast.OUTPUT_DIR = os.path.join(coast.halo20_setup.OUT, "switch_test")
FLOOR_DBW = -160.0
SHIP_SPEED_MPS = 10.0


def switch_configs(baseline):
    """{name: config} for each one-switch change."""
    def changed(edit):
        c = copy.deepcopy(baseline)
        edit(c)
        return c

    def psf_none(c):
        c["measurement"]["psf"] = "none"

    def multipath(c):
        c["multipath"].update(enabled=True, max_bounces=2, sea_mirror=True, polarisation="H",
                              sea_permittivity_re=60.0, sea_permittivity_im=35.0)

    def doppler(c):
        c["doppler"].update(enabled=True, sweep="up", chirp_duration_s=64e-6, bandwidth_hz=48e6)

    def fog(c):
        c["weather"].update(enabled=True, gas_db_per_km=0.01, rain_rate_mm_h=0.0,
                            fog_liquid_water_g_m3=0.5)

    def rain(c):
        c["weather"].update(enabled=True, gas_db_per_km=0.01, rain_rate_mm_h=20.0,
                            rain_k=0.0105, rain_alpha=1.28, fog_liquid_water_g_m3=0.0)

    def coherent(c):
        c["measurement"].update(model="fmcw_hann_coherent")

    def clutter(c):
        c["clutter"].update(model="sea_git", sea_state=3, polarisation="H")

    def noise(c):
        c["noise"]["model"] = "thermal"
        c["noise"]["parameters"]["power_w"] = smudge.NOISE_W

    return {name: changed(edit) for name, edit in
            [("psf_none", psf_none), ("multipath", multipath), ("doppler", doppler), ("fog", fog),
             ("rain", rain), ("coherent", coherent), ("clutter", clutter), ("noise", noise)]}


def cartesian(power, bin_m, half_m=3000.0, pixels=700):
    """Power per azimuth x range bin -> north-up x/y image (nearest cell)."""
    n_az = power.shape[0]
    v, u = np.mgrid[0:pixels, 0:pixels]
    x = ((u + 0.5) / pixels * 2 - 1) * half_m
    y = -((v + 0.5) / pixels * 2 - 1) * half_m
    az = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
    rb = (np.hypot(x, y) / bin_m).astype(int)
    inside = rb < power.shape[1]
    out = np.zeros((pixels, pixels))
    out[inside] = power[az[inside], rb[inside]]
    return out


def main():
    os.makedirs(coast.OUTPUT_DIR, exist_ok=True)
    land_parts = coast.build_land()
    coast.find_landmarks(land_parts)
    land_targets = coast.make_land_targets(coast.write_land_in_bench_frame(land_parts))
    ship_targets = coast.make_ship_targets()
    for t in ship_targets:
        t["speed_mps"] = SHIP_SPEED_MPS          # only used when doppler is on
    configs, _ = coast.make_configs()
    ships_rcs, land_surf = configs["ships_flat"], configs["land_flat"]
    baseline = copy.deepcopy(land_surf)          # HALO20, SURF, everything off
    everything = ship_targets + land_targets

    pictures = {}
    pictures["M2.1, all switches off"], bin_m = coast.scan_with_bench("baseline", baseline, everything)
    ships_only, _ = coast.scan_with_bench("aspect_rcs_ships", ships_rcs, everything)
    land_only, _ = coast.scan_with_bench("aspect_rcs_land", land_surf, land_targets)
    pictures["aspect_rcs (ships = MATLAB tables)"] = ships_only + land_only
    for name, config in switch_configs(baseline).items():
        pictures[name], _ = coast.scan_with_bench(name, config, everything)

    # numbers: total power and change vs baseline
    base = pictures["M2.1, all switches off"]
    eps = 10 ** (FLOOR_DBW / 10)
    rows = []
    for name, p in pictures.items():
        changed_cells = np.abs(10 * np.log10((p + eps) / (base + eps))) > 1.0
        rows.append((name, 10 * np.log10(p.sum() + 1e-300), 100 * changed_cells.mean()))
        print(f"{name:38s} total {rows[-1][1]:7.1f} dBW   cells changed >1 dB: {rows[-1][2]:5.1f} %", flush=True)
    json.dump([{"switch": n, "total_dBW": round(t, 2), "cells_changed_pct": round(c, 2)} for n, t, c in rows],
              open(os.path.join(coast.OUTPUT_DIR, "summary.json"), "w"), indent=1)

    # pictures: each switch = its PPI (library output) + difference from baseline
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    names = list(pictures)
    fig, axes = plt.subplots(len(names), 2, figsize=(9, 4.4 * len(names)))
    extent = [-3000, 3000, -3000, 3000]
    base_xy = cartesian(base, bin_m)
    for i, name in enumerate(names):
        xy = cartesian(pictures[name], bin_m)
        db = 10 * np.log10(np.maximum(xy, 1e-300)) - FLOOR_DBW
        ax = axes[i, 0]
        im0 = ax.imshow(np.clip(db, 0, 80), cmap="inferno", vmin=0, vmax=80, extent=extent)
        ax.set_title(name, fontsize=10, loc="left")
        ax.set_xticks([]); ax.set_yticks([])
        diff = 10 * np.log10((xy + eps) / (base_xy + eps))
        ax = axes[i, 1]
        im1 = ax.imshow(np.clip(diff, -20, 20), cmap="RdBu_r", vmin=-20, vmax=20, extent=extent)
        ax.set_title("change vs M2.1 reference (red brighter, blue darker)" if i else "M2.1, all switches off (reference)",
                     fontsize=9, loc="left")
        ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(im0, ax=axes[:, 0], shrink=0.15, label="dB above -160 dBW")
    fig.colorbar(im1, ax=axes[:, 1], shrink=0.15, label="dB change")
    fig.suptitle("HALO20 coast, one switch at a time (library output only, 6 km x 6 km, north up)", fontsize=11)
    path = os.path.join(coast.OUTPUT_DIR, "switch_grid.png")
    fig.savefig(path, dpi=70)

    # the full-size PPIs too, for close looking
    for name, p in pictures.items():
        counts = smudge.to_counts(p, FLOOR_DBW)
        coast.save_ppi(counts, bin_m, "Switch test: " + name, "HALO20 coast, library output only, floor -160 dBW",
                       os.path.join(coast.OUTPUT_DIR, "ppi_" + name.split(" ")[0] + ".png"))
    print("wrote", path, flush=True)


if __name__ == "__main__":
    main()
