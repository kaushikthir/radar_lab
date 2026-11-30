"""
The coast scene (tools/halo20_coast.py) at simulator version M1, HALO20 settings.

    python3 tools/coast_m1.py

M1 (Radar Lab Wiki, version ladder) = the lab's V0 baseline (CONFIG_NOTES.md "V0"):
  first-hit rays, flat (constant) beam, every surface the same
  (scattering_model "constant_rcs", sigma_base 10 m2 per full beam), each echo a
  sharp dot in one range cell (psf "none"), powers summed, no noise.
  Not available in M1: SURF, range blur, aspect RCS, multipath, coherent.
  So ships and land use the same scattering and need only ONE run.

Runs (each one rotation, HALO20 values from tools/halo20_ppi.py):
  m1         M1, no add-ons
  m1_noise   M1 + receiver noise add-on (library "thermal", mean 1.27e-15 W,
             the same HALO20 noise level as halo20_look.py: kT F / tau, F 5 dB
             [Navico], tau 10 us [assumed])
Pictures use the same display floor as the other coast pictures (10 dB below
the noise mean), so they can be compared directly.

Pictures are drawn in the Radar Lab Wiki style (tools/wiki_ppi.py): no panel,
no circles, short labels, 1 km rings. --redraw redraws from the saved runs
without running the bench again.

Output: results/coast_scene/halo20/coast_m1/ (ppi_m1.jpg, ppi_m1_noise.jpg,
closeups.png with the existing "before" picture for comparison).
Nothing in tools/halo20_coast.py or its outputs is changed.
"""

import copy
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_coast as coast      # noqa: E402  the scene, bench runner, picture helpers
import halo20_look as smudge      # noqa: E402  noise level and power -> counts
import halo20_ppi as halo20_setup  # noqa: E402  HALO20 radar values
import wiki_ppi                   # noqa: E402  wiki-style PPI picture

COAST_OUTPUT = coast.OUTPUT_DIR                      # existing coast results (for the "before" comparison)
coast.OUTPUT_DIR = os.path.join(halo20_setup.OUT, "coast_m1")
coast.GEOMETRY_DIR = os.path.join(coast.OUTPUT_DIR, "geom")


def m1_config():
    """HALO20 values with the M1 (V0) modelling choices."""
    config = halo20_setup.halo20(halo20_setup.load_jsonc(halo20_setup.BASE))
    config["name"] = "HALO20, simulator version M1 (V0 baseline)"
    config["numerical_sampling"]["max_rays_per_azimuth"] = 60000          # same as the other coast runs
    config["antenna"]["model"] = "constant"                               # flat 4.9 x 25 deg beam
    config["simulation_assumptions"].update(scattering_model="constant_rcs", constant_rcs_m2=10.0)
    config["measurement"].update(model="direct", phase=False, accumulation="sum", psf="none")
    config["noise"]["model"] = "none"
    config["clutter"]["model"] = "none"
    for addon in ("weather", "doppler", "multipath"):
        config[addon]["enabled"] = False
    return config


# short label and pixel offset of the text from the feature, as in the wiki picture
SHIP_LABELS = {"commando": ("commando", (-58, -20)), "fremm": ("FREMM", (80, 0)),
               "pha": ("PHA", (59, 33)), "dtmb_hull": ("DTMB", (-29, -55))}
LAND_LABELS = {"cliff headland": ("headland", (-50, -22)), "breakwater": ("breakwater", (58, -24)),
               "beach": ("beach", (0, 0)), "island": ("island", (73, 13))}


def wiki_labels():
    labels = [(SHIP_LABELS[s[3]][0], s[5], s[6], "ship", SHIP_LABELS[s[3]][1])
              for s in coast.SHIPS if s[3] in SHIP_LABELS]
    labels += [(LAND_LABELS[name][0], r, b, "land", LAND_LABELS[name][1])
               for name, r, b in coast.LANDMARKS if name in LAND_LABELS]
    return labels


def load_run(name):
    d = os.path.join(coast.OUTPUT_DIR, "runs", name)
    return np.load(os.path.join(d, "power_000.npy")).astype(float), json.load(open(os.path.join(d, "meta.json")))["bin_m"]


def main():
    os.makedirs(coast.OUTPUT_DIR, exist_ok=True)
    land_parts = coast.build_land()
    coast.find_landmarks(land_parts)

    m1 = m1_config()
    m1_noise = copy.deepcopy(m1)
    m1_noise["noise"]["model"] = "thermal"
    m1_noise["noise"]["parameters"]["power_w"] = smudge.NOISE_W

    if "--redraw" in sys.argv:
        power_m1, bin_m = load_run("m1")
        power_m1_noise, _ = load_run("m1_noise")
    else:
        targets = coast.make_ship_targets() + coast.make_land_targets(coast.write_land_in_bench_frame(land_parts))
        power_m1, bin_m = coast.scan_with_bench("m1", m1, targets)
        power_m1_noise, _ = coast.scan_with_bench("m1_noise", m1_noise, targets)

    floor_dbw = 10 * np.log10(smudge.NOISE_W) - 10
    counts = {"M1": smudge.to_counts(power_m1, floor_dbw),
              "M1 + noise": smudge.to_counts(power_m1_noise, floor_dbw)}
    labels = wiki_labels()
    wiki_ppi.save(counts["M1"], bin_m, labels, os.path.join(coast.OUTPUT_DIR, "ppi_m1.jpg"))
    wiki_ppi.save(counts["M1 + noise"], bin_m, labels, os.path.join(coast.OUTPUT_DIR, "ppi_m1_noise.jpg"))

    # existing "before" picture (M2.1-style: SURF land, MATLAB-table ships, Hann blur) for comparison
    before = os.path.join(COAST_OUTPUT, "runs")
    if os.path.exists(os.path.join(before, "ships_flat", "power_000.npy")):
        power_before = sum(np.load(os.path.join(before, r, "power_000.npy")).astype(float)
                           for r in ("ships_flat", "land_flat"))
        counts = {"before (M2.1 + RCS tables)": smudge.to_counts(power_before, floor_dbw), **counts}
    coast.save_closeups(counts, bin_m)

    for name, c in counts.items():
        lit = (c > 0).sum()
        print(f"{name:28s} cells above floor {lit:8d}  brightest {c.max() * 0.5:5.1f} dB above floor", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
