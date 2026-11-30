"""
HALO20 coast: the same "realistic" picture with and without coherent summing.

    python3 tools/coherent_compare.py      (run tools/halo20_coast.py first)

Only ONE thing differs between the two pictures:
  coherent      echoes in a range cell are added as waves (with phase), then
                squared -> they can reinforce or cancel -> speckle
  not coherent  echoes are added as powers -> no speckle
Everything else is the same: 2.4 deg narrow beam in the library, then the same
Python azimuth blur (to the 4.9 deg soft beam), the same noise (same seed),
the same display floor.

The coherent runs are reused from results/coast_scene/halo20/coast/runs/ships_coh
and land_coh. The two not-coherent runs are new.
Output: results/coast_scene/halo20/coast/coherent_compare/
"""

import copy
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_coast as coast      # noqa: E402
import halo20_look as smudge      # noqa: E402

COAST_RUNS = os.path.join(coast.OUTPUT_DIR, "runs")
coast.OUTPUT_DIR = os.path.join(coast.OUTPUT_DIR, "coherent_compare")   # new runs and pictures go here


def load_power(run_name):
    run_dir = os.path.join(COAST_RUNS, run_name)
    power = np.load(os.path.join(run_dir, "power_000.npy")).astype(float)
    return power, json.load(open(os.path.join(run_dir, "meta.json")))["bin_m"]


def not_coherent(config):
    """The coherent config with only the coherent part switched off."""
    config = copy.deepcopy(config)
    config["measurement"].update(model="direct", phase=False, accumulation="sum", psf="hann")
    return config


def speckle_stats(power, bin_m, noise_w):
    """Over cells where land/ships are much stronger than the noise:
    mean power, and contrast = std / mean (about 1 for full speckle, 0 for smooth)."""
    strong = power > 100 * noise_w
    values = power[strong]
    return values.mean(), values.std() / values.mean(), int(strong.sum())


def main():
    os.makedirs(coast.OUTPUT_DIR, exist_ok=True)
    land_parts = coast.build_land()
    coast.find_landmarks(land_parts)
    land_targets = coast.make_land_targets(coast.write_land_in_bench_frame(land_parts))
    ship_targets = coast.make_ship_targets()
    configs, missing = coast.make_configs()

    # coherent (existing runs) and not coherent (new runs), same everything else
    ships_coh, bin_m = load_power("ships_coh")
    land_coh, _ = load_power("land_coh")
    ships_inc, _ = coast.scan_with_bench("ships_not_coherent", not_coherent(configs["ships_coh"]),
                                         ship_targets + land_targets)
    land_inc, _ = coast.scan_with_bench("land_not_coherent", not_coherent(configs["land_coh"]), land_targets)

    beam_blur, _ = smudge.sub_kernel()
    noise = np.random.default_rng(11).exponential(smudge.NOISE_W, ships_coh.shape)   # same noise for both
    pictures = {
        "not coherent": smudge.spread(ships_inc + land_inc, beam_blur) + noise,
        "coherent": smudge.spread(ships_coh + land_coh, beam_blur) + noise,
    }

    floor_dbw = 10 * np.log10(smudge.NOISE_W) - 10
    subtitle = "HALO20 lab; same beam blur, noise and floor; only the coherent sum differs"
    counts = {}
    for name, power in pictures.items():
        counts[name] = smudge.to_counts(power, floor_dbw)
        coast.save_ppi(counts[name], bin_m, f"Coast, realistic look, {name}", subtitle,
                       os.path.join(coast.OUTPUT_DIR, f"ppi_{name.replace(' ', '_')}.png"))
        mean_w, contrast, n = speckle_stats(power, bin_m, smudge.NOISE_W)
        print(f"{name:13s} strong cells {n:7d}  mean power {10 * np.log10(mean_w):6.1f} dBW  "
              f"speckle contrast (std/mean) {contrast:.2f}", flush=True)
    coast.save_closeups(counts, bin_m)
    print("wrote", coast.OUTPUT_DIR, flush=True)


if __name__ == "__main__":
    main()
