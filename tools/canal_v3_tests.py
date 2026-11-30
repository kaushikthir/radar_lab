"""
Radar tests on the user's canal scene v3 (assets/worlds/canal_v3, built from the v3 page).
The page holds the geometry as base64 float32 triangles, x east / y north from the
radar, z up from the water, plus the radar height. This script takes it out, writes
one STL per group in the bench frame and runs HALO20 and MAS10 (same configs as
tools/canal_scene.py) on these variants:

  full        every group as in the page
  no_flat     without the flat ground and path markings (SURF over-brightens flat ground
              seen at grazing; this shows how much of the picture that is)
  no_trees    no_flat without any trees (casuarinas, understory, rain trees, overhangs)
  no_rail     no_flat without railing, parapet, lamps, benches and fences
  trees_only  only the trees
  ground_gamma   full, with the lab ground add-on (LAB-GROUND) on the flat parts:
                 constant-gamma brightness only (gamma -25 dB [assumed])
  ground_fixed   full, LAB-GROUND with constant gamma AND each ground hit spread over
                 the ground its ray covers (the ring fix)
  footprint      full, with LAB-FOOTPRINT on (numerical_sampling.footprint_spread): each hit
                 spread over the range its ray patch covers (the general ring fix, no names)
  Use --only ground / --only footprint to scan just those variants (full and no_flat are
  loaded from their existing runs).

    python3 tools/canal_v3_tests.py [--spot capture|platform] [--redraw]

Radar spots (metres east/north of the page origin = platform centre):
  capture   (25.13, -203.08): estimated from the Simrad capture (Downloads/1000060933.jpg)
            by laying the canal outline over it: on the west wall walkway 0.5 m behind
            the wall face, near section S10, about 250 m south of the dam (world 44.5, -249.7;
            1.413584 N, 103.914607 E); spoke centre at pixel (474, 259), on the wall line;
            screen north-up at about 1.15 m per pixel (= 1/4 NM range scale) [estimated]
  platform  (0, 0): the platform centre, as the page draws it
Output: results/canal/v3_tests_<spot>/
"""

import base64
import json
import os
import sys

import numpy as np
from PIL import Image, ImageDraw

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canal_scene as S           # noqa: E402  configs, scan, PPI helpers
import halo20_coast as C          # noqa: E402
import halo20_look as smudge      # noqa: E402
import wiki_ppi                   # noqa: E402
import scenes                     # noqa: E402  assets/scenes, assets/worlds

SPOT = sys.argv[sys.argv.index("--spot") + 1] if "--spot" in sys.argv else "capture"
SCENE = "canal_v3_" + SPOT                 # assets/scenes/canal_v3_<spot>.json
OUT = os.path.join(S.OUT, "v3_tests_" + SPOT)
TAGS = scenes.world_tags("canal_v3")
FLAT = {n for n, t in TAGS.items() if "flat" in t}
TREES = {n for n, t in TAGS.items() if "trees" in t}
RAIL = {n for n, t in TAGS.items() if "rail" in t}


def variants(names):
    names = set(names)
    no_flat = names - FLAT
    v = {"full": names, "no_flat": no_flat, "no_trees": no_flat - TREES,
         "no_rail": no_flat - RAIL, "trees_only": names & TREES,
         "ground_gamma": names, "ground_fixed": names, "footprint": names}
    if "--only" in sys.argv:
        only = sys.argv[sys.argv.index("--only") + 1]
        v = {k: x for k, x in v.items() if k.startswith(only) or k in ("full", "no_flat")}
    return v


GROUND_GAMMA_DB = -25.0     # [assumed] textbook low-grazing land / concrete: -20 to -30 dB


def with_ground(cfg, v, names):
    """LAB-GROUND settings for the ground variants (lab library only)."""
    import copy
    cfg = copy.deepcopy(cfg)
    if v == "footprint":
        cfg["numerical_sampling"]["footprint_spread"] = True
    if v.startswith("ground"):
        cfg["ground"] = {"enabled": True, "object_names": sorted(FLAT & set(names)),
                         "gamma_db": GROUND_GAMMA_DB, "spread": v == "ground_fixed", "max_spread_m": 100.0}
    return cfg


def main():
    os.makedirs(OUT, exist_ok=True)
    sc = scenes.load(SCENE)
    S.OUT, S.RADAR_HEIGHT_M = OUT, sc["radar"]["height_m"]      # scan() writes runs under S.OUT
    S.RADAR_XY = (S.RADAR_XY[0] + sc["radar"]["east"], S.RADAR_XY[1] + sc["radar"]["north"])  # for the PPI labels
    targets_all = {t["name"]: t for t in scenes.world_targets(SCENE)}
    groups = list(targets_all)
    print("scene", SCENE, "radar height", S.RADAR_HEIGHT_M, "m;", len(groups), "groups (assets/worlds/canal_v3)")
    cfgs = S.configs()
    rows, pics = [], {}
    for v, keep in variants(groups).items():
        targets = [targets_all[n] for n in sorted(keep)]
        for band, (cfg, floor) in cfgs.items():
            name = f"{band}_{v}"
            only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
            redo = "--redraw" in sys.argv or (only is not None and not v.startswith(only))
            p, bin_m = S.load_run(name) if redo else S.scan(name, with_ground(cfg, v, groups), targets)
            counts = smudge.to_counts(p, floor)
            path = os.path.join(OUT, f"ppi_{name}.jpg")
            wiki_ppi.save(counts, bin_m, S.labels(), path, range_max=500.0, ring_step_m=100.0)
            pics[(band, v)] = path
            db = 10 * np.log10(np.maximum(p, 1e-30))
            # far (east) bank band: bearings 45-160 deg, cells 20 dB above the floor
            n_az = p.shape[0]
            sector = db[int(45 / 360 * n_az):int(160 / 360 * n_az)]
            r = np.arange(p.shape[1]) * bin_m
            depth = [np.ptp(r[row > floor + 20]) if (row > floor + 20).sum() > 1 else 0.0 for row in sector]
            rows.append({"band": band, "variant": v, "total_dBW": round(float(10 * np.log10(p.sum())), 1),
                         "cells_above_floor": int((counts > 0).sum()),
                         "east_band_depth_m_median": round(float(np.median(depth)), 1)})
            print(rows[-1], flush=True)
    only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
    json.dump(rows, open(os.path.join(OUT, "summary.json" if only is None else f"summary_{only}.json"), "w"), indent=1)
    order = list(variants(groups))
    only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
    grid(pics, order, "v3_tests_grid.jpg" if only is None else f"{only}_grid.jpg")


def grid(pics, order, fname="v3_tests_grid.jpg", size=420):
    """One row per band, one column per variant."""
    bands = ["halo20", "mas10"]
    img = Image.new("RGB", (size * len(order), size * 2 + 60), "white")
    d = ImageDraw.Draw(img)
    for j, v in enumerate(order):
        d.text((j * size + 10, 8), v, fill="black", font=wiki_ppi._font(20))
        for i, b in enumerate(bands):
            img.paste(Image.open(pics[(b, v)]).resize((size, size)), (j * size, 40 + i * (size + 10)))
    for i, b in enumerate(bands):
        d.text((4, 44 + i * (size + 10)), "HALO20 (X-band)" if b == "halo20" else "MAS10 (W-band)",
               fill="white", font=wiki_ppi._font(18))
    img.save(os.path.join(OUT, fname), quality=90)


if __name__ == "__main__":
    main()
