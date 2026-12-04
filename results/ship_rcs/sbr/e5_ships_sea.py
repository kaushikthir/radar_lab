"""
E5: SBR+PO ship RCS at 76.5 GHz on a flat metal sea (z = 0 = waterline), el 0.5 deg.
8 sectors (centres 0, 45 .. 315 deg from the model +X axis), each the mean sigma of
5 aspects at centre + (-18, -9, 0, 9, 18) deg. Same meshes as the MATLAB tables.
Also: no-sea SBR at the 8 centres, and the folded 0..180 table (port/starboard
averaged) in radar.json "aspect_rcs" format.
Ray spacing: finest of [8, 4, 2, 1, 0.5] lambda that fits ~12 min per ship.
"""
import json
import math
import os
import time

import numpy as np

from sbr import C, Target, sbr

HERE = os.path.dirname(os.path.abspath(__file__))
SHIP_RCS = os.path.join(HERE, "..")
F = 76.5e9
LAM = C / F
EL = 0.5
CENTRES = np.arange(0, 360, 45)
OFFSETS = np.array([-18, -9, 0, 9, 18])
BUDGET_S = 720
SHIPS = {  # name: (stl, IALA X-band class value m^2)
    "commando": ("commando_8m", 3.0),
    "pha": ("pha_80m", 10000.0),
    "dtmb_hull": ("dtmb_152m", 10000.0),
    "fremm": ("fremm_142m", 10000.0),
}


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def main():
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    out = {}
    for name, (stl, iala) in SHIPS.items():
        path = os.path.join(HERE, "meshes", stl + ".stl")
        sea = Target.from_stl(path, sea_z=0.0)
        bare = Target.from_stl(path)
        log(f"=== {name}: {len(bare.n)} triangles, size {bare.size:.1f} m, on a metal sea at z = 0")
        chosen = None
        for mult in (8, 4, 2, 1, 0.5):
            t0 = time.time()
            s = sbr(sea, 45, EL, F, LAM * mult)
            dt = time.time() - t0
            log(f"   az 45 spacing {mult:g} lambda: SBR+sea {db(s[0]):+7.2f} dBsm, {s[2][0]} rays, {dt:.1f} s")
            if dt * 4 * len(CENTRES) * len(OFFSETS) > BUDGET_S or mult == 0.5:
                chosen = mult
                break
        log(f"   using spacing {chosen:g} lambda")
        t0 = time.time()
        sectors, samples, nosea = [], {}, []
        for c in CENTRES:
            vals = []
            for off in OFFSETS:
                az = float((c + off) % 360)
                v = sbr(sea, az, EL, F, LAM * chosen)[0]
                samples[az] = v
                vals.append(v)
            ns = sbr(bare, float(c), EL, F, LAM * chosen)[0]
            nosea.append(ns)
            sectors.append(float(np.mean(vals)))
            log(f"   sector {c:3d}: mean {db(sectors[-1]):+7.2f} dBsm | samples "
                + " ".join(f"{db(v):+6.1f}" for v in vals) + f" | no sea at centre {db(ns):+7.2f}")
        log(f"   40 + 8 runs in {time.time() - t0:.0f} s")
        sec = np.array(sectors)
        folded = [[0, sec[0]], [45, (sec[1] + sec[7]) / 2], [90, (sec[2] + sec[6]) / 2],
                  [135, (sec[3] + sec[5]) / 2], [180, sec[4]]]
        out[name] = {
            "spacing_lambda": chosen, "el_deg": EL, "sea": "flat metal at z = 0 (waterline)",
            "sector_centres_deg": CENTRES.tolist(), "sector_mean_m2": sec.tolist(),
            "sector_mean_dbsm": [db(v) for v in sec], "no_sea_centre_dbsm": [db(v) for v in nosea],
            "samples_m2": {f"{k:g}": v for k, v in samples.items()},
            "folded_table_m2": [[a, round(float(v), 3)] for a, v in folded],
            "median_sector_dbsm": db(float(np.median(sec))), "iala_x_dbsm": db(iala), "iala_x64_dbsm": db(iala * 64),
        }
        json.dump(out, open(os.path.join(HERE, "e5_results.json"), "w"), indent=1)
    log("\nSECTOR MEANS [dBsm], aspect from model +X; el 0.5 deg; metal sea")
    log(f"{'ship':10s} " + " ".join(f"{c:>6d}" for c in CENTRES) + f" {'median':>7s} {'IALA X':>7s} {'IALA x64':>8s}")
    for name, s in out.items():
        log(f"{name:10s} " + " ".join(f"{v:+6.1f}" for v in s["sector_mean_dbsm"])
            + f" {s['median_sector_dbsm']:+7.1f} {s['iala_x_dbsm']:+7.1f} {s['iala_x64_dbsm']:+8.1f}")
    log("\nFOLDED TABLES for radar.json (aspect 0..180 from +X, m^2):")
    for name, s in out.items():
        log(f'   "{name}": {json.dumps(s["folded_table_m2"])}')
    open(os.path.join(HERE, "e5_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
