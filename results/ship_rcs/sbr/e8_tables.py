"""
E8: aspect RCS tables for radar.json, recipe validated in E6 (commando) and E7 (corner reflector).
SBR+PO, perfect metal, no sea, el 0.5 deg, 76.5 GHz, meshes from ./meshes (cut at the waterline).
8 sectors (centres 0..315 deg from the model +X axis), each the mean of 8 aspects at
+-2.8, 8.4, 14.1, 19.7 deg (none on a broadside flash). Main ray spacing + a coarser check.
Folded table: aspect 0..180 from +X, port and starboard sectors averaged.
"""
import json
import math
import os
import time

import numpy as np

from sbr import C, Target, sbr

HERE = os.path.dirname(os.path.abspath(__file__))
F = 76.5e9
LAM = C / F
EL = 0.5
CENTRES = np.arange(0, 360, 45)
OFFSETS = (np.arange(8) - 3.5) * 45 / 8
SHIPS = {  # name: (stl, main spacing [lambda], check spacing [lambda], IALA X-band class m^2)
    "commando": ("commando_8m", 0.5, 1.0, 3.0),
    "dtmb_hull": ("dtmb_152m", 4.0, 8.0, 10000.0),
    "pha": ("pha_80m", 4.0, 8.0, 10000.0),
    "fremm": ("fremm_142m", 4.0, 8.0, 10000.0),
}


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def sectors(target, mult):
    return np.array([np.mean([sbr(target, float((c + o) % 360), EL, F, LAM * mult)[0] for o in OFFSETS])
                     for c in CENTRES])


def main():
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    out = {}
    for name, (stl, main_sp, check_sp, iala) in SHIPS.items():
        t0 = time.time()
        target = Target.from_stl(os.path.join(HERE, "meshes", stl + ".stl"))
        main = sectors(target, main_sp)
        check = sectors(target, check_sp)
        diff = [db(a) - db(b) for a, b in zip(main, check)]
        folded = [[0, main[0]], [45, (main[1] + main[7]) / 2], [90, (main[2] + main[6]) / 2],
                  [135, (main[3] + main[5]) / 2], [180, main[4]]]
        table = [[a, float(f"{v:.4g}")] for a, v in folded]
        out[name] = {"table_m2": table, "sector_centres_deg": CENTRES.tolist(),
                     "sector_mean_dbsm": [db(v) for v in main], "check_diff_db": diff,
                     "spacing_lambda": main_sp, "check_spacing_lambda": check_sp,
                     "median_m2": float(np.median(main)), "iala_x_m2": iala, "iala_x64_m2": iala * 64}
        log(f"=== {name} ({time.time() - t0:.0f} s): sectors [dBsm] "
            + " ".join(f"{c}:{db(v):+.1f}" for c, v in zip(CENTRES, main))
            + f" | max |diff| vs {check_sp:g} lambda: {max(abs(d) for d in diff):.1f} dB"
            + f" | median {np.median(main):.3g} m2 (IALA X {iala:g}, x64 {iala * 64:g})")
        log(f'    "{name}": {json.dumps(table)},')
        json.dump(out, open(os.path.join(HERE, "e8_tables.json"), "w"), indent=1)
    open(os.path.join(HERE, "e8_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
