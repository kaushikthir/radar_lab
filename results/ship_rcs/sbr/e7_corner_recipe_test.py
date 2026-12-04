"""
E7: the aspect-table recipe (E6) on the Navtech corner reflector, where answers are known.
  A. Same recipe as the commando: 8 sectors x 8 samples (none on a sector centre), W-band,
     el 35.26 deg, two ray spacings.
  B. Angle by angle vs MATLAB full-wave MoM at X-band (az 25..65, el 35.26): checks the
     variation with aspect, not just the peak.
  C. On axis (az 45) vs Navtech 4 pi L^4 / (3 lambda^2) at W-band.
"""
import csv
import math
import os

import numpy as np

from sbr import C, Target, sbr

HERE = os.path.dirname(os.path.abspath(__file__))
L = 0.09786
EL = math.degrees(math.asin(1 / math.sqrt(3)))
V = np.array([[0, 0, 0], [L, 0, 0], [0, L, 0], [0, 0, L]], float)
TARGET = Target(V[np.array([[0, 1, 2], [0, 2, 3], [0, 3, 1]])])
CENTRES = np.arange(0, 360, 45)
OFFSETS = (np.arange(8) - 3.5) * 45 / 8


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def main():
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    fw, fx = 76.5e9, 9.5e9
    lw, lx = C / fw, C / fx

    log("A. Recipe at W-band (76.5 GHz), el 35.26: sector means [dBsm]")
    log(f"{'sector':>7s} {'lambda/10':>10s} {'lambda/20':>10s} {'diff':>6s}")
    for c in CENTRES:
        m = [np.mean([sbr(TARGET, float((c + o) % 360), EL, fw, lw / div)[0] for o in OFFSETS])
             for div in (10, 20)]
        log(f"{c:7d} {db(m[0]):+10.1f} {db(m[1]):+10.1f} {db(m[1]) - db(m[0]):+6.1f}")

    log("\nB. Angle by angle vs MATLAB MoM (full-wave), X-band 9.5 GHz, el 35.26 [dBsm]")
    path = os.path.join(HERE, "..", "corner_reflector_check", "X-band_MoM.csv")
    mom = [(float(a), float(s)) for a, s in list(csv.reader(open(path)))[1:]]
    log(f"{'az':>5s} {'MoM':>7s} {'SBR+PO':>7s} {'diff':>6s}")
    diffs = []
    for az, s_mom in mom:
        s = sbr(TARGET, az, EL, fx, lx / 20)[0]
        diffs.append(db(s) - db(s_mom))
        log(f"{az:5.0f} {db(s_mom):+7.2f} {db(s):+7.2f} {diffs[-1]:+6.2f}")
    log(f"   mean |diff| {np.mean(np.abs(diffs)):.2f} dB, max |diff| {np.max(np.abs(diffs)):.2f} dB")

    th = 4 * math.pi * L ** 4 / (3 * lw ** 2)
    s = sbr(TARGET, 45, EL, fw, lw / 20)[0]
    log(f"\nC. On axis, W-band: SBR+PO {s:.2f} m^2 ({db(s):+.2f} dBsm) vs Navtech {th:.2f} m^2 "
        f"({db(th):+.2f}) -> {db(s) - db(th):+.2f} dB")
    open(os.path.join(HERE, "e7_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
