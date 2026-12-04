"""
E6: is an SBR aspect table worth doing? One ship (commando), no sea, el 0.5 deg, 76.5 GHz.
8 sectors (centres 0..315 from +X), 8 samples each at +-2.8, 8.4, 14.1, 19.7 deg
(none on the exact broadside flash). Run at two ray spacings to check convergence.
Pass: sector means agree within ~1-2 dB between spacings, sensible shape, plausible level.
"""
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
OFFSETS = (np.arange(8) - 3.5) * 45 / 8          # -19.7 .. +19.7, step 5.625
IALA_X, IALA_W = 3.0, 192.0                     # class 2 (inshore boats), Navtech x64


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def main():
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    t = Target.from_stl(os.path.join(HERE, "meshes", "commando_8m.stl"))
    res = {}
    for div in (1, 2):
        t0 = time.time()
        sec = []
        for c in CENTRES:
            vals = [sbr(t, float((c + o) % 360), EL, F, LAM / div)[0] for o in OFFSETS]
            sec.append(np.mean(vals))
        res[div] = np.array(sec)
        log(f"spacing lambda/{div}: done in {time.time() - t0:.0f} s")
    log("\ncommando, no sea, el 0.5 deg, 76.5 GHz. Sector means [dBsm], aspect from +X (bow = -X):")
    log(f"{'sector':>7s} {'lambda':>8s} {'lambda/2':>9s} {'diff':>6s}")
    for i, c in enumerate(CENTRES):
        a, b = db(res[1][i]), db(res[2][i])
        log(f"{c:7d} {a:+8.1f} {b:+9.1f} {b - a:+6.1f}")
    med = db(float(np.median(res[2])))
    log(f"median (lambda/2) {med:+.1f} dBsm = {10 ** (med / 10):.0f} m^2 | IALA class 2: X {IALA_X} m^2 "
        f"({db(IALA_X):+.1f}), Navtech x64 {IALA_W} m^2 ({db(IALA_W):+.1f})")
    log(f"max |diff| between spacings: {np.max(np.abs([db(a) - db(b) for a, b in zip(res[1], res[2])])):.1f} dB")
    open(os.path.join(HERE, "e6_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
