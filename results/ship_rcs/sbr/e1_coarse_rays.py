"""
E1: can rays be coarse? Point patches vs exact footprints, spacing lambda/10 .. 5 lambda.

Tests (W-band 76.5 GHz and X-band 9.5 GHz):
  corner reflector straight in: theory 4 pi L^4 / (3 lambda^2)
  0.1 m plate tilted theta from face-on (exact PO):
      sigma = 4 pi A^2/lambda^2 cos^2(theta) [sin(k a sin theta) / (k a sin theta)]^2
"""
import math
import os
import time

import numpy as np

from sbr import C, Target, direction, sbr

HERE = os.path.dirname(os.path.abspath(__file__))
L = 0.09786
EL = math.degrees(math.asin(1 / math.sqrt(3)))
V = np.array([[0, 0, 0], [L, 0, 0], [0, L, 0], [0, 0, L]], float)
CORNER = V[np.array([[0, 1, 2], [0, 2, 3], [0, 3, 1]])]
DIVS = [10, 5, 2, 1, 0.5, 0.2]       # spacing = lambda / div  (0.2 -> 5 lambda)


def plate_tilted(a, theta_deg):
    """a x a plate in the xz-plane rotated theta about z; radar along +y at az 90, el 0."""
    t = math.radians(theta_deg)
    nrm = np.array([-math.sin(t), math.cos(t), 0.0])
    w = np.array([math.cos(t), math.sin(t), 0.0])
    zz = np.array([0, 0, 1.0])
    P = [(-w - zz) * a / 2, (w - zz) * a / 2, (w + zz) * a / 2, (-w + zz) * a / 2]
    return np.array([[P[0], P[1], P[2]], [P[0], P[2], P[3]]]), nrm


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def main():
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    corner = Target(CORNER)
    for band, f in (("W", 76.5e9), ("X", 9.5e9)):
        lam = C / f
        k = 2 * math.pi / lam
        th = 4 * math.pi * L ** 4 / (3 * lam ** 2)
        log(f"=== {band}-band {f / 1e9:g} GHz, lambda {lam * 1e3:.3f} mm")
        log(f"Corner reflector, theory {th:.4g} m2 ({db(th):+.2f} dBsm). diff vs theory [dB]:")
        log("   spacing         point-patch    exact-footprint   rays")
        for div in DIVS:
            sp = lam / div
            t0 = time.time()
            sp_pt = sbr(corner, 45, EL, f, sp, footprint=False)
            sp_fp = sbr(corner, 45, EL, f, sp, footprint=True)
            log(f"   {'lambda/' + str(div) if div >= 1 else str(round(1 / div)) + ' lambda':12s}"
                f"  {db(sp_pt[0]) - db(th):+8.2f}       {db(sp_fp[0]) - db(th):+8.2f}        "
                f"{sp_fp[2][0]:7d}  ({time.time() - t0:.1f} s)")
        for theta in (2, 10, 30):
            tris, _ = plate_tilted(0.1, theta)
            plate = Target(tris)
            A = 0.01
            x = k * 0.1 * math.sin(math.radians(theta))
            th_p = 4 * math.pi * A ** 2 / lam ** 2 * math.cos(math.radians(theta)) ** 2 * (math.sin(x) / x) ** 2
            log(f"Plate 0.1 m tilted {theta} deg, exact PO {th_p:.4g} m2 ({db(th_p):+.2f} dBsm). sim [dBsm]:")
            log("   spacing         point-patch    exact-footprint")
            for div in DIVS:
                sp = lam / div
                r_pt = sbr(plate, 90, 0, f, sp, footprint=False)[0]
                r_fp = sbr(plate, 90, 0, f, sp, footprint=True)[0]
                log(f"   {'lambda/' + str(div) if div >= 1 else str(round(1 / div)) + ' lambda':12s}"
                    f"  {db(r_pt):+8.2f}       {db(r_fp):+8.2f}")
    open(os.path.join(HERE, "e1_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
