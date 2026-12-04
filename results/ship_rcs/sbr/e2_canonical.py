"""
E2: SBR+PO on the five canonical shapes at 76.5 GHz vs exact values
(the same shapes where SURF was 9-68 dB off; results/canonical_shapes_rcs_check).
Shapes face +x; radar at az 0, el 0 (front-on / on-axis / side-on).
"""
import math
import os
import time

from sbr import C, Target, sbr

HERE = os.path.dirname(os.path.abspath(__file__))
SHAPES = os.path.join(HERE, "..", "..", "..", "assets", "models", "shapes")
F = 76.5e9
LAM = C / F

EXACT = {  # name: (file, exact m^2, formula, SURF result dBsm from the earlier study)
    "sphere r 0.25 m": ("sphere_r0.25.stl", math.pi * 0.25 ** 2, "pi a^2", -16.3),
    "disc r 0.25 m, face-on": ("disc_r0.25.stl", 4 * math.pi * (math.pi * 0.25 ** 2) ** 2 / LAM ** 2,
                               "4 pi A^2 / lambda^2", -6.6),
    "cylinder r 0.1 x 0.5 m, side-on": ("cylinder_r0.1_h0.5.stl", 2 * math.pi * 0.1 * 0.5 ** 2 / LAM,
                                        "2 pi a L^2 / lambda", -21.3),
    "dihedral 0.5 m plates, on axis": ("dihedral_0.5.stl", 8 * math.pi * 0.5 ** 4 / LAM ** 2,
                                       "8 pi a^2 b^2 / lambda^2", -16.8),
    "trihedral 0.5 m square, on axis": ("trihedral_square_0.5.stl", 12 * math.pi * 0.5 ** 4 / LAM ** 2,
                                        "12 pi a^4 / lambda^2", -16.2),
}


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def main():
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    log(f"76.5 GHz, lambda {LAM * 1e3:.3f} mm. SBR+PO with exact footprints. [dBsm]")
    log(f"{'shape':34s} {'exact':>7s} {'SBR l':>7s} {'SBR l/2':>8s} {'diff':>6s} {'1st-hit PO':>10s} "
        f"{'old SURF':>8s}  rays(l/2)  time")
    for name, (fname, exact, formula, surf) in EXACT.items():
        target = Target.from_stl(os.path.join(SHAPES, fname))
        t0 = time.time()
        s1 = sbr(target, 0, 0, F, LAM)
        s2 = sbr(target, 0, 0, F, LAM / 2)
        log(f"{name:34s} {db(exact):+7.1f} {db(s1[0]):+7.1f} {db(s2[0]):+8.1f} {db(s2[0]) - db(exact):+6.1f} "
            f"{db(s2[1]):+10.1f} {surf:+8.1f}  {s2[2][0]:8d}  {time.time() - t0:.1f}s   ({formula}, "
            f"{len(target.n)} tris, bounces {list(s2[2][:4])})")
    open(os.path.join(HERE, "e2_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
