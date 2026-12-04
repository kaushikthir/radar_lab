"""
E4: validate the sea plane. A vertical metal plate (width w, height h) standing on a flat
metal sea, radar broadside at grazing angle theta, forms a 90 deg dihedral with the sea:
    sigma = 16 pi w^2 h^2 cos^2(theta) / lambda^2    (both bounce paths, equal length)
Without the sea the same plate is nearly invisible at grazing angles (tilted 90 - theta
from... no: its normal is horizontal, so only its PO sidelobe remains).
"""
import math
import os

import numpy as np

from sbr import C, Target, sbr

HERE = os.path.dirname(os.path.abspath(__file__))
F = 76.5e9
LAM = C / F


def plate(w, h):
    """Vertical plate in the x = 0 plane, facing +x, bottom edge on z = 0."""
    P = np.array([[0, -w / 2, 0], [0, w / 2, 0], [0, w / 2, h], [0, -w / 2, h]], float)
    return P[[[0, 1, 2], [0, 2, 3]]]


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def main():
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    log(f"76.5 GHz, radar broadside (az 0) at grazing angle theta. [dBsm]")
    log(f"{'plate w x h':12s} {'theta':>6s} {'exact dihedral':>14s} {'SBR+sea':>8s} {'diff':>6s} "
        f"{'no sea':>8s} {'rays':>8s} spacing")
    for w, h in ((1.0, 1.0), (2.0, 0.5)):
        tris = plate(w, h)
        with_sea = Target(tris, sea_z=0.0)
        no_sea = Target(tris)
        for theta in (0.5, 2.0, 5.0):
            exact = 16 * math.pi * w ** 2 * h ** 2 * math.cos(math.radians(theta)) ** 2 / LAM ** 2
            for div in (1, 2):
                s = sbr(with_sea, 0, theta, F, LAM / div)
                n = sbr(no_sea, 0, theta, F, LAM / div)
                log(f"{w:g} x {h:g} m    {theta:6.1f} {db(exact):+14.2f} {db(s[0]):+8.2f} "
                    f"{db(s[0]) - db(exact):+6.2f} {db(n[0]):+8.2f} {s[2][0]:8d} lambda/{div}")
    open(os.path.join(HERE, "e4_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
