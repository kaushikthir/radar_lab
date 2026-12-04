"""Sample experiment: Navtech corner reflector RCS with SBR+PO, fine rays (lambda/20)."""
import math
import os
import time

import numpy as np

from sbr import C, Target, sbr

HERE = os.path.dirname(os.path.abspath(__file__))
L = 0.09786
EL = math.degrees(math.asin(1 / math.sqrt(3)))
V = np.array([[0, 0, 0], [L, 0, 0], [0, L, 0], [0, 0, L]], float)
TRIS = V[np.array([[0, 1, 2], [0, 2, 3], [0, 3, 1]])]


def main():
    target = Target(TRIS)
    lines = []
    log = lambda m: (print(m, flush=True), lines.append(m))
    for band, f in (("X", 9.5e9), ("W", 76.5e9)):
        lam = C / f
        th = 4 * math.pi * L ** 4 / (3 * lam ** 2)
        t0 = time.time()
        s, po, counts = sbr(target, 45, EL, f, lam / 20)
        log(f"{band}-band {f / 1e9:g} GHz: SBR+PO {s:.4g} m2 ({10 * math.log10(s):+.2f} dBsm) | "
            f"Navtech theory {th:.4g} m2 ({10 * math.log10(th):+.2f} dBsm) | diff {10 * math.log10(s / th):+.2f} dB | "
            f"first-hit PO only {po:.3g} m2 | rays launched-and-hitting per bounce {list(counts[:4])} | "
            f"{time.time() - t0:.2f} s")
    open(os.path.join(HERE, "corner_sample_results.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
