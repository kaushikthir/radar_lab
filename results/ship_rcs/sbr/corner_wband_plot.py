"""W-band-only corner reflector plot: SBR+PO, its first-hit PO, MATLAB PO, and Navtech theory (76.5 GHz)."""
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C = 299792458.0
L = 0.09786
THEORY = 4 * math.pi * L ** 4 / (3 * (C / 76.5e9) ** 2)


def rows(path):
    return list(csv.DictReader(open(path)))


def db(v):
    return 10 * np.log10(np.maximum(np.asarray(v, float), 1e-30))


sweep = rows(os.path.join(HERE, "..", "sbr_corner_check", "sweep.csv"))
az = [float(r["az_deg"]) for r in sweep]
matlab = rows(os.path.join(HERE, "..", "corner_reflector_check", "W-band_PO.csv"))
fig, ax = plt.subplots(figsize=(11, 5.5))
ax.axhline(db(THEORY), ls="--", color="k", alpha=0.6, label=f"Navtech theory {THEORY:.1f} m$^2$")
ax.plot(az, db([r["W_sbr_m2"] for r in sweep]), color="tab:red", lw=2.2, label="SBR+PO (all bounces)")
ax.plot(az, db([r["W_po_m2"] for r in sweep]), ":", color="tab:red", label="first bounce only (= PO)")
ax.plot([float(r["az_deg"]) for r in matlab], db([r["sigma_m2"] for r in matlab]), "o", ms=3, color="tab:blue",
        alpha=0.7, label="MATLAB PO")
ax.set(xlabel="azimuth [deg] (45 = straight into the corner)", ylabel="RCS [dBsm]", ylim=(-70, 25),
       title="Corner reflector at 76.5 GHz (L = 97.86 mm, el 35.26°): only the bounces reach the theory")
ax.grid(alpha=0.3)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=4, fontsize=9, frameon=False)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "corner_wband.png"), dpi=100)
print("saved corner_wband.png; theory", round(THEORY, 2), "m2")
