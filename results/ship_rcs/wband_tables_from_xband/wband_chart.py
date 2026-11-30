"""
W-band aspect-RCS chart, same layout as ../xband_tables_matlab/xband_rcs_tables.png.

    python3 wband_chart.py

W-band table = X-band MATLAB PO table x sqrt(76.5 / 9.41) (+4.6 dB, Skolnik's measured-ship
sqrt(f) trend, extrapolated past ~9 GHz), as convert_tables.py. Mean and median per degree are
taken from the X-band runs (both sides folded, +-2 deg) and scaled the same way.
Writes wband_rcs_tables.png.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "xband_tables_matlab"))
import make_tables as mt  # noqa: E402

K = 64.0   # Navtech W-band rule (f^2, corner reflector); was sqrt(76.5/9.41)


def main():
    tables = {}
    for el, suf in mt.ELS.items():
        for f in mt.SHIPS:
            path = os.path.join(mt.HERE, f"{f}_HH{suf}.csv")
            if os.path.exists(path):
                mean, med = mt.fold(mt.load(path))
                tables[(f, el)] = (mean * K, med * K)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # same ships as the wiki X-band chart (WAM-V was removed from the scene on 13 Nov)
    ships = [f for f in mt.SHIPS if f != "wamv_5m" and any((f, el) in tables for el in mt.ELS)]
    fig, axes = plt.subplots(len(ships), 1, figsize=(11, 2.9 * len(ships) + 0.8), sharex=True, squeeze=False)
    colors = {"0.5": "#1b4f8a", "3": "#d1495b"}
    for ax, f in zip(axes[:, 0], ships):
        model, label, bow = mt.SHIPS[f]
        for el in mt.ELS:
            if (f, el) not in tables:
                continue
            mean, med = tables[(f, el)]
            psi = np.arange(181)
            true = np.abs(((psi - bow) + 180) % 360 - 180)
            o = np.argsort(true)
            ax.plot(true[o], mt.db(mean[o]), color=colors[el], lw=1.6, label=f"{el}° grazing: mean (table value)")
            ax.plot(true[o], mt.db(med[o]), color=colors[el], lw=0.8, ls=":", label=f"{el}° grazing: median")
        ax.set_title(f"{label}   (sim model '{model}'; true bow at {bow:.0f}° from +X)", loc="left", fontsize=10)
        ax.set_ylabel("RCS (dBsm)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, ncol=2, loc="upper right")
    axes[-1, 0].set_xticks(range(0, 181, 30))
    axes[-1, 0].set_xlabel("True aspect (deg): 0 = bow on, 90 = broadside, 180 = stern on (both sides folded)")
    fig.suptitle("W-band (76.5 GHz) aspect-RCS tables: X-band MATLAB PO tables × 64 (+18.1 dB, Navtech)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "wband_rcs_tables.png"), dpi=100)
    print("wrote", os.path.join(HERE, "wband_rcs_tables.png"))


if __name__ == "__main__":
    main()
