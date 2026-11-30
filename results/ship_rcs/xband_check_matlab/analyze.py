"""
Steps 5-7: statistics, comparison and chart for the MATLAB X-band ship runs.

    python3 analyze.py

Reads <ship>_HH.csv (az_deg, sigma_m2) written by run_ship.m, whatever ships
exist, plus the Python run (../xband_check_python_po/ships.json). Writes
results.json and xband_ship_rcs_matlab.png.
"""

import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PY = os.path.join(HERE, "..", "xband_check_python_po", "ships.json")
F_MHZ = 9410.0

# name, label, Python key, published reference (label, low m^2, high m^2)
# Williams et al. 1978 table via the EMCoS note "RCS Calculation for Ships"
# (second-hand, frequency not stated); Skolnik/Knott formula for ship 4 with an
# ASSUMED FREMM full-load displacement of 6.7 kt.
SKOLNIK_6p7 = 52 * np.sqrt(F_MHZ) * 6.7 ** 1.5
SHIPS = [
    ("ship1_commando_8m", "commando 8 m (native)", "commando 8 m (native)",
     ("Table: inshore fishing vessel, 9 m", 3, 10)),
    ("ship2_commando_45m", "commando scaled to 45 m", "commando scaled to 45 m",
     ("Table: small coaster, 40-46 m", 20, 800)),
    ("ship3_fremm_103m", "FREMM scaled to 103 m", "FREMM scaled to 103 m",
     ("Table: frigate, 103 m", 5000, 100000)),
    ("ship4_fremm_142m", "FREMM 142 m (native)", "FREMM 142 m (native)",
     ("Skolnik formula, 6.7 kt (assumed)", SKOLNIK_6p7, SKOLNIK_6p7)),
]

SECTORS = [(20, 70), (110, 160), (200, 250), (290, 340)]


def db(x):
    return 10 * np.log10(np.maximum(x, 1e-30))


def load(path):
    rows = list(csv.DictReader(open(path)))
    return (np.array([float(r["az_deg"]) for r in rows]),
            np.array([float(r["sigma_m2"]) for r in rows]))


def stats(az, sig):
    sky = np.mean([np.median(sig[(az >= a) & (az <= b)]) for a, b in SECTORS])
    side = (np.abs(az - 90) <= 3) | (np.abs(az - 270) <= 3)
    return {"angles": int(len(az)), "az_step_deg": float(az[1] - az[0]),
            "nan": int(np.isnan(sig).sum()),
            "median_dbsm": float(db(np.nanmedian(sig))),
            "skolnik_style_dbsm": float(db(sky)),
            "p80_dbsm": float(db(np.nanpercentile(sig, 80))),
            "broadside_peak_dbsm": float(db(np.nanmax(sig[side])))}


def ref_diff(med_db, lo, hi):
    """dB outside the published range (0 inside, negative = too low)."""
    if med_db < db(lo):
        return med_db - db(lo)
    if med_db > db(hi):
        return med_db - db(hi)
    return 0.0


def main():
    py = json.load(open(PY))
    out, panels = {}, []
    for name, label, pykey, (rlabel, lo, hi) in SHIPS:
        for pol in ("HH", "VV"):
            path = os.path.join(HERE, f"{name}_{pol}.csv")
            if not os.path.exists(path):
                continue
            az, sig = load(path)
            s = stats(az, sig)
            pys = np.array(py[pykey]["sig"])
            pyaz = np.arange(len(pys)) * 360.0 / len(pys)
            s["python_median_dbsm"] = float(db(np.median(pys)))
            s["matlab_minus_python_db"] = s["median_dbsm"] - s["python_median_dbsm"]
            s["published"] = {"label": rlabel, "low_dbsm": float(db(lo)), "high_dbsm": float(db(hi))}
            s["outside_published_db"] = ref_diff(s["median_dbsm"], lo, hi)
            out[f"{name}_{pol}"] = s
            if pol == "HH":
                panels.append((label, az, sig, pyaz, pys, s, rlabel, lo, hi))
    json.dump(out, open(os.path.join(HERE, "results.json"), "w"), indent=1)

    print(f"{'run':24s} {'n':>5s} {'median':>7s} {'skolnik':>7s} {'p80':>6s} {'bside':>6s} {'python':>7s} {'M-P':>6s}  published  outside")
    for k, s in out.items():
        p = s["published"]
        print(f"{k:24s} {s['angles']:5d} {s['median_dbsm']:7.1f} {s['skolnik_style_dbsm']:7.1f} {s['p80_dbsm']:6.1f} "
              f"{s['broadside_peak_dbsm']:6.1f} {s['python_median_dbsm']:7.1f} {s['matlab_minus_python_db']:+6.1f}  "
              f"{p['low_dbsm']:.0f}..{p['high_dbsm']:.0f}  {s['outside_published_db']:+.1f}")
    if panels:
        chart(panels)


def chart(panels):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(len(panels), 1, figsize=(13, 3.9 * len(panels) + 0.6),
                             sharex=True, squeeze=False)
    for ax, (label, az, sig, pyaz, pys, s, rlabel, lo, hi) in zip(axes[:, 0], panels):
        ax.plot(az, db(sig), color="#2a78d6", lw=0.4, alpha=0.5,
                label=f"MATLAB PO, every {s['az_step_deg']:g}°")
        step = max(1, int(round(1.0 / s["az_step_deg"])))
        n = len(sig) // step
        ax.plot(az[: n * step : step] + 0.5, db(np.median(sig[: n * step].reshape(n, step), axis=1)),
                color="#1b4f8a", lw=1.4, label="MATLAB PO, 1° median")
        if hi > lo:
            ax.axhspan(db(lo), db(hi), color="#eb9a34", alpha=0.25, label=rlabel + " (real ships)")
        else:
            ax.axhline(db(lo), color="#eb9a34", lw=2.5, label=rlabel + f": {db(lo):.1f} dBsm")
        ax.axhline(s["median_dbsm"], color="#1b4f8a", ls="--", lw=1.2,
                   label=f"MATLAB median {s['median_dbsm']:.1f} dBsm")
        ax.axhline(s["python_median_dbsm"], color="#d1495b", ls=":", lw=1.6,
                   label=f"Python PO median {s['python_median_dbsm']:.1f} dBsm")
        ax.set_title(label, loc="left")
        ax.set_ylabel("RCS (dBsm)")
        ax.set_ylim(-20, 65)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, ncol=2, loc="upper right")
    axes[-1, 0].set_xticks(range(0, 361, 45))
    axes[-1, 0].set_xlabel("Aspect (deg): 0 = bow on, 90 = broadside, 180 = stern on")
    fig.suptitle("X-band (9.41 GHz) ship RCS: MATLAB rcs(platform, Solver=\"PO\"), HH, 0.5° grazing, "
                 "vs published values and the Python PO run")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "xband_ship_rcs_matlab.png"), dpi=100)


if __name__ == "__main__":
    main()
