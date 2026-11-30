"""
Ship RCS around a top-down view of each LOTUSim ship (wiki figure), one image per band.

    python3 tools/rcs_polar_topdown.py

Curves: the tables the wiki shows. X-band = MATLAB rcs tables (results/ship_rcs/xband_tables_matlab,
<ship>_HH.csv at 0.5 deg, <ship>_HH_el3.csv at 3 deg, 360 azimuths from model +X).
W-band = the same x 64 (Navtech f^2 rule, interim). Ship drawn from its STL, bow up, port left.
Radius: dBsm, rings every 10 dB, 40 dB shown.
Output: results/ship_rcs/xband_tables_matlab/rcs_polar_{xband,wband}.jpg
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

LAB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
T = os.path.join(LAB, "results", "ship_rcs/xband_tables_matlab")
SHIPS = [("commando_8m", "commando", 180.0), ("pha_80m", "PHA", 180.0),
         ("fremm_142m", "FREMM", 90.0), ("dtmb_152m", "DTMB", 0.0)]   # file, label, bow az from +X
R0 = 0.40          # inner radius (ship disc), outer = 1


def read_stl(path):
    raw = open(path, "rb").read()
    n = np.frombuffer(raw, "<u4", 1, 80)[0]
    return np.frombuffer(raw, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), n, 84)["v"].astype(float)


def db_curve(path, gain_db):
    s = np.loadtxt(path, delimiter=",", skiprows=1)[:, 1]
    return 10 * np.log10(np.maximum(s, 1e-12)) + gain_db


def panel(ax, name, label, bow, gain_db):
    tri = read_stl(os.path.join(T, name + ".stl"))
    c05 = db_curve(os.path.join(T, f"{name}_HH.csv"), gain_db)
    c3 = db_curve(os.path.join(T, f"{name}_HH_el3.csv"), gain_db)
    top = np.ceil(max(c05.max(), c3.max()) / 10) * 10
    bot = top - 40
    rad = lambda d: R0 + np.clip((d - bot) / (top - bot), 0, 1) * (1 - R0)
    rot = np.radians(90 - bow)                          # model az -> screen angle, bow up
    # rings and labels
    t = np.linspace(0, 2 * np.pi, 361)
    for d in np.arange(bot + 10, top + 1, 10):
        r = rad(d)
        ax.plot(r * np.cos(t), r * np.sin(t), color="#d0d4da", lw=0.6, zorder=1)
        a = np.radians(128)
        ax.text(r * np.cos(a), r * np.sin(a), f"{d:.0f}", fontsize=7, color="#4b5563", zorder=6, ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    ax.text(-0.98, 1.12, "dBsm", fontsize=7, color="#4b5563")
    # ship, top-down, shaded by height
    v = tri.copy()
    ctr = (v.reshape(-1, 3).min(0) + v.reshape(-1, 3).max(0)) / 2
    v -= ctr
    ext = np.max(np.ptp(v.reshape(-1, 3)[:, :2], axis=0))
    s = 2 * R0 * 0.9 / ext
    x, y = v[..., 0], v[..., 1]
    X = s * (x * np.cos(rot) - y * np.sin(rot)); Y = s * (x * np.sin(rot) + y * np.cos(rot))
    z = v[..., 2].mean(1); order = np.argsort(z)
    shade = 0.55 + 0.35 * (z - z.min()) / (np.ptp(z) + 1e-9)
    polys = np.stack([X, Y], -1)[order]
    ax.add_collection(PolyCollection(polys, facecolors=plt.cm.Greys(shade[order]), edgecolors="none", zorder=2))
    # curves
    az = np.radians(np.arange(361)) + rot
    for curve, col, lw, lab in ((c3, "#c2410c", 0.9, "3°"), (c05, "#0e7f86", 1.6, "0.5°")):
        r = rad(np.append(curve, curve[0]))
        ax.plot(r * np.cos(az), r * np.sin(az), color=col, lw=lw, zorder=4, label=lab)
    ax.text(0, 1.14, "bow", ha="center", fontsize=8, color="#374151")
    ax.set_title(label, fontsize=11, pad=14)
    ax.set_xlim(-1.2, 1.2); ax.set_ylim(-1.15, 1.25); ax.set_aspect("equal"); ax.axis("off")


def figure(band, gain_db, out):
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.6))
    for ax, (n, l, b) in zip(axes, SHIPS):
        panel(ax, n, l, b, gain_db)
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h[::-1], lab[::-1], loc="lower center", ncol=2, frameon=False, fontsize=10, title=None)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.08, wspace=0.05)
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    figure("x", 0.0, os.path.join(T, "rcs_polar_xband.jpg"))
    figure("w", 10 * np.log10(64), os.path.join(T, "rcs_polar_wband.jpg"))
