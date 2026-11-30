"""
Canonical-shape test: radar cross-section (RCS) from the simulator vs exact
physics, no recordings involved.

    python3 tools/canonical.py

Inputs (made earlier, see results/canonical_shapes_rcs_check/README.md):
  results/canonical_shapes_rcs_check/matlab_reference.csv  MATLAB Radar Toolbox
      rcssphere / rcsdisc / rcscylinder at 76.5 GHz vs aspect psi
  results/canonical_shapes_rcs_check/sim/<shape>.csv  aspect_tool/canonical_rcs:
      effective RCS per config vs psi (300 m, radar level with the centre)
Exact corner-reflector values (geometric optics, Knott et al.):
  dihedral 90 deg, plates a x b:  16 pi a^2 b^2 / lambda^2 sin^2(45 - |psi|),
      |psi| < 45 (peak 8 pi a^2 b^2 / lambda^2 on the bisector)
  square trihedral, edge a: 12 pi a^4 / lambda^2 on its symmetry axis
SURF is linear in R_eff * A (diffuse basis) and R_eff * D (specular basis
for a given exponent n), multipath included, so the best SURF settings are
fitted from the basis runs without re-running the radar.
"""

import csv
import json
import os

import numpy as np

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(LAB, "results", "canonical_shapes_rcs_check")
LAMBDA = 299792458.0 / 76.5e9
NS = [8, 32, 128, 512, 2048]

SHAPES = [
    ("sphere_r0.25", "sphere, radius 0.25 m"),
    ("disc_r0.25", "flat disc, radius 0.25 m"),
    ("cylinder_r0.1_h0.5", "cylinder 0.1 m x 0.5 m, side-on"),
    ("dihedral_0.5", "90 deg dihedral, 0.5 m plates"),
    ("trihedral_square_0.5", "square trihedral, 0.5 m edge"),
]

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#e87ba4"]
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"


def db(x):
    return 10 * np.log10(np.maximum(x, 1e-30))


def load_sim(shape):
    rows = list(csv.reader(open(os.path.join(OUT, "sim", shape + ".csv"))))
    names = [os.path.splitext(os.path.basename(h))[0] for h in rows[0][1:]]
    data = np.array(rows[1:], float)
    return data[:, 0], {n: data[:, i + 1] for i, n in enumerate(names)}


def exact(shape, psi):
    """Exact RCS [m^2] at psi (nan where no closed form is used)."""
    ref = np.genfromtxt(os.path.join(OUT, "matlab_reference.csv"), delimiter=",", names=True)
    if shape == "sphere_r0.25":
        return np.interp(psi, ref["psi_deg"], ref["sphere_m2"])
    if shape == "cylinder_r0.1_h0.5":
        return np.interp(psi, ref["psi_deg"], ref["cylinder_m2"])
    if shape == "disc_r0.25":
        return np.interp(psi, ref["psi_deg"], ref["disc_m2"])
    if shape == "dihedral_0.5":
        a = b = 0.5
        p = np.abs(psi)
        return np.where(p < 45, 16 * np.pi * a**2 * b**2 / LAMBDA**2
                        * np.sin(np.radians(45 - p))**2, np.nan)
    if shape == "trihedral_square_0.5":
        return np.where(psi == 0, 12 * np.pi * 0.5**4 / LAMBDA**2, np.nan)
    raise KeyError(shape)


def disc_average():
    ref = np.genfromtxt(os.path.join(OUT, "matlab_reference.csv"), delimiter=",", names=True)
    return float(np.mean(ref["disc_m2"]))


def score_points(shape, psi, models):
    """(name, exact m^2, {model: sim m^2}) used for errors and the fit."""
    pts = []
    i0 = int(np.argmin(np.abs(psi)))
    if shape in ("sphere_r0.25", "cylinder_r0.1_h0.5"):
        pts.append(("all aspects (mean)", float(np.mean(exact(shape, psi))),
                    {m: float(np.mean(v)) for m, v in models.items()}))
    elif shape == "disc_r0.25":
        pts.append(("face-on peak", float(exact(shape, psi[i0])), {m: float(v[i0]) for m, v in models.items()}))
        pts.append(("mean over aspects", disc_average(), {m: float(np.mean(v)) for m, v in models.items()}))
    else:
        pts.append(("on-axis peak", float(exact(shape, psi[i0])), {m: float(v[i0]) for m, v in models.items()}))
    return pts


def main():
    sims = {s: load_sim(s) for s, _ in SHAPES}

    # Best SURF: sigma = R * (A * S_diffuse + S_spec(n)) with D = 1.
    points = []
    for s, label in SHAPES:
        psi, models = sims[s]
        for name, ex, sim in score_points(s, psi, models):
            points.append((s, label, name, ex, sim))
    best = None
    for n in NS:
        for a in [0.0] + list(np.logspace(-4, 2, 61)):
            pred = np.array([a * p[4]["basis_diffuse"] + p[4][f"basis_spec_n{n}"] for p in points])
            target = np.array([p[3] for p in points])
            resid = db(target) - db(pred)
            log_r = float(np.mean(resid))          # best R_eff in dB
            rms = float(np.sqrt(np.mean((resid - log_r) ** 2)))
            if best is None or rms < best["rms_db"]:
                best = {"n": n, "A": float(a), "R_eff": 10 ** (log_r / 10), "rms_db": rms}

    table = []
    for s, label, name, ex, sim in points:
        fit = best["R_eff"] * (best["A"] * sim["basis_diffuse"] + sim[f"basis_spec_n{best['n']}"])
        table.append({"shape": label, "what": name, "exact_dbsm": float(db(ex)),
                      "surf_now": float(db(sim["surf_now"])),
                      "surf_multipath": float(db(sim["surf_multipath"])),
                      "constant_rcs": float(db(sim["constant_rcs"])),
                      "best_surf": float(db(fit))})
    json.dump({"best_surf_fit": best, "points": table}, open(os.path.join(OUT, "results.json"), "w"), indent=1)

    print(f"{'shape':34s} {'what':20s} {'exact':>7s} {'SURF':>7s} {'SURF+mp':>7s} {'constRCS':>8s} {'bestSURF':>8s}   (dBsm)")
    for t in table:
        print(f"{t['shape']:34s} {t['what']:20s} {t['exact_dbsm']:7.1f} {t['surf_now']:7.1f} "
              f"{t['surf_multipath']:7.1f} {t['constant_rcs']:8.1f} {t['best_surf']:8.1f}")
    print("best single SURF setting:", best)
    charts(sims, table, best)


def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def charts(sims, table, best):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK2,
                         "figure.facecolor": SURFACE})

    # 1. RCS vs aspect per shape: exact vs models.
    fig, axes = plt.subplots(2, 3, figsize=(14, 8.5))
    for ax, (s, label) in zip(axes.flat, SHAPES):
        style(ax)
        psi, m = sims[s]
        if s == "disc_r0.25":
            ref = np.genfromtxt(os.path.join(OUT, "matlab_reference.csv"), delimiter=",", names=True)
            ax.plot(ref["psi_deg"], db(ref["disc_m2"]), color=INK, lw=1, label="exact (MATLAB rcsdisc)")
        elif s == "trihedral_square_0.5":
            ax.plot([0], [db(12 * np.pi * 0.5**4 / LAMBDA**2)], "o", color=INK, ms=9,
                    label="exact on-axis (12 pi a^4 / lambda^2)")
        else:
            ex = exact(s, psi)
            ax.plot(psi, db(ex), color=INK, lw=2.5, label="exact" + (" (MATLAB)" if s != "dihedral_0.5" else " (geometric optics)"))
        fit = best["R_eff"] * (best["A"] * m["basis_diffuse"] + m[f"basis_spec_n{best['n']}"])
        for k, (key, name) in enumerate([("surf_now", "SURF today (under the orange line where equal)"),
                                         ("surf_multipath", "SURF + multipath"),
                                         ("constant_rcs", "constant RCS (V0)")]):
            ax.plot(psi, db(m[key]), color=SERIES[k], lw=2, label=name)
        ax.plot(psi, db(fit), color=SERIES[3], lw=2, ls="--", label="best single SURF fit")
        ax.set_title(label, loc="left", fontsize=10)
        ax.set_xlabel("aspect psi [deg] (0 = front at the radar)")
        ax.set_ylabel("RCS [dBsm]")
        ax.set_xlim(0, 180)
        if s == "disc_r0.25":
            ax.set_ylim(-60, 55)  # exact drops to ~-300 dBsm exactly edge-on
    axes.flat[-1].axis("off")
    h, l = axes.flat[0].get_legend_handles_labels()
    h2, l2 = axes.flat[1].get_legend_handles_labels()
    axes.flat[-1].legend(h[:1] + h2[1:], ["exact (physics)"] + l2[1:], loc="center", frameon=False, fontsize=10)
    fig.suptitle("Canonical shapes at 76.5 GHz, 300 m: simulator RCS vs exact physics", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "rcs_vs_aspect.png"), dpi=105)
    plt.close(fig)

    # 2. Error per scoring point and model (dot plot).
    fig, ax = plt.subplots(figsize=(9, 0.55 * len(table) + 1.6))
    style(ax)
    y = np.arange(len(table))[::-1]
    ax.axvline(0, color=INK, lw=1.5)
    for k, (key, name) in enumerate([("surf_now", "SURF today"), ("surf_multipath", "SURF + multipath"),
                                     ("constant_rcs", "constant RCS (V0)"), ("best_surf", "best single SURF fit")]):
        ax.plot([t[key] - t["exact_dbsm"] for t in table], y + 0.12 * (1.5 - k), "o", ms=8,
                color=SERIES[k], label=name)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{t['shape']}\n{t['what']} (exact {t['exact_dbsm']:.0f} dBsm)" for t in table], fontsize=8)
    ax.set_xlabel("simulator minus exact [dB]   (0 = right; -30 = 1000x too faint)")
    ax.set_title("How far each model is from exact RCS", loc="left")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "rcs_error.png"), dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()
