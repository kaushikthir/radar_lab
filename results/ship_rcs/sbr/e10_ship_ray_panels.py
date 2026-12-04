"""
E10: three-panel SBR ray pictures per ship, in the style of e0_setup_3d.png:
  1. one multi-bounce ray followed through its hits (labelled),
  2. ~25 rays (multi-bounce first), side view, with the radar direction,
  3. the same rays looking down the radar line.
Radar at 45 deg from +X, el 0.5 deg; same tracer as e9_ray_pictures.py / sbr.py.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from e9_ray_pictures import COLOURS, MESHES, trace
from sbr import Target, direction

HERE = os.path.dirname(os.path.abspath(__file__))
AZ, EL = 45.0, 0.5


def setup(ax, tris, view, alpha=0.35):
    ax.add_collection3d(Poly3DCollection(tris, facecolor=(0.6, 0.7, 0.85, alpha), edgecolor="none"))
    pts = tris.reshape(-1, 3)
    lo, hi = pts.min(0), pts.max(0)
    pad = 0.12 * (hi - lo).max()
    ax.set(xlim=(lo[0] - pad, hi[0] + pad), ylim=(lo[1] - pad, hi[1] + pad), zlim=(lo[2] - pad, hi[2] + pad),
           xlabel="x [m]", ylabel="y [m]", zlabel="z [m]")
    ax.set_box_aspect(hi - lo + 2 * pad, zoom=1.1)
    ax.view_init(*view)
    ax.tick_params(labelsize=7)
    return lo, hi, (hi - lo).max()


def draw_rays(ax, rays, stub, bold=False):
    r = direction(AZ, EL)
    for pts, ex in rays:
        pts = pts.copy()
        pts[0] = pts[1] + r * stub
        nb = len(pts) - 1
        for i in range(nb):
            ax.plot(*pts[i:i + 2].T, color=COLOURS[min(i, 5)], lw=2.2 if bold else 0.9)
        end = pts[-1] + ex * stub
        ax.plot(*np.array([pts[-1], end]).T, color=COLOURS[min(nb, 5)], ls="--", lw=2.2 if bold else 0.9)
        ax.scatter(*pts[1:].T, s=14 if bold else 4, color="k", depthshade=False)


def radar_arrow(ax, lo, hi, size):
    r = direction(AZ, EL)
    c = (lo + hi) / 2
    start = c + r * 0.45 * size + np.array([0, 0, 0.25 * (hi[2] - lo[2])])
    ax.quiver(*start, *(-r * 0.2 * size), color="k", lw=2, arrow_length_ratio=0.3)
    ax.text(*start, "  radar\n  (45° from +X, el 0.5°)", fontsize=7)


def main():
    side_view, down_view = (22, -30), (EL, AZ)
    for name, stl in (("commando (8 m)", "commando_8m"), ("pha (80 m)", "pha_80m"),
                      ("fremm (142 m)", "fremm_142m"), ("dtmb hull (152 m)", "dtmb_152m")):
        target = Target.from_stl(os.path.join(MESHES, stl + ".stl"))
        tris = target.mesh.vertices[target.mesh.faces]
        paths, _ = trace(target, AZ, EL, n_side=90)
        size0 = np.ptp(tris.reshape(-1, 3), axis=0).max()
        # Hits well apart (not a ray trapped between two nearly touching surfaces).
        clean = lambda p, f: all(np.linalg.norm(np.diff(p[0][1:], axis=0), axis=1) > f * size0)
        multi = [p for p in paths if len(p[0]) >= 3 and clean(p, 0.01)]
        single = [p for p in paths if len(p[0]) == 2]
        rng = np.random.default_rng(1)
        pick = lambda lst, k: [lst[i] for i in sorted(rng.choice(len(lst), min(k, len(lst)), replace=False))] if lst else []
        shown = pick(multi, 18) + pick(single, 8)
        best = [p for p in multi if 3 <= len(p[0]) <= 4 and clean(p, 0.05)]
        one = max(best, key=lambda p: np.linalg.norm(np.diff(p[0][1:], axis=0), axis=1).min()) if best else \
            (multi[0] if multi else paths[0])
        fig = plt.figure(figsize=(19, 7))
        ax = fig.add_subplot(1, 3, 1, projection="3d")
        lo, hi, size = setup(ax, tris, side_view)
        stub = 0.18 * size
        draw_rays(ax, [one], stub, bold=True)
        for k, p in enumerate(one[0][1:], 1):
            ax.text(*(p + [0, 0, 0.03 * size]), f"hit {k}", fontsize=10, fontweight="bold")
        radar_arrow(ax, lo, hi, size)
        ax.set_title(f"one ray: in (grey) → {len(one[0]) - 1} hits → leaves (dashed)", fontsize=10)
        ax = fig.add_subplot(1, 3, 2, projection="3d")
        setup(ax, tris, side_view)
        draw_rays(ax, shown, stub)
        radar_arrow(ax, lo, hi, size)
        n_multi = sum(1 for p in paths if len(p[0]) >= 3)
        ax.set_title(f"{len(shown)} rays, side view ({n_multi} of {len(paths)} hitting rays bounce more than once)",
                     fontsize=10)
        ax = fig.add_subplot(1, 3, 3, projection="3d")
        setup(ax, tris, down_view)
        draw_rays(ax, shown, stub)
        ax.set_title("same rays, looking down the radar line", fontsize=10)
        fig.suptitle(f"SBR on the {name}, radar 45° from the model +X axis, 0.5° above the horizon.\n"
                     "grey = incoming, orange = after hit 1, green = after hit 2, red = after hit 3, "
                     "purple = after hit 4; dashed = leaving", fontsize=11)
        fig.tight_layout()
        slug = name.split(" (")[0].replace(" ", "_")
        out = os.path.join(HERE, f"e10_panels_{slug}.png")
        fig.savefig(out, dpi=95)
        plt.close(fig)
        print(f"{out}: one ray with {len(one[0]) - 1} hits; {len(multi)} multi-bounce of {len(paths)}", flush=True)


if __name__ == "__main__":
    main()
