"""
E9: pictures of SBR rays bouncing on the corner reflector and the four ship meshes.
Same tracer as sbr.py (embree hits, mirror reflection, off-surface restart). Only geometry
is drawn: incoming stub, segments after each bounce coloured by bounce, exit stub.
Ships at 45 deg from +X, el 0.5 deg (radar nearly level); corner reflector on its axis.
"""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from sbr import Target, direction, h_pol

HERE = os.path.dirname(os.path.abspath(__file__))
MESHES = os.path.join(HERE, "meshes")
COLOURS = ["0.55", "tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown"]


def trace(target, az, el, n_side=70, max_bounce=6):
    """Ray paths (lists of points) and exit directions on a coarse launch grid."""
    r = direction(az, el)
    u = h_pol(az)
    v = np.cross(r, u)
    a, b = target.grid_pts @ u, target.grid_pts @ v
    sp = max(a.ptp(), b.ptp()) / n_side
    A, B = np.meshgrid(np.arange(a.min() + sp / 2, a.max(), sp), np.arange(b.min() + sp / 2, b.max(), sp))
    stub = 0.25 * target.size
    o = A.ravel()[:, None] * u + B.ravel()[:, None] * v + ((target.grid_pts @ r).max() + stub) * r
    d = np.tile(-r, (len(o), 1))
    paths = [[p.copy()] for p in o]
    exits = [None] * len(o)
    alive = np.arange(len(o))
    oq = o.copy()
    nudge = 1e-5 * target.size + 1e-6
    for _ in range(max_bounce):
        ray, tri, t = target.hit(oq, d, o)
        ok = t > 0
        ray, tri, t = ray[ok], tri[ok], t[ok]
        if len(ray) == 0:
            break
        alive, o, d = alive[ray], o[ray], d[ray]
        x = o + t[:, None] * d
        n = target.n[tri]
        n = np.where((np.einsum("ij,ij->i", n, d) > 0)[:, None], -n, n)
        d = d - 2 * np.einsum("ij,ij->i", d, n)[:, None] * n
        for j, p in enumerate(alive):
            paths[p].append(x[j].copy())
            exits[p] = d[j].copy()
        o, oq = x, x + nudge * n
    return [(np.array(p), e) for p, e in zip(paths, exits) if len(p) >= 2], stub


def draw(ax, target, tris, az, el, title, view, max_multi=70, max_single=35):
    paths, _ = trace(target, az, el)
    multi = [p for p in paths if len(p[0]) >= 3]
    single = [p for p in paths if len(p[0]) == 2]
    rng = np.random.default_rng(0)
    pick = lambda lst, k: [lst[i] for i in sorted(rng.choice(len(lst), min(k, len(lst)), replace=False))] if lst else []
    pts_all = tris.reshape(-1, 3)
    lo, hi = pts_all.min(0), pts_all.max(0)
    span = hi - lo
    stub = 0.12 * span.max()
    # Shade each facet by how much it faces a light from above and the radar side.
    nrm = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-30)
    light = direction(az + 30, 40)
    shade = 0.45 + 0.5 * np.abs(nrm @ light)
    small = len(tris) <= 6                               # corner reflector: see-through, fewer rays
    if small:
        max_multi, max_single = 22, 0
    faces = np.c_[0.55 * shade, 0.62 * shade, 0.75 * shade, np.full(len(shade), 0.25 if small else 0.55)]
    ax.add_collection3d(Poly3DCollection(tris, facecolors=faces, edgecolor="none"))
    r = direction(az, el)
    for pts, ex in pick(single, max_single) + pick(multi, max_multi):
        nb = len(pts) - 1
        alpha = 0.3 if nb == 1 else 0.95
        pts = pts.copy()
        pts[0] = pts[1] + r * stub                      # short incoming stub
        for i in range(len(pts) - 1):
            ax.plot(*pts[i:i + 2].T, color=COLOURS[min(i, 5)], lw=0.9 if nb > 1 else 0.6, alpha=alpha)
        end = pts[-1] + ex * stub
        ax.plot(*np.array([pts[-1], end]).T, color=COLOURS[min(nb, 5)], lw=0.9 if nb > 1 else 0.6,
                ls="--", alpha=alpha)
    pad = 0.08 * span.max()
    ax.set(xlim=(lo[0] - pad, hi[0] + pad), ylim=(lo[1] - pad, hi[1] + pad), zlim=(lo[2] - pad, hi[2] + pad))
    ax.set_box_aspect(span + 2 * pad, zoom=1.45)
    ax.view_init(*view)
    ax.set_axis_off()
    n_multi = len(multi)
    ax.set_title(f"{title}\n{len(paths)} rays hit, {n_multi} bounce more than once", fontsize=10)
    return len(paths), n_multi


def main():
    L = 0.09786
    V = np.array([[0, 0, 0], [L, 0, 0], [0, L, 0], [0, 0, L]], float)
    corner = V[np.array([[0, 1, 2], [0, 2, 3], [0, 3, 1]])]
    el_axis = math.degrees(math.asin(1 / math.sqrt(3)))
    cases = [("corner reflector, on axis", corner, 45, el_axis, (30, 10))]
    for name, stl in (("commando (8 m)", "commando_8m"), ("pha (80 m)", "pha_80m"),
                      ("fremm (142 m)", "fremm_142m"), ("dtmb hull (152 m)", "dtmb_152m")):
        t = Target.from_stl(os.path.join(MESHES, stl + ".stl"))
        tri = t.mesh.vertices[t.mesh.faces]
        cases.append((f"{name}, 45° from +X, el 0.5°", tri, 45, 0.5, (18, 20)))
    for title, tris, az, el, view in cases:
        target = Target(tris)
        fig = plt.figure(figsize=(10, 6))
        ax = fig.add_subplot(projection="3d")
        n, m = draw(ax, target, tris, az, el, title, view)
        fig.text(0.02, 0.03, "grey = incoming, orange = after bounce 1, green = after 2, red = after 3, "
                 "purple = after 4; dashed = leaving; faint = single bounce", fontsize=9)
        slug = title.split(" (")[0].split(",")[0].replace(" ", "_")
        out = os.path.join(HERE, f"e9_rays_{slug}.png")
        fig.savefig(out, dpi=120, bbox_inches="tight")
        plt.close(fig)
        print(f"{out}: {n} rays hit, {m} multi-bounce", flush=True)


if __name__ == "__main__":
    main()
