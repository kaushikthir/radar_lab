"""E0: 3D picture of the SBR setup on the corner reflector (rays, bounces, exits)."""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from sbr import Target, direction, h_pol

HERE = os.path.dirname(os.path.abspath(__file__))
L = 0.09786
EL = math.degrees(math.asin(1 / math.sqrt(3)))
V = np.array([[0, 0, 0], [L, 0, 0], [0, L, 0], [0, 0, L]], float)
TRIS = V[np.array([[0, 1, 2], [0, 2, 3], [0, 3, 1]])]


def trace(target, az, el, spacing, max_bounce=6):
    """Ray paths (list of points) and exit directions, for drawing."""
    r = direction(az, el)
    u = h_pol(az)
    v = np.cross(r, u)
    a, b = target.grid_pts @ u, target.grid_pts @ v
    A, B = np.meshgrid(np.arange(a.min() + spacing / 2, a.max(), spacing),
                       np.arange(b.min() + spacing / 2, b.max(), spacing))
    o = A.ravel()[:, None] * u + B.ravel()[:, None] * v + 0.16 * r
    d = np.tile(-r, (len(o), 1))
    paths = [[p.copy()] for p in o]
    alive = np.arange(len(o))
    for _ in range(max_bounce):
        ray, tri, t = target.hit(o, d)
        if len(ray) == 0:
            break
        alive, o, d = alive[ray], o[ray], d[ray]
        x = o + t[:, None] * d
        n = target.n[tri]
        for j, p in enumerate(alive):
            paths[p].append(x[j].copy())
        d = d - 2 * np.einsum("ij,ij->i", d, n)[:, None] * n
        o = x + 1e-9 * d
        for j, p in enumerate(alive):
            paths[p].append(("dir", d[j].copy()))
    return paths


def draw(ax, paths, view):
    ax.add_collection3d(Poly3DCollection(TRIS * 1e3, facecolor=(0.6, 0.7, 0.85, 0.35),
                                         edgecolor="k", linewidth=1.2))
    colors = ["0.55", "tab:orange", "tab:green", "tab:red"]
    for path in paths:
        pts = [p for p in path if not isinstance(p, tuple)]
        if len(pts) < 2:
            continue
        exit_dir = [p[1] for p in path if isinstance(p, tuple)][-1]
        pts = np.array(pts) * 1e3
        for i in range(len(pts) - 1):
            ax.plot(*pts[i:i + 2].T, color=colors[min(i, 3)], lw=0.8)
        end = pts[-1] + exit_dir * 140
        ax.plot(*np.array([pts[-1], end]).T, color="tab:red" if len(pts) == 4 else "tab:purple",
                lw=0.8, ls="--")
        ax.scatter(*pts[1:].T, s=4, color="k")
    names = ["O", "A", "B", "C"]
    for k in range(4):
        ax.text(*(V[k] * 1e3 + [0, 0, 4]), names[k], fontsize=11, fontweight="bold")
    r = direction(45, EL) * 170
    ax.quiver(*(r * 1.0), *(-r * 0.25), color="k", lw=2, arrow_length_ratio=0.3)
    ax.text(*(r * 1.02), "radar\n(az 45, el 35.26)", fontsize=9)
    ax.set(xlabel="x [mm]", ylabel="y [mm]", zlabel="z [mm]", xlim=(0, 170), ylim=(0, 170), zlim=(0, 170))
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(*view)


def npts(path):
    return len([q for q in path if not isinstance(q, tuple)])


def main():
    target = Target(TRIS)
    paths = trace(target, 45, EL, L / 5)
    n3 = sum(1 for p in paths if npts(p) == 4)
    nhit = sum(1 for p in paths if npts(p) >= 2)
    # One triple-bounce ray near the middle, for the close-up.
    triple = [p for p in paths if npts(p) == 4]
    one = min(triple, key=lambda p: np.linalg.norm(p[1] - V[1:].mean(0)))
    fig = plt.figure(figsize=(19, 7))
    ax = fig.add_subplot(1, 3, 1, projection="3d")
    draw(ax, [one], (22, -60))
    pts = [q for q in one if not isinstance(q, tuple)]
    for i, p in enumerate(pts[1:], 1):
        ax.text(*(p * 1e3 + [3, 3, 3]), f"hit {i}", color="k", fontsize=11, fontweight="bold")
    ax.set_title("one ray: in (grey) -> hit 1 -> hit 2 -> hit 3 -> back to radar (red)")
    for i, (view, title) in enumerate((((22, -60), f"{nhit} rays, side view"),
                                       ((EL, 45), "same rays, looking down the radar line"))):
        ax = fig.add_subplot(1, 3, i + 2, projection="3d")
        draw(ax, paths, view)
        ax.set_title(title)
    fig.suptitle(f"SBR on the corner reflector, L = {L * 1e3:.2f} mm (real W-band run: ~54,000 rays).\n"
                 f"grey = incoming, orange = after hit 1, green = after hit 2, red dashed = leaves after 3 hits "
                 f"towards the radar ({n3} of {nhit}), purple dashed = leaves early", fontsize=11)
    fig.tight_layout()
    out = os.path.join(HERE, "e0_setup_3d.png")
    fig.savefig(out, dpi=95)
    print("saved", out, "| rays shown", nhit, "| triple-bounce", n3)
    interactive(paths, one)


def interactive(paths, one):
    """Rotatable 3D view in the browser (plotly HTML)."""
    import plotly.graph_objects as go
    traces = []
    P = V * 1e3
    traces.append(go.Mesh3d(x=P[:, 0], y=P[:, 1], z=P[:, 2], i=[0, 0, 0], j=[1, 2, 3], k=[2, 3, 1],
                            color="lightsteelblue", opacity=0.45, name="reflector", showlegend=True))
    for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (3, 1)):
        traces.append(go.Scatter3d(x=P[[a, b], 0], y=P[[a, b], 1], z=P[[a, b], 2], mode="lines",
                                   line=dict(color="black", width=4), showlegend=False, hoverinfo="skip"))
    traces.append(go.Scatter3d(x=P[:, 0], y=P[:, 1], z=P[:, 2], mode="text", text=["O", "A", "B", "C"],
                               textfont=dict(size=16), showlegend=False))
    colors = ["grey", "orange", "green", "red"]
    labels = ["incoming", "after hit 1", "after hit 2", "after hit 3 (to radar)"]
    shown = set()
    for path in paths:
        pts = np.array([q for q in path if not isinstance(q, tuple)]) * 1e3
        if len(pts) < 2:
            continue
        exit_dir = [q[1] for q in path if isinstance(q, tuple)][-1]
        pts = np.vstack([pts, pts[-1] + exit_dir * 140])
        bold = path is one
        for i in range(len(pts) - 1):
            c = min(i, 3) if i < len(pts) - 2 or len(pts) == 5 else 3
            col = colors[c] if (i < len(pts) - 2 or len(pts) == 5) else "purple"
            name = labels[c] if col != "purple" else "left early"
            traces.append(go.Scatter3d(x=pts[i:i + 2, 0], y=pts[i:i + 2, 1], z=pts[i:i + 2, 2], mode="lines",
                                       line=dict(color=col, width=9 if bold else 3,
                                                 dash="solid" if i < len(pts) - 2 else "dash"),
                                       name=name, legendgroup=name, showlegend=name not in shown,
                                       opacity=1.0 if bold else 0.5))
            shown.add(name)
    pts = np.array([q for q in one if not isinstance(q, tuple)]) * 1e3
    traces.append(go.Scatter3d(x=pts[1:, 0], y=pts[1:, 1], z=pts[1:, 2], mode="markers+text",
                               text=[f"hit {i}" for i in range(1, len(pts))], textposition="top center",
                               marker=dict(size=6, color="black"), name="highlighted ray: hits"))
    r = direction(45, EL) * 180
    traces.append(go.Scatter3d(x=[r[0], r[0] * 0.75], y=[r[1], r[1] * 0.75], z=[r[2], r[2] * 0.75],
                               mode="lines+text", text=["radar (az 45, el 35.26)", ""],
                               line=dict(color="black", width=8), name="radar direction"))
    fig = go.Figure(traces)
    fig.update_layout(title=f"SBR on the corner reflector, L = {L * 1e3:.2f} mm: drag to rotate, scroll to zoom. "
                            f"Thick line = one ray followed through its 3 hits.",
                      scene=dict(xaxis_title="x [mm]", yaxis_title="y [mm]", zaxis_title="z [mm]",
                                 aspectmode="cube", xaxis_range=[0, 180], yaxis_range=[0, 180],
                                 zaxis_range=[0, 180]))
    out = os.path.join(HERE, "e0_setup_3d.html")
    fig.write_html(out, include_plotlyjs=True)
    print("saved", out)


if __name__ == "__main__":
    main()
