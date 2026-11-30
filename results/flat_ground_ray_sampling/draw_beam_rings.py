"""Why flat ground gives rings: HALO20 grid elevations (81 over +-12.5 deg), radar 2.7 m up."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
H, BIN, NV, HALF = 2.7, 3.1228, 81, 12.5
el = -HALF + 2 * HALF * (np.arange(NV) + 0.5) / NV          # GridBeamSampler elevations [deg]
de = 2 * HALF / NV
dep = -el[el < 0]                                            # depression of rays that hit ground
R = H / np.tan(np.radians(dep))                              # ground range of each ray
bg, fg, mu = "#0d1117", "#e6edf3", "#9198a1"
fig = plt.figure(figsize=(16, 11), facecolor=bg)
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])

# ---- 1. side view, the rays of one spoke
ax = fig.add_subplot(gs[0, :]); ax.set_facecolor(bg)
XM, VX = 160, 8.0                                            # x range, vertical exaggeration
for r, d in zip(R, dep):
    if r < XM:
        ax.plot([0, r], [H * VX, 0], color="#f0a24a", lw=0.9, alpha=0.9)
        ax.plot(r, 0, "o", color="#f0a24a", ms=4)
for k in range(int(XM / BIN) + 1):
    x0 = k * BIN; hit = np.any((R >= x0) & (R < x0 + BIN))
    ax.add_patch(plt.Rectangle((x0, -1.6), BIN, 1.2, color="#3fb950" if hit else "#30363d", lw=0))
ax.plot([0, XM], [0, 0], color=mu, lw=1)
ax.plot(0, H * VX, "^", color="#ff3030", ms=12)
ax.text(1.5, H * VX + 1.2, "radar, 2.7 m up", color=fg, fontsize=11)
for r, d in zip(R, dep):
    if 40 < r < XM:
        ax.annotate(f"{d:.2f}°", (r, 0.3), color=mu, fontsize=8, ha="center", rotation=90, va="bottom")
ax.text(XM * 0.995, H * VX * 0.92,
        "One spoke, side view. Each orange line is one ray, at a fixed tilt (every 0.31°).\n"
        "Bar under the ground = range cells (3.1 m): green gets a hit, grey gets nothing.\n"
        "Steps between tilts are equal, but the ground spacing grows as R²·Δe / h.\n"
        f"Height exaggerated ×{VX:.0f}.",
        color=fg, fontsize=11, ha="right", va="top")
ax.set_xlim(-2, XM); ax.set_ylim(-2.2, H * VX + 3); ax.set_yticks([])
ax.set_xlabel("ground range from the radar [m]", color=fg); ax.tick_params(colors=fg)
for s in ax.spines.values(): s.set_visible(False)
ax.set_title("1. The beam is a fan of rays at fixed tilts. On flat ground each tilt lands at one range",
             color=fg, loc="left", fontsize=13)

# ---- 2. top view: same tilts on every spoke -> circles; next to the library output
ax = fig.add_subplot(gs[1, 0]); ax.set_facecolor(bg); ax.set_aspect("equal")
L = 120
for a in np.radians(np.arange(0, 360, 360 / 2048 * 16)):
    rr = R[R < L * 1.5]
    ax.plot(rr * np.sin(a), rr * np.cos(a), ".", color="#f0a24a", ms=1.2)
ax.plot(0, 0, "^", color="#ff3030", ms=9)
ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values(): s.set_color("#30363d")
ax.set_title("2. Every spoke uses the same tilts, so the hits\nline up into circles (one dot = one ray hit)",
             color=fg, loc="left", fontsize=13)

ax = fig.add_subplot(gs[1, 1]); ax.set_facecolor(bg); ax.set_aspect("equal")
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "halo20_current")
p = np.load(f"{D}/power_000.npy").astype(float); bm = json.load(open(f"{D}/meta.json"))["bin_m"]
x = np.linspace(-L, L, 600); X, Y = np.meshgrid(x, -x)
az = ((np.degrees(np.arctan2(X, Y)) % 360) / 360 * p.shape[0]).astype(int) % p.shape[0]
b = (np.hypot(X, Y) / bm).astype(int)
v = 10 * np.log10(np.maximum(p[az, np.minimum(b, p.shape[1] - 1)], 1e-40) / p.max())
ax.imshow(v, extent=[-L, L, -L, L], cmap="inferno", vmin=-60, vmax=0)
ax.plot(0, 0, "^", color="#ff3030", ms=9); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("3. Library output, flat ground only (current code):\nthe same circles, smeared by the Hann range blur",
             color=fg, loc="left", fontsize=13)
for rk in R[(R > 40) & (R < L)]:
    ax.add_patch(plt.Circle((0, 0), rk, fill=False, color="#39d0ff", lw=1.1, ls=(0, (3, 3))))
ax.text(-L + 4, -L + 6, "cyan dashed = ray ranges R = h / tan(tilt) from panel 1", color="#39d0ff", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(os.path.dirname(D), "..", "beam_rings_explained.jpg"), dpi=85, facecolor=bg)
