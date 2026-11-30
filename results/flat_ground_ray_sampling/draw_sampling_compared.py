"""How we sample vs what a real radar does vs how we should sample (HALO20 numbers, flat ground)."""
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H, BIN, XM, VX = 2.7, 3.1228, 160.0, 8.0
bg, fg, mu, ok, no = "#0d1117", "#e6edf3", "#9198a1", "#3fb950", "#30363d"
cells = np.arange(0, XM + BIN, BIN)
def cell_power_from_hits(R, w):
    p = np.zeros(len(cells)); idx = (R / BIN).astype(int); m = idx < len(cells)
    np.add.at(p, idx[m], w[m]); return p
# (a) ours: fixed tilts every 0.309 deg (HALO20 grid, lower half that hits ground)
el = -12.5 + 25 * (np.arange(81) + 0.5) / 81; dep = -el[el < 0]
Ra = H / np.tan(np.radians(dep)); de = np.radians(25 / 81)
wa = de / Ra ** 2                             # each ray: P ~ Omega / R^2 (constant gamma)
# (b) real: continuous: P(cell) = integral over the cell of h / R^4 dR
r0 = np.maximum(cells, H / np.tan(np.radians(12.5))); r1 = cells + BIN
pb = np.where(r1 > r0, H * (r0 ** -3 - r1 ** -3) / 3, 0)
# (c) should: rays chosen so hits are half a cell apart in range (range-driven / adaptive)
Rc = np.arange(H / np.tan(np.radians(12.5)), XM, BIN / 2)
dep_c = np.arctan(H / Rc); dc = np.abs(np.gradient(dep_c))
wc = dc / Rc ** 2
fig, axs = plt.subplots(2, 3, figsize=(18, 8.6), facecolor=bg, gridspec_kw={"height_ratios": [1.15, 1]})
def side(ax, R, title, sub, real=False):
    ax.set_facecolor(bg)
    if real:
        ax.add_patch(plt.Polygon([[0, H * VX], [XM, 0], [H / np.tan(np.radians(12.5)), 0]], color="#f0a24a", alpha=0.35, lw=0))
    else:
        for r in R[R < XM]:
            ax.plot([0, r], [H * VX, 0], color="#f0a24a", lw=0.7); ax.plot(r, 0, "o", color="#f0a24a", ms=2.5)
    for k, c0 in enumerate(cells[:-1]):
        hit = real or np.any((R >= c0) & (R < c0 + BIN))
        ax.add_patch(plt.Rectangle((c0 + 0.35, -2.2), BIN - 0.7, 1.4, color=ok if hit else no, lw=0))
    ax.plot([0, XM], [0, 0], color=mu, lw=1); ax.plot(0, H * VX, "^", color="#ff3030", ms=11)
    ax.text(XM, -2.75, "each box = one 3.12 m range cell", color=mu, fontsize=8.5, ha="right", va="top")
    ax.set_xlim(-2, XM); ax.set_ylim(-4.2, H * VX + 3); ax.set_xlabel("ground range from the radar [m]", color=mu); ax.set_yticks([]); ax.tick_params(colors=mu)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title(title, color=fg, loc="left", fontsize=12); ax.text(0.99, 0.97, sub, transform=ax.transAxes, color=fg, fontsize=9.5, ha="right", va="top")
side(axs[0, 0], Ra, "1. How we sample now", "81 rays, evenly spaced in angle (0.309 deg)\nsame angles on every spoke\neach ray = one point in one range cell\ngrey cells: no ray lands there")
side(axs[0, 1], None, "2. What a real radar does", "the antenna lights the ground continuously\nevery range cell gets the echo of\nthe whole strip of ground inside it", real=True)
side(axs[0, 2], Rc, "3. How we should sample", "rays placed by range: neighbours land\nat most half a cell apart (adaptive)\nrays bunch up towards the horizon\nevery range cell gets samples")
for j, (p, col, lab) in enumerate([(cell_power_from_hits(Ra, wa), "#f0a24a", "ours now"), (pb, "#39d0ff", "real: exact integral"),
                                   (cell_power_from_hits(Rc, wc), "#3fb950", "range-driven sampling")]):
    ax = axs[1, j]; ax.set_facecolor(bg)
    ax.step(cells, 10 * np.log10(np.maximum(p, 1e-30)), where="post", color=col, lw=1.4, label=lab)
    ax.step(cells, 10 * np.log10(np.maximum(pb, 1e-30)), where="post", color="#39d0ff", lw=0.8, ls=":", label="exact" if j != 1 else None)
    top = 10 * np.log10(pb.max()); ax.set_ylim(top - 75, top + 5); ax.set_xlim(0, XM)
    ax.set_xlabel("range [m]", color=mu); ax.set_ylabel("power per range cell [dB]", color=mu); ax.tick_params(colors=mu)
    for s in ax.spines.values(): s.set_color("#30363d")
    ax.legend(facecolor=bg, labelcolor=fg, edgecolor="#30363d", fontsize=9, loc="upper right")
axs[1, 0].set_title("Result: spikes where rays land, empty cells between (= rings)", color=fg, loc="left", fontsize=10.5)
axs[1, 1].set_title("Result: smooth fall-off, every cell lit", color=fg, loc="left", fontsize=10.5)
axs[1, 2].set_title("Result: matches the exact integral", color=fg, loc="left", fontsize=10.5)
fig.text(0.5, 0.005, "HALO20 numbers: radar 2.7 m above flat ground, 3.12 m range cells, constant-gamma ground. Height x8 in the top row.", color=mu, ha="center", fontsize=9.5)
plt.tight_layout(rect=(0, 0.02, 1, 1)); plt.savefig("sampling_compared.jpg", dpi=110, facecolor=bg)
