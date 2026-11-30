"""Flat-ground isolation figure. Library output only (power_000.npy), no post-processing.
Display: dB relative to the brightest cell, 0 to -60 dB, inferno."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
def ppi(ax, run, half, top):
    p = np.load(f"{D}/{run}/power_000.npy").astype(float); bm = json.load(open(f"{D}/{run}/meta.json"))["bin_m"]
    x = np.linspace(-half, half, 700); X, Y = np.meshgrid(x, -x)
    az = ((np.degrees(np.arctan2(X, Y)) % 360) / 360 * p.shape[0]).astype(int) % p.shape[0]
    b = (np.hypot(X, Y) / bm).astype(int); ok = b < p.shape[1]
    v = np.full(X.shape, -99.0); v[ok] = 10 * np.log10(np.maximum(p[az[ok], b[ok]], 1e-40) / top)
    ax.imshow(v, extent=[-half, half, -half, half], cmap="inferno", vmin=-60, vmax=0)
    ax.plot(0, 0, "^", color="#ff3030", ms=6); ax.set_xticks([]); ax.set_yticks([])
fig, axs = plt.subplots(2, 3, figsize=(15, 10), facecolor="#0d1117")
for row, (band, half, name) in enumerate([("halo20", 150, "HALO20 (X-band)"), ("mas10", 60, "MAS10 (W-band)")]):
    pc = np.load(f"{D}/{band}_current/power_000.npy").astype(float); top = pc.max()
    ppi(axs[row, 0], f"{band}_current", half, top); ppi(axs[row, 1], f"{band}_footprint", half, top)
    axs[row, 0].set_title(f"{name}: current library", color="w"); axs[row, 1].set_title(f"{name}: footprint spread on", color="w")
    ax = axs[row, 2]; ax.set_facecolor("#0d1117"); bm = json.load(open(f"{D}/{band}_current/meta.json"))["bin_m"]
    for run, col, lab in [(f"{band}_current", "#9198a1", "current"), (f"{band}_footprint", "#f0a24a", "footprint spread on")]:
        pr = np.load(f"{D}/{run}/profile.npy"); r = (np.arange(len(pr)) + 0.5) * bm
        ax.plot(r, 10 * np.log10(np.maximum(pr[:, 0], 1e-40)), color=col, lw=1.4, label=lab)
    ax.plot(r, 10 * np.log10(np.maximum(pr[:, 1], 1e-40)), "--", color="#4493f8", lw=1.4, label="exact (formula)")
    ax.set_xlim(10, 300); lo = 10 * np.log10(pr[(r > 290) & (r < 300), 1].mean()) - 15; ax.set_ylim(lo, lo + 75)
    ax.set_xlabel("range [m]", color="w"); ax.set_ylabel("power per range cell [dBW]", color="w")
    ax.tick_params(colors="w"); [s.set_color("#3d444d") for s in ax.spines.values()]
    ax.legend(facecolor="#0d1117", labelcolor="w", edgecolor="#3d444d"); ax.set_title(f"{name}: average over bearing", color="w")
plt.tight_layout(); plt.savefig(os.path.join(os.path.dirname(D), "ground_isolation.jpg"), dpi=90, facecolor="#0d1117")
