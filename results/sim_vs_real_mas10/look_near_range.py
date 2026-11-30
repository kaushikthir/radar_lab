"""Quick look: real MAS10 near-range frames (berthing, harbour exit), to pick frames for the comparison."""
import os, sys, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import colraw
R = os.path.expanduser("~/lotusim_ws/coleraw_recordings")
REC = {"berthing": f"{R}/Berthing/Berthing manoeuvres next to a Jetty/Radar_1_20220727062221449_96FCCC.colraw",
       "harbour": [os.path.join(dp, f) for dp, _, fs in os.walk(f"{R}/Harbors/Exiting a Harbor") for f in fs if f.endswith(".colraw")][0]}
def ppi(ax, img, filled, bm, half, title):
    db = img.astype(float) * 0.5
    bg = np.median(db[filled], axis=0)                       # per-range background
    ex = db - bg[None, :]
    x = np.linspace(-half, half, 500); X, Y = np.meshgrid(x, -x)
    az = ((np.degrees(np.arctan2(X, Y)) % 360) / 360 * img.shape[0]).astype(int) % img.shape[0]
    b = np.minimum((np.hypot(X, Y) / bm).astype(int), img.shape[1] - 1)
    v = np.where(filled[az], ex[az, b], np.nan)
    ax.imshow(v, extent=[-half, half, -half, half], cmap="inferno", vmin=0, vmax=40); ax.set_title(title, fontsize=8); ax.set_xticks([]); ax.set_yticks([])
fig, axs = plt.subplots(2, 6, figsize=(24, 8.5))
for row, (k, path) in enumerate(REC.items()):
    picks = [0, 40, 120, 240, 400, 600]
    got = {}
    for i, (cfg, t, img, filled) in enumerate(colraw.rotations(path, max_rotations=max(picks) + 1)):
        if i in picks: got[i] = (cfg, img.copy(), filled.copy())
    for j, i in enumerate(picks):
        if i in got:
            cfg, img, filled = got[i]; ppi(axs[row, j], img, filled, cfg.bin_size_m, 80, f"{k} rotation {i}")
plt.tight_layout(); plt.savefig("look_near_range.jpg", dpi=60)
