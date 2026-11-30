"""Canal ring cause figure: (a) bounding spheres that contain the radar, (b) ground-only echo
(full - no_flat, library output) with predicted ring radii, (c) range profile on one bearing.
Predictions from predict_canal_rings.py (Python port of targetedSamples, about one range cell off)."""
import json, math, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import predict_canal_rings as P
band, BRG = "halo20", 230
cfg = json.load(open(os.path.join(P.RUNS, f"{band}_full", "radar.json"))); ns = cfg["numerical_sampling"]
win = {"haz": math.radians(ns["horizontal_half_span_deg"]), "hel": math.radians(ns["vertical_half_span_deg"])}
win["gaz"], win["gel"] = 2 * win["haz"] / ns["horizontal_samples"], 2 * win["hel"] / ns["vertical_samples"]
names = {t["name"] for t in P.scenes.world_targets("canal_v3_capture")}
bnds = P.bounds("canal_v3_capture", names)
h = P.scenes.radar_height("canal_v3_capture") - P.GROUND_Z
samples, boxes, total = P.targeted_samples(bnds, math.radians(BRG), win, ns["target_ray_spacing_m"], ns["max_rays_per_azimuth"])
R = np.array(sorted(h / math.tan(-e) for e in {round(e, 9) for _, e, _ in samples if e < 0}))
full = np.load(os.path.join(P.RUNS, f"{band}_full", "power_000.npy")).astype(float)
nof = np.load(os.path.join(P.RUNS, f"{band}_no_flat", "power_000.npy")).astype(float)
g = np.clip(full - nof, 0, None); bm = json.load(open(os.path.join(P.RUNS, f"{band}_full", "meta.json")))["bin_m"]
bg, fg, mu = "#0d1117", "#e6edf3", "#9198a1"
fig = plt.figure(figsize=(17, 6.2), facecolor=bg)
# (a) top view
ax = fig.add_subplot(1, 3, 1); ax.set_facecolor(bg); ax.set_aspect("equal")
sc = P.scenes.load("canal_v3_capture"); e0, n0 = sc["radar"]["east"], sc["radar"]["north"]
cols = {"flat": "#8b949e", "trees": "#3fb950", "rail": "#f0a24a"}
tags = P.scenes.world_tags("canal_v3")
for name, path in P.scenes.world_parts("canal_v3"):
    v = P.read_stl(path).mean(1); v = v[:: max(1, len(v) // 3000)]
    c = next((cols[t] for t in tags[name] if t in cols), "#6e7681")
    ax.plot(v[:, 0] - e0, v[:, 1] - n0, ".", ms=0.6, color=c, alpha=0.6)
inside = sorted((n for n, (c, r) in bnds.items() if np.linalg.norm(c) <= r), key=lambda n: -bnds[n][1])
for n in inside:
    c, r = bnds[n]
    ax.add_patch(plt.Circle((c[0], -c[2]), r, fill=False, lw=0.8, color="#4493f8" if "flat" in tags[n] else "#6e7681", alpha=0.8))
for n in ["land_west", "land_coney", "casuarinas", "railing"]:
    c, r = bnds[n]; ax.text(c[0], -c[2] + r * 0.72, n, color="#4493f8" if "flat" in tags[n] else fg, fontsize=8, ha="center", clip_on=True)
ax.plot(0, 0, "^", color="#ff3030", ms=9)
L = 650; ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.tick_params(colors=mu)
for s in ax.spines.values(): s.set_color("#30363d")
ax.set_title(f"(a) The radar (red) is inside the bounding spheres\nof {len(inside)} of 25 groups (blue: flat ground)", color=fg, loc="left", fontsize=11)
ax.set_xlabel("east of radar [m]", color=mu); ax.set_ylabel("north of radar [m]", color=mu)
# (b) ground-only PPI with predicted rings in the SW sector
ax = fig.add_subplot(1, 3, 2); ax.set_facecolor(bg); ax.set_aspect("equal")
L2 = 160; x = np.linspace(-L2, L2, 700); X, Y = np.meshgrid(x, -x)
az = ((np.degrees(np.arctan2(X, Y)) % 360) / 360 * g.shape[0]).astype(int) % g.shape[0]
b = np.minimum((np.hypot(X, Y) / bm).astype(int), g.shape[1] - 1)
v = 10 * np.log10(np.maximum(g[az, b], 1e-40) / g.max())
ax.imshow(v, extent=[-L2, L2, -L2, L2], cmap="inferno", vmin=-50, vmax=0)
th = np.radians(np.linspace(190, 260, 100))
for r in R[(R > 35) & (R < L2)]:
    ax.plot(r * np.sin(th), r * np.cos(th), color="#39d0ff", lw=0.9, ls=(0, (3, 3)))
ax.plot(0, 0, "^", color="#ff3030", ms=8); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("(b) Flat-ground echo only (full - no_flat), HALO20.\nCyan: predicted ground hits R = h / tan(tilt), SW sector", color=fg, loc="left", fontsize=11)
# (c) profile on one bearing
ax = fig.add_subplot(1, 3, 3); ax.set_facecolor(bg)
k = int(round(BRG / 360 * g.shape[0])); r = (np.arange(g.shape[1]) + 0.5) * bm
ax.plot(r, 10 * np.log10(np.maximum(g[k], 1e-40)), color="#f0a24a", lw=1.3, label="library: ground echo, bearing %d°" % BRG)
for i, rr in enumerate(R[(R > 15) & (R < 200)]):
    ax.axvline(rr, color="#39d0ff", lw=0.8, ls=(0, (3, 3)), label="predicted ground hits" if i == 0 else None)
ax.axvspan(0, 40, color="#30363d", alpha=0.5); ax.text(0.08, 0.04, "tilts land closer\nthan one 3.1 m cell", transform=ax.transAxes, color=mu, fontsize=9)
ax.set_xlim(10, 200); top = 10 * np.log10(g[k].max()); ax.set_ylim(top - 70, top + 5)
ax.set_xlabel("range [m]", color=mu); ax.set_ylabel("power per range cell [dBW]", color=mu); ax.tick_params(colors=mu)
for s in ax.spines.values(): s.set_color("#30363d")
ax.legend(facecolor=bg, labelcolor=fg, edgecolor="#30363d", fontsize=9, loc="upper right")
ax.set_title(f"(c) Bearing {BRG}°: echo peaks where tilts land; past ~40 m\nthe gaps are wider than a cell (step {math.degrees(win['gel']) * (math.sqrt(total / ns['max_rays_per_azimuth']) if total > ns['max_rays_per_azimuth'] else 1):.2f}° after budget widening)", color=fg, loc="left", fontsize=11)
plt.tight_layout(); plt.savefig(os.path.join(HERE, "canal_rings_cause.jpg"), dpi=85, facecolor=bg)
print("rings predicted 20-200 m:", np.round(R[(R > 20) & (R < 200)], 1))
