"""
HALO20 lab scene with a coastline: land, cliff headland, harbour with a
breakwater and buildings, an island, and the five LOTUSim ships.

    python3 tools/halo20_coast.py            # build, run the bench, pictures
    python3 tools/halo20_coast.py --scene    # build + 3D views only (no bench)

Everything here is made up for the lab (an invented coast, not a real place).
World frame: radar at the origin, 4 m above the sea, x east, y north, z up.

Radar = HALO20 settings from tools/halo20_ppi.py; realistic look as step D of
tools/halo20_look.py (soft 4.9 deg beam, coherent speckle, receiver noise).
Scattering, two bench runs whose powers are added:
  ships: aspect_rcs with the MATLAB X-band tables (all geometry present, land
         has RCS 0, so land still hides ships and ships hide land);
  land:  SURF on the land, breakwater, buildings and island only (ships
         absent, so ships do not shadow the land in this run: small error).
SURF on land is NOT calibrated for land at X-band: the land's brightness is a
guess, its pattern (what is lit, what is shadowed, slopes facing the radar)
is what this picture is for.

Output in results/halo20_2026-11/coast/: geom/ (STL tiles), scene_3d.html
(open in a browser, drag to rotate), scene_views.png, ppi_before.png,
ppi_realistic.png, closeups.png.
"""

import copy
import json
import os
import struct
import subprocess
import sys
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_look as L  # noqa: E402
import halo20_ppi as H  # noqa: E402
import ppi_render as R  # noqa: E402

OUT = os.path.join(H.OUT, "coast")
GEOM = os.path.join(OUT, "geom")
RADAR_H = 4.0
GRID = 10.0          # terrain spacing [m]
TILE = 300.0         # tile size [m]
S = 1.0              # horizontal scale of the whole coast (MAS10 scene uses 0.4)

# label, mesh, scale, aspect name, bow CCW from +X, range, bearing, true aspect
SHIPS = [
    ("WAM-V 5 m", "wamv/meshes/WAM-V-Base.dae", 1, "wamv", 0, 300, 35, 90),
    ("commando 8 m", "commando/meshes/commando.dae", 1, "commando", 180, 700, -30, 45),
    ("FREMM 142 m", "fremm/meshes/fremm.dae", 1, "fremm", 90, 1500, 15, 30),
    ("PHA 80 m", "pha/meshes/pha.dae", 10, "pha", 180, 1300, 150, 90),
    ("DTMB hull 152 m", "dtmb_hull/meshes/dtmb_cdg_enu.dae", 1, "dtmb_hull", 0, 2300, -120, 120),
]
LANDMARKS = []   # filled from the geometry by set_landmarks()


def polar(x, y):
    return float(np.hypot(x, y)), float(np.degrees(np.arctan2(x, y)))


def set_landmarks(land):
    """Range/bearing of each feature from the built geometry (labels, close-ups)."""
    cen = {n: np.asarray(t).reshape(-1, 3)[:, :2].mean(0) for n, _, t in land}
    LANDMARKS.clear()
    LANDMARKS.append(("cliff headland", *polar(-1150 * S, shore_north(np.array([-1150.0 * S]))[0])))
    LANDMARKS.append(("breakwater", *polar(*cen["breakwater"])))
    LANDMARKS.append(("harbour buildings", *polar(*cen["buildings"])))
    LANDMARKS.append(("island", *polar(*cen["island"])))
    LANDMARKS.append(("beach", *polar(1414.0 * S, shore_north(np.array([1414.0 * S]))[0])))


# ---------------------------------------------------------------- terrain
def smooth_noise(shape, scale_cells, seed):
    rng = np.random.default_rng(seed)
    f = np.fft.fft2(rng.standard_normal(shape))
    ky = np.fft.fftfreq(shape[0])[:, None]
    kx = np.fft.fftfreq(shape[1])[None, :]
    f *= np.exp(-(kx ** 2 + ky ** 2) * (scale_cells ** 2) * 2 * np.pi ** 2)
    n = np.real(np.fft.ifft2(f))
    return n / n.std()


def shore_north(x):
    """y of the mainland shoreline at east coordinate x [m] (scaled by S)."""
    return S * _shore(np.asarray(x) / S)


def _shore(x):
    return (1950 + 180 * np.sin(x / 600) + 120 * np.sin(x / 230 + 1)
            - 620 * np.exp(-((x + 1150) / 260) ** 2)          # headland
            + 260 * np.exp(-((x - 420) / 170) ** 2))          # harbour bay


def mainland():
    xs = np.arange(-3000 * S, 3000 * S + GRID, GRID)
    ys = np.arange(1200 * S, 3300 * S + GRID, GRID)
    X, Y = np.meshgrid(xs, ys)
    d = Y - shore_north(X)                                     # inland distance
    hills = 45 * (1 - np.exp(-np.maximum(d, 0) / (700 * S))) * (0.75 + 0.35 * smooth_noise(X.shape, 25 * S * 10 / GRID, 1))
    beach = 2.5 * np.clip(d / 45, 0, 1)
    head = np.exp(-((X + 1150 * S) / (300 * S)) ** 2)                    # cliff near the headland
    cliff = 26 * head * np.clip(d / 12, 0, 1)
    z = np.where(d > 0, np.maximum(beach + hills * (1 - head), cliff + 6 * head * np.clip(d / (200 * S), 0, 1) + beach * (1 - head)), d / 15)
    z += 1.2 * smooth_noise(X.shape, 2, 2) * (d > 30)          # small roughness inland
    return X, Y, np.maximum(z, -3.0)


def island():
    xs = np.arange(1000 * S, 1900 * S + GRID, GRID)
    ys = np.arange(-650 * S, 50 * S + GRID, GRID)
    X, Y = np.meshgrid(xs, ys)
    cx, cy = 1450 * S * np.sin(np.radians(100)), 1450 * S * np.cos(np.radians(100))
    r = np.hypot((X - cx) / 1.6, Y - cy)
    z = 20 * np.exp(-(r / (95 * S)) ** 2) - 2.0 + 0.8 * smooth_noise(X.shape, 2, 3)
    return X, Y, np.maximum(z, -3.0)


def grid_tris(X, Y, Z, i0, i1, j0, j1):
    """Triangles of the grid cells [i0:i1, j0:j1] that rise above the sea."""
    out = []
    for i in range(i0, min(i1, X.shape[0] - 1)):
        for j in range(j0, min(j1, X.shape[1] - 1)):
            p = [(X[i, j], Y[i, j], Z[i, j]), (X[i, j + 1], Y[i, j + 1], Z[i, j + 1]),
                 (X[i + 1, j + 1], Y[i + 1, j + 1], Z[i + 1, j + 1]), (X[i + 1, j], Y[i + 1, j], Z[i + 1, j])]
            for t in ((p[0], p[1], p[2]), (p[0], p[2], p[3])):
                if max(v[2] for v in t) > 0.05:
                    out.append(t)
    return out


def box_tris(cx, cy, z0, lx, ly, h, yaw_deg=0.0):
    c, s = np.cos(np.radians(yaw_deg)), np.sin(np.radians(yaw_deg))
    corners = []
    for dz in (z0, z0 + h):
        for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
            dx, dy = sx * lx / 2, sy * ly / 2
            corners.append((cx + c * dx - s * dy, cy + s * dx + c * dy, dz))
    q = [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]
    tris = []
    for a, b, cc, d in q:
        tris += [(corners[a], corners[b], corners[cc]), (corners[a], corners[cc], corners[d])]
    return tris


def write_stl(path, tris):
    T = np.asarray(tris, float)
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
    with open(path, "wb") as f:
        f.write(b"halo20 coast lab".ljust(80, b" "))
        f.write(struct.pack("<I", len(T)))
        for k in range(len(T)):
            f.write(struct.pack("<12fH", *n[k], *T[k].ravel(), 0))


def build_land():
    """Write land STLs; return list of (name, path, triangles)."""
    os.makedirs(GEOM, exist_ok=True)
    parts = []
    X, Y, Z = mainland()
    step = int(TILE / GRID)
    k = 0
    for i0 in range(0, X.shape[0] - 1, step):
        for j0 in range(0, X.shape[1] - 1, step):
            tris = grid_tris(X, Y, Z, i0, i0 + step, j0, j0 + step)
            if tris:
                parts.append((f"land_{k:03d}", tris)); k += 1
    Xi, Yi, Zi = island()
    parts.append(("island", grid_tris(Xi, Yi, Zi, 0, Xi.shape[0], 0, Xi.shape[1])))
    # harbour: breakwater from the east side of the bay towards the west, and
    # a quay with buildings on the shore behind it
    bx = 420.0 * S
    sy = shore_north(np.array([bx + 260 * S]))[0]
    parts.append(("breakwater", box_tris(bx + 120 * S, sy - 170 * S, -3, 380 * S, 14, 8.5, yaw_deg=-15)))
    rng = np.random.default_rng(5)
    bld = []
    for n in range(14):
        x = bx - 220 * S + 32 * max(S, 0.8) * n + rng.uniform(-6, 6)
        y = shore_north(np.array([x]))[0] + 45 * max(S, 0.6) + rng.uniform(0, 60 * S)
        bld += box_tris(x, y, 0.0, rng.uniform(14, 26), rng.uniform(12, 30), rng.uniform(6, 24),
                        yaw_deg=rng.uniform(-10, 10))
    parts.append(("buildings", bld))
    # a mast on the headland
    parts.append(("mast", box_tris(-1150 * S, shore_north(np.array([-1150 * S]))[0] + 40 * S, 26, 2, 2, 30)))
    out = []
    for name, tris in parts:
        p = os.path.join(GEOM, name + ".stl")
        write_stl(p, tris)
        out.append((name, p, tris))
    return out


# ---------------------------------------------------------------- bench
def ship_targets():
    return [{"mesh": os.path.join(H.MODELS, mesh), "scale": [s, s, s], "name": nm,
             "range_m": rng, "bearing_deg": brg, "heading_deg": H.heading(brg, asp, bow)}
            for _, mesh, s, nm, bow, rng, brg, asp in SHIPS]


def land_targets(land):
    # land STLs are in world coordinates (x east, y north); the bench mesh
    # frame is x forward, y left: with heading 0 forward = north, left = west,
    # so the files are written as (north, west, z) by bench_mesh().
    return [{"mesh": p, "name": name, "range_m": 0.0, "bearing_deg": 0.0, "heading_deg": 0.0}
            for name, p in land]


def bench_mesh(land):
    """Rewrite land STLs in the bench mesh frame (x north, y west)."""
    out = []
    for name, p, tris in land:
        T = np.asarray(tris, float)
        Tb = np.stack([T[..., 1], -T[..., 0], T[..., 2]], axis=-1)
        q = os.path.join(GEOM, name + "_bench.stl")
        write_stl(q, Tb)
        out.append((name, q))
    return out


def run(tag, config, targets):
    d = os.path.join(OUT, "runs", tag)
    os.makedirs(d, exist_ok=True)
    cfg = os.path.join(d, "radar.json")
    json.dump(config, open(cfg, "w"), indent=1)
    sc = os.path.join(d, "scene.json")
    json.dump({"config": cfg, "radar_height_m": RADAR_H, "rotations": 1, "targets": targets},
              open(sc, "w"), indent=1)
    r = subprocess.run([H.BENCH, sc, d], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(tag + ": " + r.stderr[-2000:])
    print(tag, r.stdout.strip().splitlines()[-1], flush=True)
    meta = json.load(open(os.path.join(d, "meta.json")))
    return np.load(os.path.join(d, "power_000.npy")).astype(float), meta["bin_m"]


def configs():
    base = H.load_jsonc(H.BASE)
    flat = H.halo20(base)
    flat["numerical_sampling"]["max_rays_per_azimuth"] = 60000
    tables = json.load(open(H.TABLES))["models"] if os.path.exists(H.TABLES) else {}
    missing = [s[3] for s in SHIPS if s[3] not in tables]
    for m in missing:
        tables[m] = [[0, 100.0], [180, 100.0]]
    ships = copy.deepcopy(flat)
    ships["simulation_assumptions"]["scattering_model"] = "aspect_rcs"
    ships["aspect_rcs"]["models"] = tables
    ships["aspect_rcs"]["default"] = [[0, 0.0], [180, 0.0]]   # land: no aspect RCS
    land = copy.deepcopy(flat)
    land["simulation_assumptions"]["scattering_model"] = "surf"

    def coherent(c):
        c = copy.deepcopy(c)
        c["antenna"]["horizontal_beamwidth_deg"] = L.SUB
        c["numerical_sampling"]["horizontal_half_span_deg"] = L.SUB / 2
        c["measurement"].update(model="fmcw_hann_coherent")
        return c
    return {"ships_flat": ships, "land_flat": land,
            "ships_coh": coherent(ships), "land_coh": coherent(land)}, missing


# ---------------------------------------------------------------- pictures
def marks():
    m = [{"range_m": r, "bearing_deg": b % 360, "label": lab, "colour": (120, 200, 255), "radius_m": 90}
         for lab, _, _, _, _, r, b, _ in SHIPS]
    m += [{"range_m": r, "bearing_deg": b % 360, "label": lab, "colour": (140, 255, 140), "radius_m": 0}
          for lab, r, b in LANDMARKS]
    return m


def ppi(counts, bin_m, title, sub, path):
    cfg = SimpleNamespace(bin_size_m=bin_m, model=title)
    rgb = R.render(counts, np.ones(counts.shape[0], bool), cfg, marks=marks(), title=title,
                   subtitle=sub, size=900, zoom_m=0)
    R.save_png(rgb, path)


def closeups(images, bin_m):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lm = {lab: (r, b) for lab, r, b in LANDMARKS}
    com = [s_ for s_ in SHIPS if s_[3] == "commando"][0]
    spots = [("harbour: breakwater, buildings, FREMM", *lm["breakwater"], max(60, 450 * S)),
             ("cliff headland", *lm["cliff headland"], max(60, 300 * S)),
             ("island", *lm["island"], max(60, 300 * S)), ("beach", *lm["beach"], max(60, 300 * S)),
             (f"commando {com[5]} m", com[5], com[6], max(40, 120 * S))]
    fig, axes = plt.subplots(len(images), len(spots), figsize=(3.3 * len(spots), 3.3 * len(images)),
                             squeeze=False)
    w = 260
    for i, (name, counts) in enumerate(images.items()):
        c = counts.astype(float)
        bg = np.median(c, axis=0)
        n_az = c.shape[0]
        for j, (lab, rng, brg, half) in enumerate(spots):
            cx, cy = rng * np.sin(np.radians(brg)), rng * np.cos(np.radians(brg))
            v, u = np.mgrid[0:w, 0:w]
            x = cx + ((u + 0.5) / w * 2 - 1) * half
            y = cy - ((v + 0.5) / w * 2 - 1) * half
            az = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
            b = np.clip((np.hypot(x, y) / bin_m).astype(int), 0, c.shape[1] - 1)
            ax = axes[i, j]
            im = ax.imshow((c[az, b] - bg[b]) * 0.5, cmap="inferno", vmin=0, vmax=60,
                           extent=[-half, half, -half, half])
            ax.set_xticks([]); ax.set_yticks([])
            if i == 0:
                ax.set_title(f"{lab}\n(box ±{half} m)", fontsize=8)
            if j == 0:
                ax.set_ylabel(name, fontsize=8)
    fig.colorbar(im, ax=axes, shrink=0.5, label="dB above background")
    fig.suptitle(os.path.basename(os.path.dirname(OUT)) + " lab with a coastline: close-ups (north up)", fontsize=10)
    fig.savefig(os.path.join(OUT, "closeups.png"), dpi=100)


def ship_world_tris():
    """Ship triangles in world coordinates (for the 3D views), as the bench places them."""
    sys.path.insert(0, os.path.join(H.LAB, "results", "xband_rcs_tables_2026-11"))
    import dae_reader
    out = []
    for lab, mesh, s, _, bow, rng, brg, asp in SHIPS:
        T = np.concatenate([t for _, t in dae_reader.load(os.path.join(H.MODELS, mesh))]) * s
        if "dtmb" in mesh:      # as gz-common loads it (no Y_UP turn): undo dae_reader's turn
            V = T.reshape(-1, 3)
            T = np.c_[V[:, 0], V[:, 2], -V[:, 1]].reshape(-1, 3, 3)
        h = np.radians(H.heading(brg, asp, bow))                    # +X heading, clockwise from north
        fwd = np.array([np.sin(h), np.cos(h)]); left = np.array([-np.cos(h), np.sin(h)])
        c = rng * np.array([np.sin(np.radians(brg)), np.cos(np.radians(brg))])
        xy = c + T[..., :1] * fwd + T[..., 1:2] * left
        out.append((lab, np.concatenate([xy, T[..., 2:3]], axis=-1)))
    return out


def views(land, ships):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    fig = plt.figure(figsize=(16, 7.5))
    ax = fig.add_subplot(1, 2, 1)
    X, Y, Z = mainland()
    ax.contourf(X, Y, np.where(Z > 0, Z, np.nan), levels=12, cmap="YlOrBr")
    Xi, Yi, Zi = island()
    ax.contourf(Xi, Yi, np.where(Zi > 0, Zi, np.nan), levels=6, cmap="YlOrBr")
    for name, _, tris in land:
        if name in ("breakwater", "buildings", "mast"):
            T = np.asarray(tris)
            ax.scatter(T[..., 0].ravel(), T[..., 1].ravel(), s=0.5, c="k")
    for lab, T in ships:
        ax.fill(*T[..., :2].reshape(-1, 2)[np.argsort(np.arctan2(*(T[..., :2].reshape(-1, 2) - T[..., :2].reshape(-1, 2).mean(0)).T[::-1]))].T, color="tab:blue")
        cx, cy = T[..., 0].mean(), T[..., 1].mean()
        ax.annotate(lab, (cx, cy), xytext=(cx + 120 * S, cy + 120 * S), fontsize=8, color="tab:blue",
                    arrowprops=dict(arrowstyle="-", color="tab:blue"))
    ax.plot(0, 0, "r^", ms=10); ax.annotate("radar (4 m)", (0, 0), xytext=(60 * S, -180 * S), color="r")
    for r in (1000 * S, 2000 * S, 3000 * S):
        ax.add_patch(plt.Circle((0, 0), r, fill=False, ls=":", color="grey"))
    ax.set_aspect("equal"); ax.set_xlim(-3100 * S, 3100 * S); ax.set_ylim(-3100 * S, 3300 * S)
    ax.set_facecolor("#cfe3f3"); ax.set_title("Top view (x east, y north; land height colour, 0-70 m)")
    ax.set_xlabel("east (m)"); ax.set_ylabel("north (m)")

    ax3 = fig.add_subplot(1, 2, 2, projection="3d")
    step = 3
    Xs, Ys, Zs = X[::step, ::step], Y[::step, ::step], Z[::step, ::step]
    ax3.plot_surface(Xs, Ys, np.where(Zs > 0, Zs, np.nan), cmap="YlOrBr", linewidth=0, antialiased=False)
    ax3.plot_surface(Xi[::2, ::2], Yi[::2, ::2], np.where(Zi[::2, ::2] > 0, Zi[::2, ::2], np.nan), cmap="YlOrBr", linewidth=0)
    for name, _, tris in land:
        if name in ("breakwater", "buildings", "mast"):
            ax3.add_collection3d(Poly3DCollection(np.asarray(tris), facecolor="grey", edgecolor="none"))
    for lab, T in ships:
        ax3.add_collection3d(Poly3DCollection(T[T[..., 2].mean(1) > 0], facecolor="tab:blue", edgecolor="none"))
    ax3.scatter([0], [0], [RADAR_H], c="r", marker="^", s=60)
    ax3.set_xlim(-3000 * S, 3000 * S); ax3.set_ylim(-3000 * S, 3300 * S); ax3.set_zlim(0, 300 * S)
    ax3.set_box_aspect((1, 1, 0.12)); ax3.view_init(elev=18, azim=-110)
    ax3.set_title("3D view from the south-west (height x10)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "scene_views.png"), dpi=95)


def html3d(land, ships):
    """Self-contained three.js page; geometry inline as base64 float32."""
    import base64

    def pack(T):
        return base64.b64encode(np.asarray(T, np.float32).reshape(-1).tobytes()).decode()

    X, Y, Z = mainland()
    s = 2
    groups = [("land", pack(grid_tris(X[::s, ::s], Y[::s, ::s], Z[::s, ::s], 0, 10 ** 6, 0, 10 ** 6)), "#b49a6a")]
    Xi, Yi, Zi = island()
    groups.append(("island", pack(grid_tris(Xi, Yi, Zi, 0, 10 ** 6, 0, 10 ** 6)), "#b49a6a"))
    for name, _, tris in land:
        if name in ("breakwater", "buildings", "mast"):
            groups.append((name, pack(tris), "#8c8c8c"))
    for lab, T in ships:
        groups.append((lab, pack(T), "#2a78d6"))
    labels = [(lab, float(T[..., 0].mean()), float(T[..., 1].mean()), float(T[..., 2].max())) for lab, T in ships]
    labels += [(lab, r * np.sin(np.radians(b)), r * np.cos(np.radians(b)), 60.0) for lab, r, b in LANDMARKS]
    data = json.dumps({"groups": groups, "labels": labels, "radar": RADAR_H, "S": S})
    page = HTML.replace("__DATA__", data)
    open(os.path.join(OUT, "scene_3d.html"), "w").write(page)


HTML = r"""<!doctype html><html><head><meta charset="utf-8"><title>HALO20 lab coast scene</title>
<style>body{margin:0;background:#0d1117;color:#ddd;font:13px sans-serif;overflow:hidden}
#info{position:absolute;top:8px;left:10px;background:#0008;padding:6px 10px;border-radius:6px}
.lab{position:absolute;color:#fff;font-size:12px;pointer-events:none;text-shadow:0 0 3px #000}</style></head><body>
<div id="info"><b>HALO20 lab scene</b> (invented coast). Drag = rotate, wheel = zoom, right-drag = pan.<br>
Blue = LOTUSim ships (true size), grey = breakwater / buildings, red cone = radar (4 m).
Heights x<span id="ex">3</span> <button id="b">toggle height x1 / x3</button></div>
<script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
<script>
const D=__DATA__;
const scene=new THREE.Scene();scene.background=new THREE.Color(0x0d1117);
const cam=new THREE.PerspectiveCamera(50,innerWidth/innerHeight,1,20000);cam.up.set(0,0,1);cam.position.set(-1500*D.S,-3500*D.S,1500*D.S);
const ren=new THREE.WebGLRenderer({antialias:true});ren.setSize(innerWidth,innerHeight);document.body.appendChild(ren.domElement);
const ctl=new THREE.OrbitControls(cam,ren.domElement);ctl.target.set(0,800*D.S,0);ctl.update();
scene.add(new THREE.HemisphereLight(0xffffff,0x334455,0.9));const sun=new THREE.DirectionalLight(0xffffff,0.6);sun.position.set(-1,-2,3);scene.add(sun);
const world=new THREE.Group();scene.add(world);
const sea=new THREE.Mesh(new THREE.PlaneGeometry(8000,8000),new THREE.MeshPhongMaterial({color:0x1d4f7a,transparent:true,opacity:0.85}));world.add(sea);
for(const [name,b64,col] of D.groups){const bin=atob(b64);const buf=new Float32Array(bin.length/4);const dv=new DataView(new ArrayBuffer(bin.length));
 for(let i=0;i<bin.length;i++)dv.setUint8(i,bin.charCodeAt(i));for(let i=0;i<buf.length;i++)buf[i]=dv.getFloat32(i*4,true);
 const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(buf,3));g.computeVertexNormals();
 world.add(new THREE.Mesh(g,new THREE.MeshPhongMaterial({color:col,side:THREE.DoubleSide,flatShading:true})));}
const radar=new THREE.Mesh(new THREE.ConeGeometry(25*D.S,60*D.S,12),new THREE.MeshPhongMaterial({color:0xff3030}));radar.rotation.x=-Math.PI/2;radar.position.set(0,0,D.radar+30*D.S);world.add(radar);
for(const r of [1000*D.S,2000*D.S,3000*D.S]){const c=new THREE.RingGeometry(r-2-2*D.S,r+2+2*D.S,128);world.add(new THREE.Mesh(c,new THREE.MeshBasicMaterial({color:0x6688aa,side:THREE.DoubleSide})));}
let ex=3;world.scale.set(1,1,ex);document.getElementById('b').onclick=()=>{ex=ex==3?1:3;world.scale.set(1,1,ex);document.getElementById('ex').textContent=ex;};
const els=D.labels.map(([t,x,y,z])=>{const e=document.createElement('div');e.className='lab';e.textContent=t;document.body.appendChild(e);return [e,x,y,z];});
addEventListener('resize',()=>{cam.aspect=innerWidth/innerHeight;cam.updateProjectionMatrix();ren.setSize(innerWidth,innerHeight);});
(function loop(){requestAnimationFrame(loop);ctl.update();ren.render(scene,cam);
 for(const [e,x,y,z] of els){const v=new THREE.Vector3(x,y,(z+20)*ex).project(cam);e.style.display=v.z<1?'block':'none';
  e.style.left=((v.x+1)/2*innerWidth)+'px';e.style.top=((1-v.y)/2*innerHeight)+'px';}})();
</script></body></html>"""


def main():
    os.makedirs(OUT, exist_ok=True)
    land = build_land()
    set_landmarks(land)
    print("landmarks", [(l, round(r), round(b)) for l, r, b in LANDMARKS], flush=True)
    print("land parts", len(land), "triangles", sum(len(t) for _, _, t in land), flush=True)
    ships = ship_world_tris()
    views(land, ships)
    html3d(land, ships)
    print("wrote scene_views.png and scene_3d.html", flush=True)
    if "--scene" in sys.argv:
        return
    lt = land_targets(bench_mesh(land))
    st = ship_targets()
    cfgs, missing = configs()
    raw = {"ships_flat": run("ships_flat", cfgs["ships_flat"], st + lt),
           "land_flat": run("land_flat", cfgs["land_flat"], lt),
           "ships_coh": run("ships_coh", cfgs["ships_coh"], st + lt),
           "land_coh": run("land_coh", cfgs["land_coh"], lt)}
    bin_m = raw["ships_flat"][1]
    floor = 10 * np.log10(L.NOISE_W) - 10
    before = raw["ships_flat"][0] + raw["land_flat"][0]
    ksub, _ = L.sub_kernel()
    rng = np.random.default_rng(11)
    real = L.spread(raw["ships_coh"][0] + raw["land_coh"][0], ksub) + rng.exponential(L.NOISE_W, before.shape)
    sub = "HALO20 lab, radar 4 m; ships: MATLAB X-band tables" + (
        f" (100 m2 placeholder: {', '.join(missing)})" if missing else "") + "; land: SURF (uncalibrated)"
    cb, cr = L.to_counts(before, floor), L.to_counts(real, floor)
    ppi(cb, bin_m, "Coast, before: flat beam, no noise", sub, os.path.join(OUT, "ppi_before.png"))
    ppi(cr, bin_m, "Coast, realistic look: soft beam + speckle + noise", sub, os.path.join(OUT, "ppi_realistic.png"))
    closeups({"before": cb, "realistic": cr}, bin_m)
    print("done", flush=True)


if __name__ == "__main__":
    main()
