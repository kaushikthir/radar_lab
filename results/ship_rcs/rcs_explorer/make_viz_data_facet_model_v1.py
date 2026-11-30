"""
Data for the Ship RCS Explorer page: MATLAB RCS curves + a per-facet "where the echo
comes from" estimate on each LOTUSim mesh.

    python3 make_viz_data.py

Per-facet estimate [derived, mine, NOT MATLAB]: triangles in one plane are merged into a panel;
each panel is treated as a flat metal
plate seen from the radar direction d (az from model +X, el 0.5 deg):
    sigma_i = 4 pi A^2 / lam^2 * cos^2(theta) * 1 / (1 + (k L sin theta)^2) * visible_i
A = area, L = sqrt(A), theta = angle between facet normal (two-sided) and d. The last factor
is the envelope of the flat-plate sinc^2 pattern (no nulls, so 0.25 deg sampling can't miss
a lobe). visible_i = fraction of the facet's sample points not hidden behind other parts
(z-buffer on area-weighted points, 1 deg steps). Single bounce, no interference between
facets, no sea. Heat per 5 deg sector = mean over 20 sub-angles.

Output: data/<ship>.bin + data/index.json
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
XT = os.path.join(HERE, "..", "xband_tables_matlab")
FF = os.path.join(HERE, "..", "matlab_farfield_rerun")
OUT = os.path.join(HERE, "data")
C0 = 299792458.0
EL = 0.5
SHIPS = {  # file: (label, bow azimuth from +X, deg)
    "commando_8m": ("Commando 8 m", 180.0),
    "pha_80m": ("PHA 80 m", 180.0),
    "fremm_142m": ("FREMM 142 m", 90.0),
    "dtmb_152m": ("DTMB 5415 hull 152 m", 0.0),
}
BANDS = {"x": 9.41e9, "w": 76.5e9}


def read_stl(path):
    raw = open(path, "rb").read()
    n = np.frombuffer(raw, "<u4", 1, 80)[0]
    rec = np.frombuffer(raw, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), n, 84)
    return rec["v"].astype(float)


def csv_sigma(path):
    if not os.path.exists(path):
        return None
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    s = d[:, 1]
    return [None if not np.isfinite(v) else round(float(10 * np.log10(max(v, 1e-12))), 2) for v in s]


def visibility(tri, ndir=360, npts=300000, rng=np.random.default_rng(3)):
    v0, v1, v2 = tri[:, 0], tri[:, 1], tri[:, 2]
    area = 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)
    cnt = np.maximum(1, np.round(npts * area / area.sum())).astype(int)
    fid = np.repeat(np.arange(len(tri)), cnt)
    r1, r2 = rng.random(len(fid)), rng.random(len(fid))
    s = np.sqrt(r1)
    pts = (1 - s)[:, None] * v0[fid] + (s * (1 - r2))[:, None] * v1[fid] + (s * r2)[:, None] * v2[fid]
    spacing = np.sqrt(area.sum() / len(fid))
    cell = 2.5 * spacing
    vis = np.zeros((ndir, len(tri)), np.float32)
    e = np.radians(EL)
    for i, az in enumerate(np.radians(np.arange(ndir) * 360.0 / ndir)):
        d = np.array([np.cos(e) * np.cos(az), np.cos(e) * np.sin(az), np.sin(e)])
        u = np.array([-np.sin(az), np.cos(az), 0.0])
        w = np.cross(d, u)
        depth = pts @ d
        iu = np.floor(pts @ u / cell).astype(np.int64)
        iw = np.floor(pts @ w / cell).astype(np.int64)
        iu -= iu.min(); iw -= iw.min()
        key = iu * (iw.max() + 1) + iw
        best = np.full(key.max() + 1, -np.inf)
        np.maximum.at(best, key, depth)
        seen = depth >= best[key] - 2 * cell
        vis[i] = np.bincount(fid, seen, len(tri)) / cnt
    return vis, area


def panels(tri, area, ang_deg=0.5, off_m=0.01):
    """Group triangles lying in one plane (normal within ang_deg, offset within off_m):
    a flat side split into many triangles reflects as one mirror."""
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-30
    flip = (n[:, 2] < -1e-9) | ((np.abs(n[:, 2]) <= 1e-9) & ((n[:, 1] < -1e-9) | ((np.abs(n[:, 1]) <= 1e-9) & (n[:, 0] < 0))))
    n[flip] *= -1
    off = np.einsum("ij,ij->i", n, tri.mean(1))
    a = np.radians(ang_deg)
    key = np.column_stack([np.round(n / a), np.round(off / off_m)]).astype(np.int64)
    _, pid = np.unique(key, axis=0, return_inverse=True)
    return n, pid.ravel()


def facet_sigma(tri, area, vis, f, sub=4):
    """Per-panel flat-plate PO: rectangle of the panel's real extent along its horizontal (Lh)
    and in-plane vertical (Lv) axes, envelope of sinc^2 in each; shared back to its triangles
    by visible area."""
    lam = C0 / f; k = 2 * np.pi / lam
    n, pid = panels(tri, area)
    P = pid.max() + 1
    # panel axes from the area-weighted panel normal
    npan = np.zeros((P, 3)); np.add.at(npan, pid, n * area[:, None])
    npan /= np.linalg.norm(npan, axis=1, keepdims=True) + 1e-30
    h = np.cross([0, 0, 1.0], npan)
    bad = np.linalg.norm(h, axis=1) < 1e-6
    h[bad] = [1.0, 0, 0]
    h /= np.linalg.norm(h, axis=1, keepdims=True)
    v = np.cross(npan, h)
    ext = []
    for ax in (h, v):
        proj = np.einsum("fkj,fj->fk", tri, ax[pid])                 # (F,3)
        lo = np.full(P, np.inf); hi = np.full(P, -np.inf)
        np.minimum.at(lo, pid, proj.min(1)); np.maximum.at(hi, pid, proj.max(1))
        ext.append(hi - lo)
    Lh, Lv = ext
    Atot = np.bincount(pid, area, P)
    # a triangle fills half its bounding box: keep the true area, shrink the box to match
    fill = np.sqrt(Atot / np.maximum(Lh * Lv, 1e-30)); Lh, Lv = Lh * fill, Lv * fill
    e = np.radians(EL)
    ndir = vis.shape[0] * sub
    sig = np.zeros((ndir, len(tri)), np.float32)
    for j in range(ndir):
        az = np.radians(j * 360.0 / ndir)
        d = np.array([np.cos(e) * np.cos(az), np.cos(e) * np.sin(az), np.sin(e)])
        av = area * vis[(j // sub) % vis.shape[0]]
        Ap = np.bincount(pid, av, P)
        c = np.abs(npan @ d)
        g = c ** 2 / ((1 + (k * Lh * (h @ d)) ** 2) * (1 + (k * Lv * (v @ d)) ** 2))
        sp = 4 * np.pi * Ap ** 2 / lam ** 2 * g
        sig[j] = sp[pid] * av / np.maximum(Ap[pid], 1e-30)
    print(f"   {f/1e9:.2f} GHz: {len(tri)} triangles -> {P} flat panels", flush=True)
    return sig


def main():
    os.makedirs(OUT, exist_ok=True)
    index = {}
    for name, (label, bow) in SHIPS.items():
        tri = read_stl(os.path.join(XT, name + ".stl"))
        vis, area = visibility(tri)
        F = len(tri)
        verts = tri.reshape(-1, 3).astype(np.float32)
        blobs = [verts.tobytes()]
        bands = {}
        for b, f in BANDS.items():
            sig = facet_sigma(tri, area, vis, f)
            sectors = sig.reshape(72, 20, F).mean(1)          # 5 deg sectors
            allround = sig.mean(0)
            total = 10 * np.log10(sig.sum(1).reshape(360, 4).mean(1))   # incoherent sum, 1 deg
            top = 10 * np.log10(sectors.max() + 1e-30)
            # dB quantised: 0 = 50 dB or more below the brightest facet-sector, 250 = brightest
            q = lambda a: np.clip(np.round((10 * np.log10(a + 1e-30) - (top - 50)) * 5), 0, 250).astype(np.uint8)
            blobs += [q(sectors).tobytes(), q(allround[None]).tobytes()]
            share = sectors / sectors.sum(1, keepdims=True)
            top10 = np.sort(share, 1)[:, ::-1][:, :max(1, F // 10)].sum(1)
            bands[b] = {"top_db": round(float(top), 2), "facet_sum_db": [round(float(v), 2) for v in total],
                        "top10pct_share": round(float(np.median(top10)), 3)}
        tag = {"x": "", "w": ""}
        bands["x"]["matlab"] = {"0.5": csv_sigma(os.path.join(XT, f"{name}_HH.csv")),
                                "3": csv_sigma(os.path.join(XT, f"{name}_HH_el3.csv")), "kind": "near-field"}
        bands["w"]["matlab"] = {"0.5": csv_sigma(os.path.join(FF, f"{name}_HH_el0.5_76.5GHz.csv")),
                                "3": csv_sigma(os.path.join(FF, f"{name}_HH_el3_76.5GHz.csv")), "kind": "far-field"}
        open(os.path.join(OUT, name + ".bin"), "wb").write(b"".join(blobs))
        index[name] = {"label": label, "bow_az": bow, "faces": F, "area_m2": round(float(area.sum()), 1),
                       "bbox": [tri.reshape(-1, 3).min(0).round(2).tolist(), tri.reshape(-1, 3).max(0).round(2).tolist()],
                       "bands": bands}
        for b in bands:
            m = bands[b]["matlab"]["0.5"]
            mm = None if m is None else np.median([v for v in m if v is not None])
            print(f"{name:12s} {b}  MATLAB median {mm}  facet-sum median {np.median(bands[b]['facet_sum_db']):.1f} dBsm"
                  f"  top10% facets carry {bands[b]['top10pct_share']:.2f}", flush=True)
    json.dump(index, open(os.path.join(OUT, "index.json"), "w"))


if __name__ == "__main__":
    main()
