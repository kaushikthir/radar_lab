"""
Data for the Ship RCS Explorer page.

    python3 make_viz_data.py

For each LOTUSim mesh (commando, PHA, FREMM, DTMB) and band (HALO20 9.41 GHz, MAS10 76.5 GHz):
- RCS vs azimuth at 0.5 and 3 deg grazing from po.py: coherent physical optics with the exact
  integral over every triangle (passes the analytic flat plate to 0.03 dB and the sphere to
  0.6 dB at W-band; MATLAB's rcs gives +2.6 to +20.5 dB on the same spheres).
  Lit = facing the radar (two-sided) and not hidden behind another part (z-buffer on
  area-weighted sample points, 1 deg steps). Single bounce, perfect metal, no sea.
- Heat map: echo from each patch of the hull. Triangles are binned in cubes of side L/60
  (L = ship length); the PO amplitudes in each cube are added with their phases, the power
  |sum|^2 is shared back to the triangles by |amplitude|, and averaged over 5 deg sectors
  (20 sub-angles 0.25 deg apart) at 0.5 deg grazing.
- MATLAB rcs curves for comparison (X-band tables: near-field Range; W-band commando:
  far-field Range), as computed.

Output: data/<ship>.bin (float32 vertices, then per band: uint8 heat [72 sectors x F],
uint8 all-round heat [F]) + data/index.json.
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import po                                                         # noqa: E402

XT = os.path.join(HERE, "..", "xband_tables_matlab")
FF = os.path.join(HERE, "..", "matlab_farfield_rerun")
OUT = os.path.join(HERE, "data")
SHIPS = {  # file: (label, bow azimuth from +X, deg)
    "commando_8m": ("Commando 8 m", 180.0),
    "pha_80m": ("PHA 80 m", 180.0),
    "fremm_142m": ("FREMM 142 m", 90.0),
    "dtmb_152m": ("DTMB 5415 hull 152 m", 0.0),
}
BANDS = {"x": 9.41e9, "w": 76.5e9}
SUB = 4                     # 0.25 deg steps for the heat map


def read_stl(path):
    raw = open(path, "rb").read()
    n = np.frombuffer(raw, "<u4", 1, 80)[0]
    rec = np.frombuffer(raw, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), n, 84)
    return rec["v"].astype(float)


def direction(az_deg, el_deg):
    a, e = np.radians(az_deg), np.radians(el_deg)
    return np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])


def visibility(tri, el, ndir=360, npts=300000, seed=3):
    """Fraction of each triangle not hidden behind other parts, seen from (az, el)."""
    rng = np.random.default_rng(seed)
    v0, v1, v2 = tri[:, 0], tri[:, 1], tri[:, 2]
    area = 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)
    cnt = np.maximum(1, np.round(npts * area / area.sum())).astype(int)
    fid = np.repeat(np.arange(len(tri)), cnt)
    r1, r2 = rng.random(len(fid)), rng.random(len(fid))
    s = np.sqrt(r1)
    pts = (1 - s)[:, None] * v0[fid] + (s * (1 - r2))[:, None] * v1[fid] + (s * r2)[:, None] * v2[fid]
    cell = 2.5 * np.sqrt(area.sum() / len(fid))
    vis = np.zeros((ndir, len(tri)), np.float32)
    for i in range(ndir):
        az = np.radians(i * 360.0 / ndir)
        d = direction(i * 360.0 / ndir, el)
        u = np.array([-np.sin(az), np.cos(az), 0.0]); w = np.cross(d, u)
        depth = pts @ d
        iu = np.floor(pts @ u / cell).astype(np.int64); iw = np.floor(pts @ w / cell).astype(np.int64)
        iu -= iu.min(); iw -= iw.min()
        key = iu * (iw.max() + 1) + iw
        best = np.full(key.max() + 1, -np.inf)
        np.maximum.at(best, key, depth)
        vis[i] = np.bincount(fid, depth >= best[key] - 2 * cell, len(tri)) / cnt
    return vis


def csv_db(path):
    if not os.path.exists(path):
        return None
    s = np.loadtxt(path, delimiter=",", skiprows=1)[:, 1]
    return [None if not np.isfinite(v) else round(float(10 * np.log10(max(v, 1e-12))), 2) for v in s]


def main():
    os.makedirs(OUT, exist_ok=True)
    index = {}
    for name, (label, bow) in SHIPS.items():
        tri = read_stl(os.path.join(XT, name + ".stl"))
        F = len(tri)
        lo, hi = tri.reshape(-1, 3).min(0), tri.reshape(-1, 3).max(0)
        cube = np.max(hi[:2] - lo[:2]) / 60
        cid = np.unique(np.floor((tri.mean(1) - lo) / cube).astype(np.int64), axis=0, return_inverse=True)[1].ravel()
        ncube = cid.max() + 1
        vis = {0.5: visibility(tri, 0.5), 3: visibility(tri, 3.0)}
        blobs = [tri.reshape(-1, 3).astype(np.float32).tobytes()]
        bands = {}
        for b, f in BANDS.items():
            curves = {}
            for el in (0.5, 3):
                c = np.array([po.sigma(po.contributions(tri, direction(az, el), f, np.ones(F, bool)) * vis[el][az], f)
                              for az in range(360)])
                curves[str(el)] = [round(float(v), 2) for v in 10 * np.log10(c + 1e-12)]
            heat = np.zeros((360 * SUB, F), np.float32)
            for j in range(360 * SUB):
                az = j / SUB
                c = po.contributions(tri, direction(az, 0.5), f, np.ones(F, bool)) * vis[0.5][int(az) % 360]
                cs = np.bincount(cid, c.real, ncube) + 1j * np.bincount(cid, c.imag, ncube)
                mag = np.abs(c); msum = np.bincount(cid, mag, ncube)
                heat[j] = 4 * np.pi / (po.C0 / f) ** 2 * np.abs(cs[cid]) ** 2 * mag / np.maximum(msum[cid], 1e-30)
            sectors = heat.reshape(72, 20 * SUB // 4 * 1, F) if False else heat.reshape(72, 5 * SUB, F).mean(1)
            allround = heat.mean(0)
            top = float(10 * np.log10(sectors.max() + 1e-30))
            q = lambda a: np.clip(np.round((10 * np.log10(a + 1e-30) - (top - 50)) * 5), 0, 250).astype(np.uint8)
            blobs += [q(sectors).tobytes(), q(allround[None]).tobytes()]
            share = np.sort(sectors / sectors.sum(1, keepdims=True), 1)[:, ::-1]
            bands[b] = {"po": curves, "top_db": round(top, 2),
                        "cube_sum_db": [round(float(v), 2) for v in 10 * np.log10(sectors.sum(1))],
                        "top1pct_share": round(float(np.median(share[:, :max(1, F // 100)].sum(1))), 3)}
        bands["x"]["matlab"] = {"0.5": csv_db(os.path.join(XT, f"{name}_HH.csv")),
                                "3": csv_db(os.path.join(XT, f"{name}_HH_el3.csv")), "kind": "near-field Range"}
        bands["w"]["matlab"] = {"0.5": csv_db(os.path.join(FF, f"{name}_HH_el0.5_76.5GHz.csv")),
                                "3": csv_db(os.path.join(FF, f"{name}_HH_el3_76.5GHz.csv")), "kind": "far-field Range"}
        open(os.path.join(OUT, name + ".bin"), "wb").write(b"".join(blobs))
        index[name] = {"label": label, "bow_az": bow, "faces": F, "area_m2": round(float(np.linalg.norm(np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0]), axis=1).sum() / 2), 1),
                       "bbox": [lo.round(3).tolist(), hi.round(3).tolist()], "cube_m": round(float(cube), 3), "bands": bands}
        for b in bands:
            med = lambda a: None if a is None else round(float(np.median([v for v in a if v is not None])), 1)
            print(f"{name:12s} {b}  PO median 0.5/3: {med(bands[b]['po']['0.5'])}/{med(bands[b]['po']['3'])}  "
                  f"MATLAB: {med(bands[b]['matlab']['0.5'])}/{med(bands[b]['matlab']['3'])}  "
                  f"top 1% triangles carry {bands[b]['top1pct_share']:.2f}", flush=True)
    json.dump(index, open(os.path.join(OUT, "index.json"), "w"))


if __name__ == "__main__":
    main()
