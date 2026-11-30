"""
Step 2: export LOTUSim ship meshes to STL for MATLAB (above the waterline only).

    python3 export_stl.py

Reads the .dae files with ../xband_check_python_po/rawdae.py (applies every
node's transform). Same preparation as the Python run (ships.py there):
FREMM is turned so its length lies along x, (x, y, z) -> (y, -x, z); only
triangles whose centroid is above z = 0 are kept. Units: metres, x = length,
z = up. Writes binary STLs and stl_extents.json.
"""

import json
import os
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "xband_check_python_po"))
import rawdae  # noqa: E402

MODELS = os.path.expanduser("~/lotusim_ws/radar_lab/assets/models")


def load(name):
    parts = rawdae.load(os.path.join(MODELS, name, "meshes", name + ".dae"))
    for node, T in parts:
        P = T.reshape(-1, 3)
        print(f"  {name} node {node}: {len(T)} triangles, min {P.min(0).round(2)}, max {P.max(0).round(2)}")
    return np.concatenate([T for _, T in parts])


def prep(T, length_along_y=False):
    if length_along_y:
        T = T[..., [1, 0, 2]] * np.array([1.0, -1.0, 1.0])
    return T[T[:, :, 2].mean(axis=1) > 0]


def write_stl(path, T):
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
    rec = np.zeros(len(T), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    rec["n"], rec["v"] = n, T
    with open(path, "wb") as f:
        f.write(b"LOTUSim ship, metres, x length, z up".ljust(80, b" "))
        f.write(struct.pack("<I", len(T)))
        f.write(rec.tobytes())


def main():
    com = prep(load("commando"))
    fre = prep(load("fremm"), length_along_y=True)
    ships = [("ship1_commando_8m", com, 1.0),
             ("ship2_commando_45m", com, 45 / 7.98),
             ("ship3_fremm_103m", fre, 103 / 142.3),
             ("ship4_fremm_142m", fre, 1.0)]
    out = {}
    for name, T, s in ships:
        T = T * s
        write_stl(os.path.join(HERE, name + ".stl"), T)
        P = T.reshape(-1, 3)
        e1, e2 = T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]
        area = float(0.5 * np.linalg.norm(np.cross(e1, e2), axis=1).sum())
        out[name] = {"scale": s, "triangles": len(T), "min_m": P.min(0).round(3).tolist(),
                     "max_m": P.max(0).round(3).tolist(), "surface_area_m2": round(area, 1)}
        print(f"{name:20s} x{s:.4f}  {len(T):7d} tris  extent {np.ptp(P, 0).round(2)} m  area {area:9.1f} m2")
    json.dump(out, open(os.path.join(HERE, "stl_extents.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
