"""
Split every triangle of an STL until all edges are <= a maximum length, then
write it for MATLAB's platform(..., UseFileAsMesh=true).

    python3 subdivide.py IN.stl OUT.stl MAX_EDGE_M

Used instead of MATLAB's mesh(p, MaxEdgeLength=...) because that remesher
produced a cluster of ~1 mm triangles on the commando that makes rcs(...,
Solver="PO") return NaN (diag/), and it lets edges grow to ~1.8x the maximum.
Each triangle is cut in two at the midpoint of its longest edge, repeatedly,
until no edge is longer than the maximum, so the geometry is unchanged. Neighbours may split differently (T-vertices);
PO integrates each triangle on its own, checked on the plate in step1b_plate.m.
"""

import math
import struct
import sys

import numpy as np


def read_stl(path):
    b = open(path, "rb").read()
    n = struct.unpack("<I", b[80:84])[0]
    r = np.frombuffer(b[84:], dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")], count=n)
    return r["v"].astype(float)


def write_stl(path, T):
    nrm = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-30)
    rec = np.zeros(len(T), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    rec["n"], rec["v"] = nrm, T
    with open(path, "wb") as f:
        f.write(b"subdivided".ljust(80, b" "))
        f.write(struct.pack("<I", len(T)))
        f.write(rec.tobytes())


def subdivide(T, edge):
    done = []
    while len(T):
        E = np.linalg.norm(T - np.roll(T, 1, axis=1), axis=2)   # edge k: vertex k-1 -> k
        long_ = E.max(axis=1) > edge
        done.append(T[~long_])
        T, E = T[long_], E[long_]
        k = E.argmax(axis=1)                       # longest edge joins vertices k-1 and k
        r = np.arange(len(T))
        a, b, c = T[r, (k - 1) % 3], T[r, k], T[r, (k + 1) % 3]
        m = 0.5 * (a + b)
        T = np.concatenate([np.stack([a, m, c], 1), np.stack([m, b, c], 1)])
    return np.concatenate(done)


if __name__ == "__main__":
    src, dst, edge = sys.argv[1], sys.argv[2], float(sys.argv[3])
    T = subdivide(read_stl(src), edge)
    write_stl(dst, T)
    L = np.linalg.norm(T - np.roll(T, 1, axis=1), axis=2)
    print(f"{dst}: {len(T)} triangles, longest edge {L.max():.4f} m")
