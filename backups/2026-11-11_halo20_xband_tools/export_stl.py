"""
Export the LOTUSim surface vessels to STL for MATLAB rcs, above the waterline.

    python3 export_stl.py

Kept in each model's OWN frame (x, y as in Gazebo), because the sim's
aspect_rcs measures aspect from the model's +X axis. Only the vertical is fixed
where needed, and only triangles with centroid z > 0 are kept.

Mesh used = the mesh Gazebo loads (never the .stl placeholders: commando.stl
and fremm.stl are a few-triangle cube/placeholder):
  wamv      WAM-V-Base.dae (cm -> m)          waterline z = 0 [assumed]
  commando  commando.dae                      waterline z = 0 [assumed]
  pha       pha.dae = commando.dae (same md5), sdf scale 10 -> 80 m
  fremm     fremm.dae (2 nodes)               waterline z = 0 [assumed]
  dtmb      dtmb_cdg_enu.dae, file is z-DOWN (keel and sonar dome at z = +3 m,
            deck at -11..-16 m), turned upright by (x, y, z) -> (x, -y, -z);
            waterline 6.15 m above the keel [assumed: DTMB 5415 design draft]
Writes <name>.stl (binary) and stl_info.json.
"""
import json
import os
import struct

import numpy as np

import dae_reader

HERE = os.path.dirname(os.path.abspath(__file__))
M = "/home/kaushik/lotusim_ws/src/LOTUSim/assets/models/"


def load(p):
    return np.concatenate([t for _, t in dae_reader.load(M + p)])


def undo_yup(T):  # dae_reader applied Y_UP -> Z_UP; DTMB's file is not really Y-up
    V = T.reshape(-1, 3)
    return np.c_[V[:, 0], V[:, 2], -V[:, 1]].reshape(-1, 3, 3)


def above(T):
    T = T[T.mean(axis=1)[:, 2] > 0]
    a = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1)
    return T[a > 1e-9]


def write_stl(path, T):
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
    with open(path, "wb") as f:
        f.write(b"LOTUSim vessel above waterline, m, model frame".ljust(80, b" "))
        f.write(struct.pack("<I", len(T)))
        for k in range(len(T)):
            f.write(struct.pack("<12fH", *n[k], *T[k].ravel(), 0))


def main():
    com = load("commando/meshes/commando.dae")
    d = undo_yup(load("dtmb_hull/meshes/dtmb_cdg_enu.dae"))
    d = d * np.array([1, -1, -1])
    d[..., 2] -= d[..., 2].min() + 6.15
    ships = {"wamv_5m": load("wamv/meshes/WAM-V-Base.dae"),
             "commando_8m": com,
             "pha_80m": com * 10.0,
             "fremm_142m": load("fremm/meshes/fremm.dae"),
             "dtmb_152m": d}
    bow = {"wamv_5m": "+X [assumed, WAM-V convention]", "commando_8m": "-X (pointed end)",
           "pha_80m": "-X (pointed end)", "fremm_142m": "+Y (pointed end); +X is a side",
           "dtmb_152m": "+X (pointed end)"}
    info = {}
    for name, T in ships.items():
        T = above(T)
        write_stl(os.path.join(HERE, name + ".stl"), T)
        V = T.reshape(-1, 3)
        area = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1).sum()
        info[name] = {"triangles": int(len(T)), "min": V.min(0).round(3).tolist(),
                      "max": V.max(0).round(3).tolist(), "area_m2": round(float(area), 1), "bow": bow[name]}
        print(f"{name:12s} {len(T):6d} tris  x {V[:,0].min():7.2f}..{V[:,0].max():6.2f}  y {V[:,1].min():6.2f}..{V[:,1].max():6.2f}"
              f"  z 0..{V[:,2].max():5.2f}  area {area:8.1f} m2  bow {bow[name]}")
    json.dump(info, open(os.path.join(HERE, "stl_info.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
