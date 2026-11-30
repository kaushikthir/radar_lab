"""
Make an upright, floating DTMB hull for the lab radar bench.

    python3 tools/make_dtmb_upright.py

Why: src/LOTUSim/assets/models/dtmb_hull/meshes/dtmb_cdg_enu.dae is stored
z-DOWN. Loaded as-is (gz-common, pose 0 in model.sdf) the hull is upside down
and mostly under the sea: keel at +3.0 m, deck at -16.2 m.
The MATLAB RCS table (results/ship_rcs/xband_tables_matlab/export_stl.py) was made
on the upright hull, so the lab geometry must match it.

What it does (same steps as export_stl.py, but keeps the WHOLE hull, not only
the part above water, so the sea plane cuts it like any other ship):
  1. load the .dae as gz-common does (dae_reader, then undo its Y_UP turn)
  2. turn it upright: roll 180 deg about the bow axis, (x, y, z) -> (x, -y, -z)
     (a rotation, not a mirror; bow stays at +X)
  3. lower it so the waterline is 6.15 m above the keel
     [assumed: DTMB 5415 design draft], i.e. keel at z = -6.15 m
Output: radar_lab/assets/models/dtmb_hull/meshes/dtmb_upright.stl (binary STL, metres, model frame:
x = bow, y = port, z = up). Check printed: z from -6.15 to about +13.0 m.
"""

import os
import struct
import sys

import numpy as np

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(LAB, "results", "ship_rcs/xband_tables_matlab"))
import dae_reader  # noqa: E402

SOURCE = os.path.join(LAB, "assets", "models", "dtmb_hull", "meshes", "dtmb_cdg_enu.dae")
OUTPUT = os.path.join(LAB, "assets", "models", "dtmb_hull", "meshes", "dtmb_upright.stl")
DRAFT_M = 6.15


def main():
    tris = np.concatenate([t for _, t in dae_reader.load(SOURCE)])
    vertices = tris.reshape(-1, 3)
    as_gazebo = np.c_[vertices[:, 0], vertices[:, 2], -vertices[:, 1]]       # step 1
    print(f"as Gazebo loads it: z {as_gazebo[:, 2].min():7.2f} .. {as_gazebo[:, 2].max():6.2f} m")
    upright = as_gazebo * np.array([1.0, -1.0, -1.0])                         # step 2
    upright[:, 2] -= upright[:, 2].min() + DRAFT_M                            # step 3
    print(f"upright, floating:  z {upright[:, 2].min():7.2f} .. {upright[:, 2].max():6.2f} m, "
          f"x {upright[:, 0].min():.1f} .. {upright[:, 0].max():.1f} m")
    tris = upright.reshape(-1, 3, 3)

    normals = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-30)
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    with open(OUTPUT, "wb") as f:
        f.write(b"DTMB hull upright, waterline z=0, m, x=bow".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for k in range(len(tris)):
            f.write(struct.pack("<12fH", *normals[k], *tris[k].ravel(), 0))
    print("wrote", OUTPUT, len(tris), "triangles")


if __name__ == "__main__":
    main()
