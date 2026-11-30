"""Shared paths and helpers for the MAS10 lab scripts."""

import json
import os
import re
import struct

import numpy as np

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(LAB, "build", "radar_bench")
BASE = os.path.join(LAB, "fmcw_radar", "configs", "radar.json")

NOISE_W = 5.2e-19  # MAS10 receiver noise per bin [W] (fitted to Navtech SNR figures)


def load_jsonc(path):
    """JSON with // comments (radar.json)."""
    return json.loads(re.sub(r"//[^\n]*", "", open(path).read()))


def mas10_config(max_rays=60000):
    """The lab radar.json (MAS10, SURF), noise off, max targeted rays raised."""
    config = load_jsonc(BASE)
    config["numerical_sampling"]["max_rays_per_azimuth"] = max_rays
    config["noise"]["model"] = "none"
    config["simulation_assumptions"]["scattering_model"] = "surf"
    return config


def to_counts(power, floor_dbw):
    """8-bit display: 0.5 dB per count above floor_dbw."""
    db = 10 * np.log10(np.maximum(power, 1e-30))
    return np.clip(np.round((db - floor_dbw) / 0.5), 0, 255).astype(np.uint8)


def box_triangles(centre_x, centre_y, base_z, length_x, width_y, height, yaw_deg=0.0):
    """A rectangular box (12 triangles), rotated yaw_deg about its centre."""
    cos_yaw, sin_yaw = np.cos(np.radians(yaw_deg)), np.sin(np.radians(yaw_deg))
    corners = []
    for z in (base_z, base_z + height):
        for sign_x, sign_y in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
            dx, dy = sign_x * length_x / 2, sign_y * width_y / 2
            corners.append((centre_x + cos_yaw * dx - sin_yaw * dy, centre_y + sin_yaw * dx + cos_yaw * dy, z))
    faces = [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]
    triangles = []
    for a, b, c, d in faces:
        triangles += [(corners[a], corners[b], corners[c]), (corners[a], corners[c], corners[d])]
    return triangles


def write_stl(path, triangles):
    """Save triangles as a binary STL file."""
    tris = np.asarray(triangles, float)
    normals = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-30)
    with open(path, "wb") as f:
        f.write(b"radar lab".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for k in range(len(tris)):
            f.write(struct.pack("<12fH", *normals[k], *tris[k].ravel(), 0))
