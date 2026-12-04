"""Shared paths and helpers for the MAS10 lab scripts."""

import copy
import json
import os
import re
import struct
import subprocess

import numpy as np

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(LAB, "build", "scene_runner")
BASE = os.path.join(LAB, "fmcw_radar", "configs", "radar.json")
COMMANDO = os.path.join(LAB, "assets", "models", "commando", "meshes", "commando.dae")

NOISE_W = 5.2e-19  # MAS10 receiver noise per bin [W] (fitted to Navtech SNR figures)
AZ_HALF = 6        # profiles(): azimuth cells either side of the peak
RANGE_HALF = 40    # profiles(): range bins either side of the peak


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


def make_config(name, base, **changes):
    """Copy of base with section__field=value changes, saved; returns its path."""
    c = copy.deepcopy(base)
    c["name"] = name
    for key, value in changes.items():
        section, field = key.split("__")
        c[section][field] = value
    path = os.path.join(LAB, "results", "lab_runs", "configs", name + ".json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(c, open(path, "w"), indent=2)
    return path


def run(name, scene):
    """Write the scene, run the bench, return (power W array, meta)."""
    scene_dir = os.path.join(LAB, "results", "lab_runs", "scenes")
    os.makedirs(scene_dir, exist_ok=True)
    path = os.path.join(scene_dir, name + ".json")
    json.dump(scene, open(path, "w"), indent=2)
    out = os.path.join(LAB, "results", "archive", "runs", name)
    result = subprocess.run([BENCH, path, out], capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(result.stderr)
    meta = json.load(open(os.path.join(out, "meta.json")))
    return np.load(os.path.join(out, "power_000.npy")).astype(float), meta


def report(experiment, lines):
    """Print lines and save them to results/<experiment>/summary.txt."""
    out = os.path.join(LAB, "results", experiment)
    os.makedirs(out, exist_ok=True)
    text = "\n".join(lines)
    open(os.path.join(out, "summary.txt"), "w").write(text + "\n")
    print(text)


def facing(bearing_deg, aspect_deg):
    """Heading that shows the radar aspect_deg (0 bow-on, 90 broadside, 180 stern-on)."""
    return (bearing_deg + 180.0 + aspect_deg) % 360.0


def db(x):
    with np.errstate(divide="ignore"):
        return 10.0 * np.log10(x)


def peak_near(power, meta, range_m, bearing_deg, search_m=12.0, search_cells=6):
    """(azimuth, bin) of the strongest cell near range_m, bearing_deg; None if empty."""
    n, bins = power.shape
    bin_m = meta["bin_m"]
    centre = int(round(bearing_deg / (360.0 / n))) % n
    rows = [(centre + d) % n for d in range(-search_cells, search_cells + 1)]
    lo = max(0, int((range_m - search_m) / bin_m))
    hi = min(bins, int((range_m + search_m) / bin_m) + 1)
    window = power[rows, lo:hi]
    if window.max() <= 0:
        return None
    r, b = np.unravel_index(np.argmax(window), window.shape)
    return rows[r], lo + b


def profiles(power, az, b):
    """Azimuth and range cuts through (az, b), dB relative to the peak."""
    n = power.shape[0]
    peak = power[az, b]
    rows = [(az + d) % n for d in range(-AZ_HALF, AZ_HALF + 1)]
    az_profile = db(np.array([power[r, max(0, b - 1): b + 2].max() for r in rows]) / peak)
    range_profile = db(power[az, b - RANGE_HALF: b + RANGE_HALF + 1] / peak)
    return az_profile, range_profile


def blob(power, meta, az, b, drop_db=20.0):
    """Extent of the cells within drop_db of the peak, connected to it."""
    from scipy import ndimage

    n = power.shape[0]
    peak = power[az, b]
    mask = power >= peak * 10 ** (-drop_db / 10)
    labels, _ = ndimage.label(mask, structure=np.ones((3, 3)))
    own = labels == labels[az, b]
    rows = np.where(own.any(axis=1))[0]
    cols = np.where(own.any(axis=0))[0]
    rows_sorted = np.sort(rows)  # azimuth span with wrap-around
    gaps = np.diff(np.r_[rows_sorted, rows_sorted[0] + n])
    az_cells = n - gaps.max() + 1 if len(rows) > 1 else 1
    return {
        "az_deg": az_cells * 360.0 / n,
        "range_m": (cols.max() - cols.min() + 1) * meta["bin_m"],
        "cells": int(own.sum()),
        "total_dbw": float(db(power[own].sum())),
    }


def widths(profile, centre, step):
    """Widths of a dB profile at -3, -10 and -20 dB, in units of step."""
    out = []
    for drop in (3.0, 10.0, 20.0):
        left = right = centre
        while left > 0 and profile[left - 1] >= -drop:
            left -= 1
        while right < len(profile) - 1 and profile[right + 1] >= -drop:
            right += 1
        out.append((right - left + 1) * step)
    return out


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
