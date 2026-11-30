"""
Detail geometry for the canal scene (tools/canal_scene.py): trees, parapet, railing,
floats. Shapes follow the site photos of 17 Nov 2026 (west promenade, Coney Island
bank); sizes are [assumed] unless noted.

Trees are a trunk (thin cylinder) plus a crown made of separate small leaf clumps
(one randomly tilted triangle each), not a solid shape, so radar rays can pass
between clumps and reach trees further back, as in a real canopy.
All functions return a list of triangles ((x,y,z),(x,y,z),(x,y,z)), metres,
x east, y north, z up (water z = 0).
"""

import numpy as np


def quad(a, b, c, d):
    return [(a, b, c), (a, c, d)]


def cylinder(x, y, z0, z1, r, n=6):
    """Open cylinder (sides only)."""
    t = np.linspace(0, 2 * np.pi, n + 1)
    p = np.column_stack([x + r * np.cos(t), y + r * np.sin(t)])
    tris = []
    for (ax, ay), (bx, by) in zip(p[:-1], p[1:]):
        tris += quad((ax, ay, z0), (bx, by, z0), (bx, by, z1), (ax, ay, z1))
    return tris


def tilted_cylinder(p0, p1, r, n=5):
    """Cylinder from point p0 to p1 (for branches)."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    axis = p1 - p0
    axis /= np.linalg.norm(axis)
    u = np.cross(axis, [0, 0, 1.0] if abs(axis[2]) < 0.9 else [1.0, 0, 0])
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    t = np.linspace(0, 2 * np.pi, n + 1)
    ring = [r * (np.cos(a) * u + np.sin(a) * v) for a in t]
    tris = []
    for a, b in zip(ring[:-1], ring[1:]):
        tris += quad(tuple(p0 + a), tuple(p0 + b), tuple(p1 + b), tuple(p1 + a))
    return tris


def box(cx, cy, z0, length, width, height, yaw):
    """Box centred on (cx, cy), long side along yaw (rad from east)."""
    c, s = np.cos(yaw), np.sin(yaw)
    pts = []
    for z in (z0, z0 + height):
        for sl, sw in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
            dx, dy = sl * length / 2, sw * width / 2
            pts.append((cx + c * dx - s * dy, cy + s * dx + c * dy, z))
    faces = [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]
    tris = []
    for a, b, cc, d in faces:
        tris += quad(pts[a], pts[b], pts[cc], pts[d])
    return tris


def leaf_cloud(rng, cx, cy, z0, z1, radius, n, size, taper=0.0):
    """n leaf clumps (one random triangle each, edge ~size) inside an ellipsoid from z0
    to z1 with horizontal radius `radius`. taper > 0 narrows the top (cone-like crown)."""
    zc, hz = (z0 + z1) / 2, (z1 - z0) / 2
    tris = []
    while len(tris) < n:
        p = rng.uniform(-1, 1, 3)
        if p @ p > 1:
            continue
        shrink = 1 - taper * (p[2] + 1) / 2
        centre = np.array([cx + radius * shrink * p[0], cy + radius * shrink * p[1], zc + hz * p[2]])
        nrm = rng.normal(size=3)
        nrm /= np.linalg.norm(nrm)
        u = np.cross(nrm, rng.normal(size=3))
        u /= np.linalg.norm(u)
        v = np.cross(nrm, u)
        k = size / np.sqrt(3)
        tris.append(tuple(tuple(centre + k * (np.cos(a) * u + np.sin(a) * v)) for a in (0, 2.094, 4.189)))
    return tris


def casuarina(rng, x, y, base):
    """Tall, straight, narrow crown (photos: 20-25 m stand). [NParks: 20-40 m]"""
    h = rng.uniform(18.0, 27.0)
    r = rng.uniform(2.5, 4.0)
    return (cylinder(x, y, base, base + 0.85 * h, rng.uniform(0.15, 0.25))
            + leaf_cloud(rng, x, y, base + 0.45 * h, base + h, r, 70, 0.7, taper=0.5))


def understory(rng, x, y, base):
    """Small trees and palms in front of the casuarinas (photos: 3-8 m)."""
    h = rng.uniform(3.0, 8.0)
    return (cylinder(x, y, base, base + 0.5 * h, 0.1, n=5)
            + leaf_cloud(rng, x, y, base + 0.3 * h, base + h, 0.4 * h, 30, 0.6))


def rain_tree(rng, x, y, base):
    """Large spreading tree on the promenade (photo 1: broad flat crown, thick trunk)."""
    h = rng.uniform(12.0, 18.0)
    fork = base + 0.35 * h
    tris = cylinder(x, y, base, fork, rng.uniform(0.35, 0.5), n=8)
    for a in rng.uniform(0, 2 * np.pi, 3):
        tris += tilted_cylinder((x, y, fork), (x + 0.25 * h * np.cos(a), y + 0.25 * h * np.sin(a), base + 0.65 * h), 0.2)
    return tris + leaf_cloud(rng, x, y, base + 0.5 * h, base + h, 0.5 * h, 220, 0.9)


def resample(line, step):
    """Points every `step` metres along a polyline, with the unit direction there."""
    line = np.asarray(line, float)
    seg = np.diff(line, axis=0)
    length = np.linalg.norm(seg, axis=1)
    s = np.concatenate([[0], np.cumsum(length)])
    t = np.arange(0, s[-1], step)
    i = np.clip(np.searchsorted(s, t, side="right") - 1, 0, len(seg) - 1)
    f = (t - s[i]) / np.maximum(length[i], 1e-9)
    pts = line[i] + f[:, None] * seg[i]
    dirs = seg[i] / np.maximum(length[i], 1e-9)[:, None]
    return pts, dirs


def railing(line, z_walk, post_step=2.7, height=1.1):
    """Stainless railing (photos): flat posts every ~2.7 m, flat top rail, round mid rail."""
    pts, dirs = resample(line, post_step)
    tris = []
    for (x, y), (dx, dy) in zip(pts, dirs):
        tris += box(x, y, z_walk, 0.10, 0.04, height, np.arctan2(dy, dx))
    for k in range(len(pts) - 1):
        (x0, y0), (x1, y1) = pts[k], pts[k + 1]
        yaw, ln = np.arctan2(y1 - y0, x1 - x0), np.hypot(x1 - x0, y1 - y0)
        tris += box((x0 + x1) / 2, (y0 + y1) / 2, z_walk + height - 0.03, ln, 0.10, 0.03, yaw)   # top rail
        tris += box((x0 + x1) / 2, (y0 + y1) / 2, z_walk + 0.45, ln, 0.05, 0.05, yaw)            # mid rail
    return tris


def parapet(line, z_walk, block=1.6, gap=0.25, height=0.7, thick=0.25):
    """Segmented concrete parapet blocks along the wall top (photos)."""
    pts, dirs = resample(line, block + gap)
    tris = []
    for (x, y), (dx, dy) in zip(pts, dirs):
        tris += box(x + dx * block / 2, y + dy * block / 2, z_walk, block, thick, height, np.arctan2(dy, dx))
    return tris


ICO_V = None


def sphere(x, y, z, r):
    """Low-poly sphere (icosahedron, 20 triangles)."""
    global ICO_V
    if ICO_V is None:
        g = (1 + 5 ** 0.5) / 2
        v = np.array([(-1, g, 0), (1, g, 0), (-1, -g, 0), (1, -g, 0), (0, -1, g), (0, 1, g), (0, -1, -g), (0, 1, -g),
                      (g, 0, -1), (g, 0, 1), (-g, 0, -1), (-g, 0, 1)], float)
        ICO_V = v / np.linalg.norm(v, axis=1, keepdims=True)
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    p = ICO_V * r + [x, y, z]
    return [(tuple(p[a]), tuple(p[b]), tuple(p[c])) for a, b, c in f]


def float_station(x, y):
    """Blue floating station with a white instrument (photos): disc, mast, box."""
    tris = cylinder(x, y, -0.1, 0.4, 1.0, n=10)
    tris += [((x, y, 0.4), (x + np.cos(a), y + np.sin(a), 0.4), (x + np.cos(b), y + np.sin(b), 0.4))
             for a, b in zip(np.linspace(0, 2 * np.pi, 11)[:-1], np.linspace(0, 2 * np.pi, 11)[1:])]
    tris += cylinder(x, y, 0.4, 1.8, 0.08, n=5) + box(x, y, 1.8, 0.3, 0.3, 0.4, 0.0)
    return tris
