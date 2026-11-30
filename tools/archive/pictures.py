"""
Drawing helpers for the lab gallery: radar images (real and simulated)
as top-down pictures in metres, and scene geometry in 3D.

Brightness is shown as dB above the background noise, the same for real
and simulated data, so the two can be compared by eye:
    real: (count - median count at that range) * 0.5 dB
    sim:  10 log10(P / (ln2 * NOISE_W))   (ln2 * mean = median of noise)
"""

import numpy as np
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # tools/ (archived script)

NOISE_W = 5.2e-19
DB_PER_COUNT = 0.5
SCALE_DB = (0.0, 60.0)


def real_db(image, filled):
    counts = image.astype(float)
    background = np.median(counts[filled], axis=0)
    out = (counts - background[None, :]) * DB_PER_COUNT
    out[~filled] = np.nan
    return out


def sim_db(power, noise=False, seed=0):
    p = power.astype(float)
    if noise:
        # Receiver noise only so the picture looks like a real display;
        # then measured the same way as the real data.
        rng = np.random.default_rng(seed)
        p = p + rng.exponential(NOISE_W, size=p.shape)
        with np.errstate(divide="ignore"):
            d = 10 * np.log10(p)
        return d - np.median(d, axis=0)[None, :]
    with np.errstate(divide="ignore"):
        return 10 * np.log10(p / (np.log(2) * NOISE_W))


def to_xy(polar_db, bin_m, centre_xy, half_m, pixels):
    """Top-down picture around centre_xy (x = starboard/east, y = ahead/north)."""
    n, bins = polar_db.shape
    xs = centre_xy[0] + np.linspace(-half_m, half_m, pixels)
    ys = centre_xy[1] + np.linspace(half_m, -half_m, pixels)
    X, Y = np.meshgrid(xs, ys)
    r = np.hypot(X, Y)
    az = (np.degrees(np.arctan2(X, Y)) % 360.0)
    row = np.floor(az / (360.0 / n)).astype(int) % n
    col = np.floor(r / bin_m).astype(int)
    out = np.full(X.shape, np.nan)
    ok = col < bins
    out[ok] = polar_db[row[ok], col[ok]]
    return out, (xs[0], xs[-1], ys[-1], ys[0])


def polar_xy(range_m, bearing_deg):
    b = np.radians(bearing_deg)
    return range_m * np.sin(b), range_m * np.cos(b)


def show(ax, polar_db, bin_m, centre_xy, half_m, pixels=400, title=None, cmap="inferno"):
    img, extent = to_xy(polar_db, bin_m, centre_xy, half_m, pixels)
    ax.set_facecolor("black")
    im = ax.imshow(np.clip(img, *SCALE_DB), extent=extent, cmap=cmap,
                   vmin=SCALE_DB[0], vmax=SCALE_DB[1], interpolation="nearest")
    ax.set_aspect("equal")
    if title:
        ax.set_title(title, fontsize=9)
    ax.tick_params(labelsize=7)
    return im


def draw_triangles(ax, triangles, height_m, colour_by_target=True, alpha=0.9):
    """triangles: N x 10 from the bench (radar frame +X right, +Y up, -Z ahead)."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    import matplotlib.cm as cm

    tri = triangles[:, :9].reshape(-1, 3, 3)
    # To x right, y ahead, z up above the sea.
    world = np.stack([tri[..., 0], -tri[..., 2], tri[..., 1] + height_m], axis=-1)
    normals = np.cross(world[:, 1] - world[:, 0], world[:, 2] - world[:, 0])
    normals /= np.linalg.norm(normals, axis=1, keepdims=True) + 1e-12
    light = np.array([0.3, -0.5, 0.8]) / np.linalg.norm([0.3, -0.5, 0.8])
    shade = 0.35 + 0.65 * np.abs(normals @ light)
    base = cm.tab10(triangles[:, 9].astype(int) % 10)[:, :3] if colour_by_target \
        else np.tile([0.75, 0.75, 0.78], (len(tri), 1))
    colours = np.clip(base * shade[:, None], 0, 1)
    coll = Poly3DCollection(world, facecolors=colours, edgecolors="none", alpha=alpha)
    ax.add_collection3d(coll)
    lo, hi = world.reshape(-1, 3).min(0), world.reshape(-1, 3).max(0)
    return lo, hi


def equal_3d(ax, lo, hi):
    centre = (lo + hi) / 2
    half = (hi - lo).max() / 2
    ax.set_xlim(centre[0] - half, centre[0] + half)
    ax.set_ylim(centre[1] - half, centre[1] + half)
    ax.set_zlim(max(0, centre[2] - half), centre[2] + half)
