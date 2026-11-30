"""
Round radar picture (PPI) in the Radar Lab Wiki style.

    import wiki_ppi
    wiki_ppi.save(counts, bin_m, labels, "ppi.jpg")

Style (matched to the wiki's img/ppi_before.jpg):
  - 1000 x 1000 px, page background #0b0e13, radar disc black;
  - colour = dB above the display floor (counts x 0.5 dB), inferno, 0 (black) to 60 dB (white);
    each pixel shows the strongest range bin it covers;
  - thin grey range rings every 1 km with a small "N km" label under each;
  - short text labels only: ships light blue, land light green; no circles, no title, no side panel.

counts: uint8 array (azimuths x range bins), 0.5 dB per count above the display floor.
labels: list of (text, range_m, bearing_deg, kind, (dx, dy)) where kind is "ship" or "land"
        and (dx, dy) is the pixel offset of the text from the feature.
"""

import numpy as np
from PIL import Image, ImageDraw, ImageFont

SIZE = 1000
MARGIN = 24
BG = (11, 14, 19)
RING = (52, 62, 74)
RING_TEXT = (122, 134, 148)
SHIP = (150, 190, 225)
LAND = (150, 200, 140)
DB_PER_COUNT = 0.5
DB_MAX = 60.0


def _font(size):
    try:
        from matplotlib import font_manager
        return ImageFont.truetype(font_manager.findfont("DejaVu Sans"), size)
    except Exception:
        return ImageFont.load_default()


def _table():
    from matplotlib import colormaps
    return (colormaps["inferno"](np.linspace(0, 1, 256))[:, :3] * 255).astype(np.uint8)


def render(counts, bin_m, labels=(), range_max=None, ring_step_m=1000.0):
    n_az, n_bins = counts.shape
    range_max = range_max or n_bins * bin_m
    radius = SIZE / 2 - MARGIN
    centre = SIZE / 2

    level = np.clip(counts.astype(float) * DB_PER_COUNT / DB_MAX * 255, 0, 255).astype(np.uint8)
    pool = max(1, int(range_max / radius / bin_m))
    if pool > 1:
        cut = n_bins // pool * pool
        level = level[:, :cut].reshape(n_az, -1, pool).max(axis=2)
    cell = bin_m * pool

    y, x = np.mgrid[0:SIZE, 0:SIZE]
    dx, dy = (x + 0.5 - centre) / radius, (y + 0.5 - centre) / radius
    r = np.hypot(dx, dy)
    az = (np.mod(np.arctan2(dx, -dy), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
    b = np.clip((r * range_max / cell).astype(int), 0, level.shape[1] - 1)
    rgb = _table()[level[az, b]]
    rgb[r >= 1.0] = BG

    img = Image.fromarray(rgb)
    draw = ImageDraw.Draw(img)
    small, text = _font(13), _font(15)
    ring = ring_step_m
    while ring <= range_max + 1e-6:
        rr = ring / range_max * radius
        draw.ellipse([centre - rr, centre - rr, centre + rr, centre + rr], outline=RING, width=1)
        label = f"{ring / 1000:g} km"
        w = draw.textlength(label, font=small)
        draw.text((centre - w / 2, centre + rr + 4), label, fill=RING_TEXT, font=small)
        ring += ring_step_m
    for name, range_m, bearing_deg, kind, (ox, oy) in labels:
        a = np.radians(bearing_deg)
        px = centre + range_m / range_max * radius * np.sin(a)
        py = centre - range_m / range_max * radius * np.cos(a)
        w = draw.textlength(name, font=text)
        draw.text((px + ox - w / 2, py + oy - 9), name, fill=SHIP if kind == "ship" else LAND, font=text)
    return img


def save(counts, bin_m, labels, path, **kw):
    img = render(counts, bin_m, labels, **kw)
    img.save(path, quality=92) if path.lower().endswith((".jpg", ".jpeg")) else img.save(path)
    return path
