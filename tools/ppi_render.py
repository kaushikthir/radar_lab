"""
Draw one MAS10 rotation as a PPI picture (radar at the centre) with
optional circles + labels, so every analysis can be checked by eye.

Used by colraw_video.py (one frame per rotation) and by analysis
scripts:

    import ppi_render as R
    rgb = R.render(image, filled, cfg, marks=[
        {"range_m": 919, "bearing_deg": 271, "label": "support ship",
         "colour": (255, 60, 60), "radius_m": 30}],
        title="fog rotation 0")
    R.save_png(rgb, "fog_000.png")

Conventions
- Radar azimuth 0 is up, clockwise (the radar's own frame; on the test
  vessels this is about the bow, e.g. 4.5 deg off in the harbour file).
- Colour = dB above the per-range median background, 0.5 dB per count
  (same measure as all the other analysis). 0 dB black -> 60 dB yellow.
- Azimuths the radar did not send this rotation are grey.
"""

import numpy as np
from PIL import Image, ImageDraw, ImageFont

DB_PER_COUNT = 0.5
DB_MAX = 60.0


def _font(size):
    try:
        from matplotlib import font_manager
        return ImageFont.truetype(font_manager.findfont("DejaVu Sans"), size)
    except Exception:
        return ImageFont.load_default()


def _colour_table():
    try:
        from matplotlib import cm
        table = (cm.get_cmap("inferno")(np.linspace(0, 1, 256))[:, :3] * 255)
    except Exception:
        x = np.linspace(0, 1, 256)
        table = np.stack([255 * x, 255 * x ** 2, 80 * x ** 4], axis=1)
    return table.astype(np.uint8)


_TABLE = _colour_table()
_LOOKUP = {}


def excess_db(image, filled):
    """dB above the per-range median background."""
    counts = image.astype(np.float32)
    rows = filled if filled is not None and filled.any() else slice(None)
    background = np.median(counts[rows], axis=0)
    return (counts - background[None, :]) * DB_PER_COUNT


def _lookup(n_az, n_bins, bin_m, range_max, size):
    key = (n_az, n_bins, round(bin_m, 6), round(range_max, 2), size)
    if key not in _LOOKUP:
        y, x = np.mgrid[0:size, 0:size]
        dx = (x + 0.5) / size * 2 - 1
        dy = (y + 0.5) / size * 2 - 1
        r = np.hypot(dx, dy)
        angle = np.mod(np.arctan2(dx, -dy), 2 * np.pi)
        az = (angle / (2 * np.pi) * n_az).astype(np.int32) % n_az
        b = (r * range_max / bin_m).astype(np.int32)
        outside = (r >= 1.0) | (b >= n_bins)
        _LOOKUP[key] = (az, np.clip(b, 0, n_bins - 1), outside)
    return _LOOKUP[key]


def polar_to_xy(range_m, bearing_deg, range_max, size, panel_x0=0):
    """Pixel of (range, radar azimuth) in the PPI square."""
    half = size / 2
    a = np.radians(bearing_deg)
    return (panel_x0 + half + range_m / range_max * half * np.sin(a),
            half - range_m / range_max * half * np.cos(a))


def render(image, filled, cfg, marks=(), title="", subtitle="",
           range_max=None, size=900, panel=260, db_max=DB_MAX, zoom_m=60.0):
    """
    RGB uint8 array (size x size+panel). marks: dicts with range_m,
    bearing_deg, and optional label, colour (r,g,b), radius_m, note.
    zoom_m: half-width of the zoomed inset around the first mark (0 = off).
    """
    n_az, n_bins = image.shape
    bin_m = cfg.bin_size_m
    full = n_bins * bin_m
    range_max = min(range_max or full, full)

    db = excess_db(image, filled)
    level = np.clip(db / db_max * 255, 0, 255).astype(np.uint8)
    # One pixel spans several range bins: show the strongest of them, so a
    # small target can't fall between samples.
    pool = max(1, int(range_max / (size / 2) / bin_m))
    if pool > 1:
        cut = n_bins // pool * pool
        pooled = level[:, :cut].reshape(n_az, -1, pool).max(axis=2)
        az, b, outside = _lookup(n_az, pooled.shape[1], bin_m * pool, range_max, size)
        ppi = _TABLE[pooled[az, b]]
    else:
        az, b, outside = _lookup(n_az, n_bins, bin_m, range_max, size)
        ppi = _TABLE[level[az, b]]
    if filled is not None:
        ppi[~filled[az] & ~outside] = (70, 70, 70)
    ppi[outside] = (18, 20, 26)

    canvas = Image.new("RGB", (size + panel, size), (18, 20, 26))
    canvas.paste(Image.fromarray(ppi), (0, 0))
    draw = ImageDraw.Draw(canvas)
    small, normal, big = _font(13), _font(15), _font(18)
    half = size / 2

    # Range rings every "nice" step, bearing ticks every 30 deg.
    step = next(s for s in (25, 50, 100, 200, 250, 500, 1000, 2000)
                if range_max / s <= 6)
    ring = (90, 160, 200)
    for r_m in np.arange(step, range_max + 1e-6, step):
        rp = r_m / range_max * half
        draw.ellipse([half - rp, half - rp, half + rp, half + rp], outline=ring)
        draw.text((half + 4, half - rp + 2), f"{r_m:.0f} m", fill=ring, font=small)
    for deg in range(0, 360, 30):
        x0, y0 = polar_to_xy(0.97 * range_max, deg, range_max, size)
        x1, y1 = polar_to_xy(range_max, deg, range_max, size)
        draw.line([x0, y0, x1, y1], fill=ring)
        tx, ty = polar_to_xy(0.91 * range_max, deg, range_max, size)
        draw.text((tx - 10, ty - 7), f"{deg}°", fill=ring, font=small)

    # Marks: circle + label + leader line.
    for m in marks:
        colour = tuple(m.get("colour", (60, 255, 120)))
        x, y = polar_to_xy(m["range_m"], m["bearing_deg"], range_max, size)
        rp = max(9.0, m.get("radius_m", 25.0) / range_max * half)
        draw.ellipse([x - rp, y - rp, x + rp, y + rp], outline=colour, width=2)
        label = str(m.get("label", ""))
        if m.get("note"):
            label += f"\n{m['note']}"
        if label:
            lx, ly = x + rp + 8, y - rp - 18
            draw.line([x + rp * 0.7, y - rp * 0.7, lx, ly + 8], fill=colour)
            draw.multiline_text((lx + 2, ly), label, fill=colour, font=small,
                                stroke_width=2, stroke_fill=(0, 0, 0))

    # Side panel: title, settings, colour bar, legend of marks.
    px = size + 14
    draw.multiline_text((px, 12), title, fill=(235, 235, 235), font=big, spacing=4)
    info = (f"{subtitle}\n" if subtitle else "") + (
        f"model {cfg.model or '?'}\n{n_az} az, {bin_m:.4f} m bins\n"
        f"recorded range {full:.0f} m\nshown {range_max:.0f} m\n"
        f"azimuth 0° up, clockwise\ngrey = azimuth not received\npixel = strongest bin it covers")
    draw.multiline_text((px, 80), info, fill=(190, 190, 190), font=normal, spacing=4)
    bar_top, bar_h = 300, 300
    for i in range(bar_h):
        c = tuple(int(v) for v in _TABLE[int(255 * (1 - i / bar_h))])
        draw.line([px, bar_top + i, px + 22, bar_top + i], fill=c)
    for v in range(0, int(db_max) + 1, 10):
        yy = bar_top + bar_h * (1 - v / db_max)
        draw.text((px + 28, yy - 7), f"{v} dB", fill=(200, 200, 200), font=small)
    draw.text((px, bar_top - 22), "dB above background", fill=(200, 200, 200), font=small)
    y = bar_top + bar_h + 20
    if marks and zoom_m:
        y = _inset(canvas, draw, level, filled, n_az, bin_m, marks[0], zoom_m,
                   px, y, panel - 28, small)
    seen = []
    for m in marks:
        key = (m.get("group") or m.get("label"), tuple(m.get("colour", (60, 255, 120))))
        if key[0] and key not in seen and len(seen) < 8:
            seen.append(key)
            draw.ellipse([px, y + 2, px + 12, y + 14], outline=key[1], width=2)
            draw.text((px + 18, y), str(key[0]).split("\n")[0][:28], fill=key[1], font=small)
            y += 20
    return np.asarray(canvas)


def _inset(canvas, draw, level, filled, n_az, bin_m, mark, zoom_m, x0, y0, w, font):
    """Full-resolution close-up (north = azimuth 0) around one mark."""
    cx = mark["range_m"] * np.sin(np.radians(mark["bearing_deg"]))
    cy = mark["range_m"] * np.cos(np.radians(mark["bearing_deg"]))
    v, u = np.mgrid[0:w, 0:w]
    x = cx + ((u + 0.5) / w * 2 - 1) * zoom_m
    y = cy - ((v + 0.5) / w * 2 - 1) * zoom_m
    az = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
    b = (np.hypot(x, y) / bin_m).astype(int)
    inside = b < level.shape[1]
    rgb = _TABLE[level[az, np.clip(b, 0, level.shape[1] - 1)]]
    if filled is not None:
        rgb[~filled[az]] = (70, 70, 70)
    rgb[~inside] = (18, 20, 26)
    draw.text((x0, y0), f"zoom ±{zoom_m:.0f} m, full resolution", fill=(200, 200, 200), font=font)
    canvas.paste(Image.fromarray(rgb), (x0, y0 + 18))
    colour = tuple(mark.get("colour", (60, 255, 120)))
    c = x0 + w / 2, y0 + 18 + w / 2
    rp = max(6.0, mark.get("radius_m", 25.0) / zoom_m * w / 2)
    draw.ellipse([c[0] - rp, c[1] - rp, c[0] + rp, c[1] + rp], outline=colour, width=1)
    bar = 20.0 / zoom_m * w / 2
    draw.line([x0 + 6, y0 + 18 + w - 8, x0 + 6 + bar, y0 + 18 + w - 8], fill=(255, 255, 255), width=2)
    draw.text((x0 + 10 + bar, y0 + 18 + w - 16), "20 m", fill=(255, 255, 255), font=font)
    return y0 + 18 + w + 10


def save_png(rgb, path):
    Image.fromarray(rgb).save(path)
