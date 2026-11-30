"""
Switch-test grid picture in the Radar Lab Wiki style (img/switch_grid.jpg).

    python3 tools/wiki_switch_grid.py            # HALO20 (X-band)
    python3 tools/wiki_switch_grid.py --mas10    # MAS10 (W-band), from tools/mas10_switch_test.py

Reads the saved runs of tools/switch_test.py (results/coast_scene/halo20/switch_test/runs/)
and summary.json; draws a 4 x 3 grid of round panels, 1440 x 1152 px:
  - first panel: the reference, M2.1 with every switch off (dB above -160 dBW, inferno 0-80);
  - other panels: dB change against that reference per cell (blue darker, red brighter,
    clipped at +-20 dB; cells empty in both stay grey); title "<switch> . <n> % changed".
Output: results/coast_scene/halo20/switch_test/switch_grid_wiki.jpg
"""

import json
import os
import sys

import numpy as np
from matplotlib import colormaps
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageDraw, ImageFont

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAS10 = "--mas10" in sys.argv
BAND_DIR = os.path.join(LAB, "results", "coast_scene/mas10" if MAS10 else "coast_scene/halo20", "switch_test")
RUNS = os.path.join(BAND_DIR, "runs")
OUT = os.path.join(BAND_DIR, "switch_grid_wiki.jpg")
FLOOR_DBW = 10 * np.log10(5.2e-19) - 10 if MAS10 else -160.0
DB_PER_COUNT = 0.5
W, H, COLS = 1440, 1152, 4
DISC, X0, DX, Y0, DY = 333, 18, 357, 46, 380
BG, DISC_GREY, TEXT, TITLE_REF = (11, 14, 19), (30, 33, 38), (220, 225, 230), (240, 196, 130)
DIFF = LinearSegmentedColormap.from_list("bluered", [
    (0.0, "#a6d8ff"), (0.375, "#3d8bd6"), (0.5, "#1e2126"), (0.625, "#cf4a3a"), (1.0, "#f8b09a")])

PANELS = [  # (title, run names whose powers are added)
    ("psf none", ["psf_none"]), ("multipath", ["multipath"]), ("rain", ["rain"]), ("fog", ["fog"]),
    ("doppler", ["doppler"]), ("coherent", ["coherent"]), ("clutter", ["clutter"]), ("noise", ["noise"])]
if MAS10:
    PANELS.insert(1, ("antenna off", ["antenna_off"]))
ORDER = ["aspect RCS", "psf none", "multipath", "rain", "fog", "doppler", "coherent", "clutter", "noise"]


def font(size):
    from matplotlib import font_manager
    return ImageFont.truetype(font_manager.findfont("DejaVu Sans"), size)


def load(names):
    p = sum(np.load(os.path.join(RUNS, n, "power_000.npy")).astype(float) for n in names)
    bin_m = json.load(open(os.path.join(RUNS, names[0], "meta.json")))["bin_m"]
    return p, bin_m


def counts(p):
    db = 10 * np.log10(np.maximum(p, 1e-30))
    return np.clip(np.round((db - FLOOR_DBW) / DB_PER_COUNT), 0, 255)


def polar(values, bin_m, pool_fn):
    """values (az x bins) -> DISC x DISC image values (NaN outside the disc), pooled per pixel."""
    n_az, n_bins = values.shape
    range_max = n_bins * bin_m
    pool = max(1, int(range_max / (DISC / 2) / bin_m))
    cut = n_bins // pool * pool
    pooled = pool_fn(values[:, :cut].reshape(n_az, -1, pool), axis=2)
    y, x = np.mgrid[0:DISC, 0:DISC]
    dx, dy = (x + 0.5) / DISC * 2 - 1, (y + 0.5) / DISC * 2 - 1
    r = np.hypot(dx, dy)
    az = (np.mod(np.arctan2(dx, -dy), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
    b = np.clip((r * range_max / (bin_m * pool)).astype(int), 0, pooled.shape[1] - 1)
    img = pooled[az, b].astype(float)
    img[r >= 1] = np.nan
    return img


def strongest_change(a, axis=2):
    """Per pixel, the change with the largest magnitude (keeps sign); NaN if all empty."""
    i = np.argmax(np.abs(np.nan_to_num(a, nan=0.0)), axis=axis)
    out = np.take_along_axis(a, np.expand_dims(i, axis), axis=axis).squeeze(axis)
    all_empty = np.all(np.isnan(a), axis=axis)
    out[all_empty] = np.nan
    out[~all_empty & np.isnan(out)] = 0.0
    return out


def main():
    pct = {row["switch"].split(" (")[0].replace("_", " "): row["cells_changed_pct"]
           for row in json.load(open(os.path.join(os.path.dirname(RUNS), "summary.json")))}
    base_p, bin_m = load(["baseline"])
    base_c = counts(base_p)

    canvas = Image.new("RGB", (W, H), BG)
    draw = ImageDraw.Draw(canvas)
    f_title, f_small = font(17), font(15)

    def place(k, rgb_disc, title, colour):
        col, row = k % COLS, k // COLS
        x, y = X0 + col * DX, Y0 + row * DY
        canvas.paste(Image.fromarray(rgb_disc), (x, y), Image.fromarray(rgb_disc[..., 3]) if rgb_disc.shape[2] == 4 else None)
        draw.text((x, y - 28), title, fill=colour, font=f_title)

    def to_rgba(img, cmap, lo, hi, empty=None):
        rgba = (cmap(np.clip((np.nan_to_num(img, nan=lo) - lo) / (hi - lo), 0, 1)) * 255).astype(np.uint8)
        if empty is not None:
            rgba[empty] = (*DISC_GREY, 255)
        rgba[np.isnan(img), 3] = 0
        return rgba

    ref = polar(base_c * DB_PER_COUNT, bin_m, np.max)
    place(0, to_rgba(ref, colormaps["inferno"], 0, 80), "M2.1 reference (all switches off)", TITLE_REF)

    panels = [("aspect RCS", ["aspect_rcs_ships", "aspect_rcs_land"])] + PANELS
    for k, (title, names) in enumerate(panels, start=1):
        c = counts(load(names)[0])
        diff = (c - base_c) * DB_PER_COUNT
        diff[(c == 0) & (base_c == 0)] = np.nan
        img = polar(diff, bin_m, strongest_change)
        inside = ~np.isnan(polar(np.zeros_like(diff), bin_m, np.max))
        empty = inside & np.isnan(img)
        img[empty] = 0.0
        key = {"aspect RCS": "aspect rcs"}.get(title, title)
        p = pct.get(key, 0.0)
        place(k, to_rgba(img, DIFF, -20, 20, empty=empty), f"{title} · {p:.1f} % changed", TEXT)

    # colour bar in the free slots of the last row
    free_from = (len(panels) + 1) % COLS
    bx0 = X0 + free_from * DX + (60 if free_from < COLS - 1 else 0)
    bx1, by = X0 + (COLS - 1) * DX + DISC, 987
    ramp = (DIFF(np.linspace(0, 1, bx1 - bx0))[:, :3] * 255).astype(np.uint8)
    canvas.paste(Image.fromarray(np.repeat(ramp[None], 26, axis=0)), (bx0, by))
    for v in range(-20, 21, 5):
        x = bx0 + (v + 20) / 40 * (bx1 - bx0)
        label = f"{v:d}".replace("-", "−")
        draw.line([(x, by + 26), (x, by + 31)], fill=TEXT)
        draw.text((x - draw.textlength(label, font=f_small) / 2, by + 34), label, fill=TEXT, font=f_small)
    cap = "dB change vs M2.1 reference (red = brighter, blue = darker)"
    lines = [cap] if draw.textlength(cap, font=f_small) <= bx1 - bx0 else \
        ["dB change vs M2.1 reference", "(red = brighter, blue = darker)"]
    for i, line in enumerate(lines):
        draw.text(((bx0 + bx1) / 2 - draw.textlength(line, font=f_small) / 2, by + 58 + 20 * i), line,
                  fill=TEXT, font=f_small)
    canvas.save(OUT, quality=90)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
