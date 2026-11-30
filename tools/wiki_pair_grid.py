"""
Close-up grid in the Radar Lab Wiki style (as img/coherent_closeups.jpg): square
close-ups, each titled "<feature> . <variant>", box half-size in the corner.

    import wiki_pair_grid
    wiki_pair_grid.save(panels, bin_m, "out.jpg", cols=4)

panels: list of (title, counts, range_m, bearing_deg, half_m); counts = uint8 azimuths x
range bins, 0.5 dB per count above the display floor. Colour: inferno, 0-60 dB.
"""

import numpy as np
from matplotlib import colormaps
from PIL import Image, ImageDraw

import wiki_ppi

PANEL, GAP_X, TITLE_H, MARGIN = 356, 30, 40, 23
BG, BORDER, TEXT, CORNER = (11, 14, 19), (52, 62, 74), (220, 225, 230), (160, 170, 200)


def crop(counts, bin_m, range_m, bearing_deg, half_m, size=PANEL):
    n_az = counts.shape[0]
    cx, cy = range_m * np.sin(np.radians(bearing_deg)), range_m * np.cos(np.radians(bearing_deg))
    v, u = np.mgrid[0:size, 0:size]
    x = cx + ((u + 0.5) / size * 2 - 1) * half_m
    y = cy - ((v + 0.5) / size * 2 - 1) * half_m
    az = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_az).astype(int) % n_az
    b = np.clip((np.hypot(x, y) / bin_m).astype(int), 0, counts.shape[1] - 1)
    level = np.clip(counts[az, b].astype(float) * 0.5 / 60.0, 0, 1)
    return (colormaps["inferno"](level)[..., :3] * 255).astype(np.uint8)


def save(panels, bin_m, path, cols=4):
    rows = (len(panels) + cols - 1) // cols
    w = MARGIN * 2 + cols * PANEL + (cols - 1) * GAP_X
    h = MARGIN + rows * (TITLE_H + PANEL) + (rows - 1) * 2 + MARGIN
    img = Image.new("RGB", (w, h), BG)
    draw = ImageDraw.Draw(img)
    title_font, corner_font = wiki_ppi._font(19), wiki_ppi._font(15)
    for i, (title, counts, range_m, bearing_deg, half_m) in enumerate(panels):
        col, row = i % cols, i // cols
        x = MARGIN + col * (PANEL + GAP_X)
        y = MARGIN + row * (TITLE_H + PANEL + 2)
        draw.text((x, y + 10), title, fill=TEXT, font=title_font)
        img.paste(Image.fromarray(crop(counts, bin_m, range_m, bearing_deg, half_m)), (x, y + TITLE_H))
        draw.rectangle([x, y + TITLE_H, x + PANEL - 1, y + TITLE_H + PANEL - 1], outline=BORDER)
        draw.text((x + 12, y + TITLE_H + PANEL - 30), f"±{half_m:g} m", fill=CORNER, font=corner_font)
    img.save(path, quality=90)
    return path
