"""Canal "same frame" pictures for the wiki: simulated full scene drawn like the Simrad screenshot
(same pixel scale 1.15 m/px, radar at pixel (474, 259), north up, 947 x 517). Two levels:
white = within 30 dB of the brightest cell, blue = within 45 dB [assumed display gain].
Library output only (power_000.npy of v3_tests_capture/runs/<band>_full).

    python3 results/canal/draw_sameframe.py      -> v3_tests_capture/sameframe_{halo20,mas10}_full.jpg
"""
import json, os
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "v3_tests_capture")
RX, RY, S, W, H = 474, 259, 1.15, 947, 517
for band in ("halo20", "mas10"):
    run = os.path.join(D, "runs", f"{band}_full")
    p = np.load(os.path.join(run, "power_000.npy")).astype(float)
    bin_m = json.load(open(os.path.join(run, "meta.json")))["bin_m"]
    db = 10 * np.log10(np.maximum(p, 1e-30))
    top = db.max()
    yy, xx = np.mgrid[0:H, 0:W]
    e, n = (xx - RX) * S, (RY - yy) * S
    az = ((np.degrees(np.arctan2(e, n)) % 360) / 360 * p.shape[0]).astype(int) % p.shape[0]
    b = (np.hypot(e, n) / bin_m).astype(int)
    ok = b < p.shape[1]
    v = np.full((H, W), -400.0)
    v[ok] = db[az[ok], b[ok]]
    img = np.zeros((H, W, 3), np.uint8)
    img[v > top - 45] = (0, 0, 200)
    img[v > top - 30] = (255, 255, 255)
    out = os.path.join(D, f"sameframe_{band}_full.jpg")
    Image.fromarray(img).save(out, quality=90)
    print(out)
