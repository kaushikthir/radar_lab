"""Wiki figure for the canal ladder: real capture + steps 0-5 in one labelled grid.

    python3 results/canal/m1_ladder/wiki_figures.py      -> img/ladder_grid.jpg
"""
import json, os
from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
import sys as _s; OUT = os.path.abspath(_s.argv[_s.argv.index("--out") + 1]) if "--out" in _s.argv else HERE
S = json.load(open(os.path.join(OUT, "summary.json")))
F = "/usr/share/fonts/truetype/dejavu/DejaVuSans"
f1, f2 = ImageFont.truetype(F + "-Bold.ttf", 22), ImageFont.truetype(F + ".ttf", 17)
cells = [("Real HALO20 capture", "Simrad display", "real", S["real"])]
for i, s in enumerate(S["steps"]):
    cells.append((f"{i}. {s['title']}", "; ".join(s["changed"])[:80], s["key"], s))
W, H, LAB, GAP = 947, 517, 86, 12
cols = 2
rows = (len(cells) + cols - 1) // cols
g = Image.new("RGB", (cols * W + (cols + 1) * GAP, rows * (H + LAB + GAP) + GAP), "white")
d = ImageDraw.Draw(g)
for i, (t1, t2, key, m) in enumerate(cells):
    x, y = GAP + (i % cols) * (W + GAP), GAP + (i // cols) * (H + LAB + GAP)
    g.paste(Image.open(os.path.join(OUT, "img", key + ".png")).convert("RGB"), (x, y))
    d.text((x + W // 2, y + H + 6), t1, fill="black", font=f1, anchor="mt")
    d.text((x + W // 2, y + H + 33), t2, fill=(80, 80, 80), font=f2, anchor="mt")
    d.text((x + W // 2, y + H + 57), f"blobs {m['width_med']:.1f}° wide, {m['depth_med']:.1f} m deep · holes {m['hole_fraction']:.2f}",
           fill=(20, 60, 160), font=f2, anchor="mt")
g.save(os.path.join(OUT, "img", "ladder_grid.jpg"), quality=85)
print("img/ladder_grid.jpg", g.size)
