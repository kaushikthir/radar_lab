"""Find where the radar was in the Simrad canal capture (Downloads/1000060933.jpg):
try radar spots along the west wall and the platform, image scale (m/px) and rotation;
score = bright pixels on bank/land, dark pixels on open water. Masks rasterised at 2 m."""
import csv, json, numpy as np
from PIL import Image, ImageDraw
PKG = "/home/kaushik/lotusim_ws/radar_lab/inputs/canal_replica_package/"
im = np.asarray(Image.open("/home/kaushik/Downloads/1000060933.jpg").convert("RGB")).astype(int)
r, g, b = im[..., 0], im[..., 1], im[..., 2]
bright = ((r > 200) & (g > 200) & (b > 200)) | ((b > 120) & (r < 90))
H, W = bright.shape
RX, RY = 475, 261
yy, xx = np.mgrid[8:513:2, 15:945:2]
keep = np.hypot(xx - RX, yy - RY) > 45
px, py = (xx - RX)[keep].astype(float), (-(yy - RY))[keep].astype(float)
val = bright[yy[keep], xx[keep]]
pts = {}
for row in csv.DictReader(open(PKG + "outline_points.csv")):
    pts.setdefault(row["layer"], []).append((float(row["x_east_m"]), float(row["y_north_m"])))
X0, Y1, CELL = -400.0, 400.0, 2.0                          # grid: x from X0, y down from Y1
NX, NY = 700, 900
def raster(poly):
    m = Image.new("L", (NX, NY), 0)
    ImageDraw.Draw(m).polygon([((x - X0) / CELL, (Y1 - y) / CELL) for x, y in poly], fill=1)
    return np.asarray(m, bool)
water = raster(pts["canopy_edge"])
cand = [("platform", 19.37, -46.62)]
for row in csv.DictReader(open(PKG + "canal_cross_sections.csv")):
    wx, wy, ex, ey = (float(row[k]) for k in ("bank_west_x", "bank_west_y", "bank_east_x", "bank_east_y"))
    u = np.array([wx - ex, wy - ey]); u /= np.linalg.norm(u)
    cand.append((row["station"] + "_wall", wx + 2 * u[0], wy + 2 * u[1]))
    cand.append((row["station"] + "_wall_mid", wx + 2 * u[0] + 12.5 * (float(row["chainage_m"]) > 0) * 0, wy + 2 * u[1]))
nb = val.sum()
out = []
for name, x0, y0 in cand:
    for s in np.arange(0.6, 1.61, 0.05):
        for deg in list(range(0, 16, 1)) + list(range(345, 360, 1)):
            c, sn = np.cos(np.radians(deg)), np.sin(np.radians(deg))
            X = x0 + s * (c * px - sn * py); Y = y0 + s * (sn * px + c * py)
            i = ((Y1 - Y) / CELL).astype(int); j = ((X - X0) / CELL).astype(int)
            ok = (i >= 0) & (i < NY) & (j >= 0) & (j < NX)
            ok &= (Y > -790) & (Y < -2)                       # only where the plan is known
            if ok.mean() < 0.6:
                continue
            w = water[i[ok], j[ok]]; v = val[ok]
            if w.mean() < 0.1:
                continue
            # phi correlation between "bright" and "land" (not open water)
            a, bb = v.astype(float), (~w).astype(float)
            score = float(np.corrcoef(a, bb)[0, 1]) if a.std() > 0 and bb.std() > 0 else -1
            out.append((float(score), name, round(x0, 1), round(y0, 1), round(float(s), 2), deg))
out.sort(reverse=True)
for row in out[:12]:
    print("%.3f %-9s x %6.1f y %7.1f  %.2f m/px  rot %3d" % row)
json.dump(out[:50], open("fit_capture_northup_top50.json", "w"))
