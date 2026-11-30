"""Why is the simulated HALO20 so much crisper than the real Simrad capture?

Tests three candidate causes on the canal scene (no flat ground, as in the capture figure),
without changing the fmcw_radar library:

  1. Antenna shape. The lab HALO20 uses a constant (box) 4.9 deg beam. The library has no
     tapered X-band pattern, so: one library run with a beam ONE spoke wide (0.176 deg),
     then each azimuth pattern is applied by convolving along azimuth (rows). For power
     summing this is the same as scanning with that pattern. Check: box kernel vs the
     library's own 4.9 deg box run.
  2. Range resolution. 48 MHz is the Navico maximum sweep; library runs at 24 and 12 MHz.
  4. Display threshold. The tapered beam at three cut-off pairs.
  (3, the radar's own processing such as target expansion, cannot be simulated: unknown.)

Measurement: blobs (connected white/blue regions) in each picture and in the real
capture, 80-450 m from the radar; median azimuth width [deg] and range depth [m].

    python3 results/canal/xband_detail/run.py [--redraw]
"""
import copy, json, os, sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(LAB, "tools"))
import canal_scene as S  # noqa: E402

BASE_RUN = os.path.join(LAB, "results", "canal", "v3_tests_capture", "runs", "halo20_no_flat")
CAPTURE = "/home/kaushik/Downloads/1000060933.jpg"
C = 299792458.0
N_AZ = 2048
STEP = 360.0 / N_AZ
NOISE = 1.27e-15                      # thermal noise mean used in the capture figure [W]
RX, RY, PX_M, W, H = 474, 259, 1.15, 947, 517   # capture geometry (tools/canal_v3_tests.py)
REDRAW = "--redraw" in sys.argv

S.OUT = HERE
S.RADAR_HEIGHT_M = json.load(open(os.path.join(BASE_RUN, "scene.json")))["radar_height_m"]
BASE_CFG = json.loads(open(os.path.join(BASE_RUN, "radar.json")).read())
TARGETS = json.loads(open(os.path.join(BASE_RUN, "scene.json")).read().replace("results/canal_2026-11/", "results/canal/"))["targets"]


# ------------------------------------------------------------------ library runs
def run(name, cfg):
    if REDRAW or not os.path.exists(os.path.join(HERE, "runs", name, "power_000.npy")):
        return S.scan(name, cfg, TARGETS)
    return S.load_run(name)


def bandwidth(b_hz):
    c = copy.deepcopy(BASE_CFG)
    c["waveform"]["bandwidth_hz"] = b_hz
    c["sensor"]["range_bin_size_m"] = C / (2 * b_hz)
    return c


def narrow():
    c = copy.deepcopy(BASE_CFG)
    c["antenna"]["horizontal_beamwidth_deg"] = STEP
    c["numerical_sampling"]["horizontal_half_span_deg"] = STEP / 2
    return c


# ------------------------------------------------------------------ azimuth patterns
T = np.arange(-int(40 / STEP), int(40 / STEP) + 1) * STEP     # offsets [deg]


def k_box():
    return (np.abs(T) <= 2.45).astype(float)


def k_gauss():
    """Tapered: Gaussian one-way, 4.9 deg at -3 dB, sidelobe floor -25 dB (|t|<=10) / -30 dB
    [assumed, as tools/halo20_look.py]. Two-way = squared."""
    g = np.exp(-4 * np.log(2) * T ** 2 / 4.9 ** 2)
    g = np.maximum(g, np.where(np.abs(T) <= 10, 10 ** -2.5, 10 ** -3.0))
    return g ** 2


def k_sinc():
    """Uniform aperture: one-way sinc^2 with 4.9 deg at -3 dB, first sidelobe -13.3 dB
    (worst case for an untapered array). Two-way = squared."""
    g = np.sinc(0.4429 * T / 2.45) ** 2
    return g ** 2


def spread(p, k):
    half = len(k) // 2
    out = np.zeros_like(p)
    for i, w in enumerate(k):
        if w > 1e-9:
            out += w * np.roll(p, i - half, axis=0)
    return out


# ------------------------------------------------------------------ pictures + blobs
def frame(p, bin_m, white_db=40, blue_db=30):
    db = 10 * np.log10(np.maximum(p, 1e-30) / NOISE)
    yy, xx = np.mgrid[0:H, 0:W]
    e, n = (xx - RX) * PX_M, (RY - yy) * PX_M
    az = ((np.degrees(np.arctan2(e, n)) % 360) / 360 * p.shape[0]).astype(int) % p.shape[0]
    b = (np.hypot(e, n) / bin_m).astype(int)
    ok = b < p.shape[1]
    v = np.full((H, W), -400.0)
    v[ok] = db[az[ok], b[ok]]
    img = np.zeros((H, W, 3), np.uint8)
    img[v > blue_db] = (0, 0, 200)
    img[v > white_db] = (255, 255, 255)
    return img


def capture():
    img = np.array(Image.open(CAPTURE).convert("RGB").resize((W, H)))
    img[:9, :] = 0
    img[:, :16] = 0                                             # light frame of the screenshot
    return img


def blobs(img):
    r, g, b = (img[..., i].astype(int) for i in range(3))
    mask = ((r > 150) & (g > 150) & (b > 150)) | ((b > 110) & (r < 90) & (g < 90))
    lab, n = ndimage.label(mask)
    yy, xx = np.mgrid[0:H, 0:W]
    e, nn = (xx - RX) * PX_M, (RY - yy) * PX_M
    rng = np.hypot(e, nn)
    brg = np.degrees(np.arctan2(e, nn)) % 360
    out = []
    for i, sl in enumerate(ndimage.find_objects(lab), 1):
        m = lab[sl] == i
        if m.sum() < 8:
            continue
        rr, bb = rng[sl][m], brg[sl][m]
        if not 80 <= rr.mean() <= 450:
            continue
        bb = (bb - bb.mean() + 180) % 360 - 180                 # unwrap around the blob
        out.append((np.ptp(bb), np.ptp(rr), int(m.sum())))
    return np.array(out) if out else np.zeros((0, 3))


def stats(img):
    bl = blobs(img)
    small = bl[(bl[:, 0] < 20) & (bl[:, 1] < 60)] if len(bl) else bl  # isolated blobs only
    return {"blobs": int(len(small)),
            "az_width_deg_median": round(float(np.median(small[:, 0])), 2) if len(small) else None,
            "range_depth_m_median": round(float(np.median(small[:, 1])), 2) if len(small) else None,
            "lit_pixels": int((img.sum(2) > 0).sum())}


def main():
    base = np.load(os.path.join(BASE_RUN, "power_000.npy")).astype(float)
    bin_m = json.load(open(os.path.join(BASE_RUN, "meta.json")))["bin_m"]
    p24, b24 = run("halo20_bw24", bandwidth(24e6))
    p12, b12 = run("halo20_bw12", bandwidth(12e6))
    pn, bn = run("halo20_narrow", narrow())
    n12 = narrow()
    n12["waveform"]["bandwidth_hz"], n12["sensor"]["range_bin_size_m"] = 12e6, C / (2 * 12e6)
    pn12, bn12 = run("halo20_narrow_bw12", n12)

    # calibrate narrow + box against the library's own 4.9 deg box run
    box = spread(pn, k_box())
    lit = base > NOISE * 1e3
    cal = float(np.median(base[lit] / np.maximum(box[lit], 1e-40)))
    corr = float(np.corrcoef(10 * np.log10(base[lit]), 10 * np.log10(np.maximum(cal * box[lit], 1e-40)))[0, 1])
    print(f"calibration: library box / (narrow * box kernel) = {cal:.3f}, dB correlation {corr:.3f}")
    gauss, sinc = cal * spread(pn, k_gauss()), cal * spread(pn, k_sinc())

    panels = [
        ("Real HALO20 capture", "Simrad display", capture()),
        ("Lab HALO20 as now", "box beam 4.9°, 48 MHz (3.1 m)", frame(base, bin_m)),
        ("Check: narrow run + box", f"should match previous; corr {corr:.2f}", frame(cal * box, bn)),
        ("1. Tapered beam", "Gaussian 4.9°, sidelobes −25 dB", frame(gauss, bn)),
        ("1. Untapered beam", "sinc² 4.9°, sidelobes −13 dB", frame(sinc, bn)),
        ("2. 24 MHz", "box beam, 6.2 m range cell", frame(p24, b24)),
        ("2. 12 MHz", "box beam, 12.5 m range cell", frame(p12, b12)),
        ("1+2. Tapered + 12 MHz", "Gaussian 4.9°, 12.5 m range cell", frame(cal * spread(pn12, k_gauss()), bn12)),
        ("4. Tapered, cut-offs −10 dB", "white > 30, blue > 20 dB above noise", frame(gauss, bn, 30, 20)),
        ("4. Tapered, cut-offs +10 dB", "white > 50, blue > 40 dB above noise", frame(gauss, bn, 50, 40)),
    ]
    rows = []
    for t1, t2, img in panels:
        s = stats(img)
        rows.append({"panel": t1, "detail": t2, **s})
        print(rows[-1])
    json.dump({"calibration": cal, "calibration_db_corr": corr, "rows": rows},
              open(os.path.join(HERE, "summary.json"), "w"), indent=1)

    F = "/usr/share/fonts/truetype/dejavu/DejaVuSans"
    f1, f2 = ImageFont.truetype(F + "-Bold.ttf", 20), ImageFont.truetype(F + ".ttf", 16)
    cols, gap, lab_h = 2, 14, 92
    nrow = (len(panels) + cols - 1) // cols
    out = Image.new("RGB", (cols * W + (cols + 1) * gap, nrow * (H + lab_h + gap) + gap), "white")
    d = ImageDraw.Draw(out)
    for i, ((t1, t2, img), row) in enumerate(zip(panels, rows)):
        x, y = gap + (i % cols) * (W + gap), gap + (i // cols) * (H + lab_h + gap)
        out.paste(Image.fromarray(img), (x, y))
        d.text((x + W // 2, y + H + 6), t1, fill="black", font=f1, anchor="mt")
        d.text((x + W // 2, y + H + 32), t2, fill=(70, 70, 70), font=f2, anchor="mt")
        d.text((x + W // 2, y + H + 56),
               f"isolated blobs: median {row['az_width_deg_median']}° wide, {row['range_depth_m_median']} m deep "
               f"(n={row['blobs']})", fill=(20, 60, 160), font=f2, anchor="mt")
    out.save(os.path.join(HERE, "xband_detail_grid.jpg"), quality=88)


if __name__ == "__main__":
    main()
