"""Canal X-band gain figure, LIBRARY OUTPUT ONLY (no Python blur, sidelobes or noise).
Runs: v3_tests_capture/runs/halo20_no_flat_noise (powers added) and
halo20_no_flat_coherent_noise (coherent), both with the library's thermal noise
(1.27e-15 W). Only display choice: two cut-offs in dB above that noise mean."""
import json, numpy as np
from PIL import Image, ImageDraw
RX, RY, S, W, H = 474, 259, 1.15, 947, 517
NOISE = 1.27e-15
D = "v3_tests_capture/runs/"
def frame(name, wd, bd):
    p = np.load(D + f"{name}/power_000.npy").astype(float); bin_m = json.load(open(D + f"{name}/meta.json"))["bin_m"]
    db = 10 * np.log10(np.maximum(p, 1e-30) / NOISE)
    yy, xx = np.mgrid[0:H, 0:W]; e, n = (xx - RX) * S, (RY - yy) * S
    az = ((np.degrees(np.arctan2(e, n)) % 360) / 360 * p.shape[0]).astype(int) % p.shape[0]
    b = (np.hypot(e, n) / bin_m).astype(int); ok = b < p.shape[1]
    v = np.full((H, W), -400.0); v[ok] = db[az[ok], b[ok]]
    img = np.zeros((H, W, 3), np.uint8); img[v > bd] = (0, 0, 200); img[v > wd] = (255, 255, 255)
    return Image.fromarray(img)
cap = Image.open("/home/kaushik/Downloads/1000060933.jpg").convert("RGB")
from PIL import ImageFont
F = "/usr/share/fonts/truetype/dejavu/DejaVuSans"
f1, f2 = ImageFont.truetype(F + "-Bold.ttf", 22), ImageFont.truetype(F + ".ttf", 18)
panels = [("(a) Real HALO20 capture (Simrad display)", "white and blue as shown by the radar's own display",
           cap.resize((W, H))),
          ("(b) Simulated HALO20: powers added + thermal noise", "white > 40 dB above noise, blue > 30 dB",
           frame("halo20_no_flat_noise", 40, 30)),
          ("(c) Simulated HALO20: coherent summing + thermal noise", "white > 40 dB above noise, blue > 30 dB (same cut-offs as b)",
           frame("halo20_no_flat_coherent_noise", 40, 30)),
          ("(d) Simulated HALO20: coherent summing + thermal noise", "white > 55 dB above noise, blue > 45 dB (cut-offs raised 15 dB)",
           frame("halo20_no_flat_coherent_noise", 55, 45))]
GAP, LAB = 16, 70
out = Image.new("RGB", (W * 2 + GAP * 3, (H + LAB) * 2 + GAP * 2), "white"); d = ImageDraw.Draw(out)
for i, (t1, t2, im) in enumerate(panels):
    x, y = GAP + (i % 2) * (W + GAP), GAP + (i // 2) * (H + LAB + GAP)
    out.paste(im, (x, y))
    d.text((x + W // 2, y + H + 10), t1, fill="black", font=f1, anchor="mt")
    d.text((x + W // 2, y + H + 40), t2, fill=(70, 70, 70), font=f2, anchor="mt")
out.save("v3_tests_capture/xband_gain_library_only.jpg", quality=88)
