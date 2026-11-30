"""
W-band (76.5 GHz) aspect-RCS tables converted from the MATLAB X-band (9.41 GHz) tables.

    python3 convert_tables.py

sigma_W(psi) = sigma_X(psi) * (76.5 / 9.41) ** n
  n = 0.5  DEFAULT. Skolnik/Knott ship formula sigma = 52 sqrt(f_MHz) D^1.5 [empirical fit
           to measured ships at 3.25-23 cm wavelength, Radar Handbook ch. 11] -> +4.6 dB.
           Extrapolated: the fit's data stop near 9 GHz.
  n = 2    upper bound: flat metal panel (4 pi A^2 / lambda^2) -> +18.2 dB.
Why not MATLAB at 76.5 GHz directly (diag/plate_wband.log): 2 m plate 14 dB low at any mesh,
faceted sphere 21-31 dB high (flat facets act as mirrors at 3.9 mm; LOTUSim meshes are coarse).
Writes aspect_rcs_wband_el<el>_n<n>.json (same format as the X-band ones).
"""
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "xband_rcs_tables_2026-11")
RATIO = 76.5 / 9.41

for path in sorted(glob.glob(os.path.join(SRC, "aspect_rcs_xband_el*.json"))):
    x = json.load(open(path))
    el = os.path.basename(path).split("_el")[1].split(".json")[0]
    for n, label in ((0.5, "0p5"), (2.0, "2")):
        k = RATIO ** n
        out = {"_comment": f"W-band 76.5 GHz = X-band MATLAB PO table x (76.5/9.41)^{n} = x{k:.2f} "
                           f"({'Skolnik sqrt(f), extrapolated' if n == 0.5 else 'flat-panel f^2 upper bound'}). "
                           + x["_comment"],
               "models": {m: [[a, round(v * k, 3)] for a, v in t] for m, t in x["models"].items()}}
        name = f"aspect_rcs_wband_el{el}_n{label}.json"
        json.dump(out, open(os.path.join(HERE, name), "w"), indent=1)
        print("wrote", name, "models:", ", ".join(out["models"]))
