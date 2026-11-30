"""
Build X-band aspect-RCS tables for the LOTUSim vessels from the MATLAB runs.

    python3 make_tables.py

Input: <ship>_HH.csv (0.5 deg grazing) and <ship>_HH_el3.csv (3 deg), written
by run_ship.m: az_deg 0..359 measured from the model's +X axis (MATLAB rcs
azimuth = direction of the radar), sigma_m2.

Output:
- aspect_rcs_xband_el0p5.json, aspect_rcs_xband_el3.json: ready for the
  "aspect_rcs" block of radar.json. psi = 0..180 deg from the model's +X axis
  (what AspectRcsScatter uses), port and starboard folded together.
  Value per degree = MEAN sigma over psi +-2 deg on both sides (10 samples),
  i.e. the average RCS a rotating radar would see there, not one glint.
- tables_xband.csv: psi, then mean and median per ship and grazing angle.
- summary_xband.json and the printed summary: median, mean, p80, Skolnik-style
  median (bow and quarter sectors), broadside peak; aspects for these are
  taken from the TRUE bow (see SHIPS), not from +X.
- xband_rcs_tables.png: the tables against true aspect (0 = bow on).
Numbers are MATLAB-computed (PO, perfect metal, single bounce, no sea).
"""

import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ship file -> (Gazebo model name used by aspect_rcs, label, true bow azimuth
# in the model frame [deg from +X])
SHIPS = {
    "wamv_5m": ("wamv", "WAM-V 5 m", 0.0),               # +X, assumed (WAM-V convention)
    "commando_8m": ("commando", "commando 8 m", 180.0),  # pointed end at -X
    "dtmb_152m": ("dtmb_hull", "DTMB 5415 hull 152 m", 0.0),
    "fremm_142m": ("fremm", "FREMM 142 m", 90.0),        # pointed end at +Y
    "pha_80m": ("pha", "PHA 80 m (commando x10)", 180.0),
}
ELS = {"0.5": "", "3": "_el3"}
SECTORS = [(20, 70), (110, 160), (200, 250), (290, 340)]   # true aspect
HALF = 2   # +-2 deg window


def db(x):
    return 10 * np.log10(np.maximum(x, 1e-30))


def load(path):
    rows = list(csv.DictReader(open(path)))
    az = np.array([float(r["az_deg"]) for r in rows])
    s = np.array([float(r["sigma_m2"]) for r in rows])
    if len(az) != 360 or np.any(np.round(az) != np.arange(360)):
        raise ValueError(f"{path}: expected az 0..359 in 1 deg steps")
    return s


def fold(s):
    """psi 0..180 from +X; mean and median over +-HALF deg on both sides."""
    mean, med = [], []
    for psi in range(181):
        idx = {(sgn * (psi + d)) % 360 for d in range(-HALF, HALF + 1) for sgn in (1, -1)}
        v = s[sorted(idx)]
        mean.append(v.mean())
        med.append(np.median(v))
    return np.array(mean), np.array(med)


def stats(s, bow):
    true = (np.arange(360) - bow) % 360            # true aspect of each sample
    sky = np.mean([np.median(s[(true >= a) & (true <= b)]) for a, b in SECTORS])
    side = (np.abs(true - 90) <= 3) | (np.abs(true - 270) <= 3)
    return {"median_dbsm": float(db(np.median(s))), "mean_dbsm": float(db(s.mean())),
            "p80_dbsm": float(db(np.percentile(s, 80))), "skolnik_style_dbsm": float(db(sky)),
            "broadside_peak_dbsm": float(db(s[side].max())), "nan": int(np.isnan(s).sum())}


def main():
    tables, summary, cols = {}, {}, {"psi_deg": list(range(181))}
    for el, suf in ELS.items():
        block = {}
        for f, (model, label, bow) in SHIPS.items():
            path = os.path.join(HERE, f"{f}_HH{suf}.csv")
            if not os.path.exists(path):
                continue
            s = load(path)
            mean, med = fold(s)
            block[model] = [[psi, round(float(v), 3)] for psi, v in enumerate(mean)]
            cols[f"{model}_el{el}_mean_m2"] = mean.round(3).tolist()
            cols[f"{model}_el{el}_median_m2"] = med.round(3).tolist()
            summary[f"{f}_el{el}"] = stats(s, bow)
            tables[(f, el)] = (mean, med)
        if block:
            out = {"_comment": f"X-band 9.41 GHz HH, grazing {el} deg, MATLAB rcs PO on the LOTUSim meshes "
                               "(perfect metal, single bounce, no sea). psi from the model +X axis; "
                               "value = mean sigma over psi +-2 deg, both sides. "
                               "radar_lab/results/ship_rcs/xband_tables_matlab",
                   "models": block}
            name = "aspect_rcs_xband_el" + el.replace(".", "p") + ".json"
            json.dump(out, open(os.path.join(HERE, name), "w"), indent=1)
    with open(os.path.join(HERE, "tables_xband.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        keys = list(cols)
        w.writerow(keys)
        for i in range(181):
            w.writerow([cols[k][i] for k in keys])
    json.dump(summary, open(os.path.join(HERE, "summary_xband.json"), "w"), indent=1)

    print(f"{'run':18s} {'median':>7s} {'mean':>6s} {'p80':>6s} {'skolnik':>7s} {'bside':>6s} {'NaN':>4s}  (dBsm)")
    for k, s in summary.items():
        print(f"{k:18s} {s['median_dbsm']:7.1f} {s['mean_dbsm']:6.1f} {s['p80_dbsm']:6.1f} "
              f"{s['skolnik_style_dbsm']:7.1f} {s['broadside_peak_dbsm']:6.1f} {s['nan']:4d}")
    if tables:
        chart(tables)


def chart(tables):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ships = [f for f in SHIPS if any((f, el) in tables for el in ELS)]
    fig, axes = plt.subplots(len(ships), 1, figsize=(11, 2.9 * len(ships) + 0.8), sharex=True, squeeze=False)
    colors = {"0.5": "#1b4f8a", "3": "#d1495b"}
    for ax, f in zip(axes[:, 0], ships):
        model, label, bow = SHIPS[f]
        for el in ELS:
            if (f, el) not in tables:
                continue
            mean, med = tables[(f, el)]
            psi = np.arange(181)
            # true aspect of table angle psi (from +X): |psi - bow| folded to 0..180
            true = np.abs(((psi - bow) + 180) % 360 - 180)
            o = np.argsort(true)
            ax.plot(true[o], db(mean[o]), color=colors[el], lw=1.6, label=f"{el}° grazing: mean (table value)")
            ax.plot(true[o], db(med[o]), color=colors[el], lw=0.8, ls=":", label=f"{el}° grazing: median")
        ax.set_title(f"{label}   (sim model '{model}'; true bow at {bow:.0f}° from +X)", loc="left", fontsize=10)
        ax.set_ylabel("RCS (dBsm)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, ncol=2, loc="upper right")
    axes[-1, 0].set_xticks(range(0, 181, 30))
    axes[-1, 0].set_xlabel("True aspect (deg): 0 = bow on, 90 = broadside, 180 = stern on (both sides folded)")
    fig.suptitle("X-band (9.41 GHz, HH) aspect-RCS tables, MATLAB rcs PO on the LOTUSim meshes", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "xband_rcs_tables.png"), dpi=100)


if __name__ == "__main__":
    main()
