"""
SBR (shooting and bouncing rays) + PO on the Navtech corner reflector.

    python3 sbr_corner.py

Rays are launched as a dense parallel grid from the radar, bounced like mirrors
(PEC: E_r = 2(n.E)n - E), and at EVERY hit the ray tube's surface patch
radiates back to the radar with the PO current J = 2 n x H:
    sigma = 4 pi | k/(2 pi) * sum_hits  p.[n x (d x E)] e^{jk r.x} dA |^2,
    dA = tube area / |n.d|, E carries the phase of the full path so far.
First-hit-only sum = plain PO (what MATLAB's Solver="PO" computes).
Checks: flat plate (4 pi A^2/lambda^2), corner reflector (4 pi L^4/(3 lambda^2)),
MATLAB PO / MoM curves from ../corner_reflector_check.
"""
import csv
import json
import math
import os

import numpy as np

C = 299792458.0
HERE = os.path.dirname(os.path.abspath(__file__))
MATLAB = os.path.join(HERE, "..", "corner_reflector_check")
L = 0.09786
EL_AXIS = math.degrees(math.asin(1 / math.sqrt(3)))


def corner():
    V = np.array([[0, 0, 0], [L, 0, 0], [0, L, 0], [0, 0, L]], float)
    return V[np.array([[0, 1, 2], [0, 2, 3], [0, 3, 1]])]


def plate(a, r):
    """Square plate a x a through the origin, facing direction r."""
    r = np.asarray(r, float) / np.linalg.norm(r)
    u = np.cross(r, [0, 0, 1.0]) if abs(r[2]) < 0.9 else np.cross(r, [1.0, 0, 0])
    u /= np.linalg.norm(u)
    v = np.cross(r, u)
    P = [(-u - v) * a / 2, (u - v) * a / 2, (u + v) * a / 2, (-u + v) * a / 2]
    return np.array([[P[0], P[1], P[2]], [P[0], P[2], P[3]]])


def direction(az, el):
    az, el = math.radians(az), math.radians(el)
    return np.array([math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el)])


def intersect(o, d, tris, skip):
    """Nearest hit per ray (Moller-Trumbore). Returns t (inf = miss) and triangle index."""
    n = len(o)
    best_t = np.full(n, np.inf)
    best_i = np.full(n, -1)
    for j, (v0, v1, v2) in enumerate(tris):
        e1, e2 = v1 - v0, v2 - v0
        p = np.cross(d, e2)
        det = p @ e1
        ok = np.abs(det) > 1e-15
        inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
        s = o - v0
        u = np.einsum("ij,ij->i", s, p) * inv
        q = np.cross(s, e1)
        v = np.einsum("ij,ij->i", d, q) * inv
        t = (q @ e2) * inv
        hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 1e-12) & (t < best_t) & (skip != j)
        best_t[hit] = t[hit]
        best_i[hit] = j
    return best_t, best_i


def sbr(tris, az, el, f, spacing, max_bounce=6):
    """Monostatic co-pol (H) RCS. Returns (sigma_sbr, sigma_po_first_hit, rays per bounce)."""
    k = 2 * math.pi * f / C
    r = direction(az, el)
    pol = np.array([-math.sin(math.radians(az)), math.cos(math.radians(az)), 0.0])  # H = phi-hat
    u, v = pol, np.cross(r, pol)
    pts = tris.reshape(-1, 3)
    a, b = pts @ u, pts @ v
    ga = np.arange(a.min(), a.max() + spacing, spacing)
    gb = np.arange(b.min(), b.max() + spacing, spacing)
    A, B = np.meshgrid(ga, gb)
    z = pts @ r
    o = A.reshape(-1, 1) * u + B.reshape(-1, 1) * v + (z.max() + 1.0) * r
    d = np.tile(-r, (len(o), 1))
    s = o @ -r                                   # phase reference = incident plane wave
    e = np.tile(pol.astype(complex), (len(o), 1))
    skip = np.full(len(o), -1)
    normals = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    total = first = 0j
    counts = []
    for bounce in range(max_bounce):
        t, idx = intersect(o, d, tris, skip)
        hit = idx >= 0
        counts.append(int(hit.sum()))
        if not hit.any():
            break
        o, d, e, s, t, idx = o[hit], d[hit], e[hit], s[hit], t[hit], idx[hit]
        x = o + t[:, None] * d
        s = s + t
        n = normals[idx]
        n = np.where((np.einsum("ij,ij->i", n, d) > 0)[:, None], -n, n)
        cos = np.abs(np.einsum("ij,ij->i", n, d))
        E = e * np.exp(-1j * k * s)[:, None]
        cur = np.cross(n, np.cross(d, E))
        part = np.sum((cur @ pol) * np.exp(1j * k * (x @ r)) * spacing ** 2 / cos)
        total += part
        if bounce == 0:
            first = part
        e = 2 * np.einsum("ij,ij->i", n, e)[:, None] * n - e
        d = d - 2 * np.einsum("ij,ij->i", d, n)[:, None] * n
        o, skip = x, idx
    sig = lambda z: 4 * math.pi * abs(k / (2 * math.pi) * z) ** 2
    return sig(total), sig(first), counts


def matlab_csv(name):
    path = os.path.join(MATLAB, name)
    if not os.path.exists(path):
        return None
    rows = list(csv.reader(open(path)))[1:]
    return np.array([[float(a), float(s)] for a, s in rows])


def db(x):
    return 10 * math.log10(max(x, 1e-30))


def main():
    out, lines = {}, []
    log = lambda m: (print(m), lines.append(m))
    tri = corner()
    bands = {"X": 9.5e9, "W": 76.5e9}

    log("1. Flat plate 0.1 x 0.1 m, face-on (checks the maths and units)")
    for band, f in bands.items():
        lam = C / f
        r = direction(45, EL_AXIS)
        sig, po, _ = sbr(plate(0.1, r), 45, EL_AXIS, f, lam / 10)
        th = 4 * math.pi * 0.01 ** 2 / lam ** 2
        log(f"   {band}: SBR {sig:9.3f} m2 | theory {th:9.3f} m2 | diff {db(sig) - db(th):+.2f} dB")

    log("2. Corner reflector straight in (az 45, el 35.26), rays lambda/10")
    for band, f in bands.items():
        lam = C / f
        sig, po, counts = sbr(tri, 45, EL_AXIS, f, lam / 10)
        th = 4 * math.pi * L ** 4 / (3 * lam ** 2)
        log(f"   {band}: SBR {sig:8.4g} m2 ({db(sig):+6.2f} dBsm) | theory {th:8.4g} m2 ({db(th):+6.2f}) | "
            f"diff {db(sig) - db(th):+.2f} dB | first-hit PO {po:.4g} m2 | rays hitting per bounce {counts}")
        out[f"corner_{band}"] = {"sbr_m2": sig, "theory_m2": th, "po_first_m2": po, "counts": counts}
    log("   MATLAB for comparison: PO X 0.007911, PO W 0.01851, MoM X 0.493 m2")

    log("3. Ray density convergence, W-band, az 45")
    for div in (5, 10, 20):
        sig, po, _ = sbr(tri, 45, EL_AXIS, 76.5e9, C / 76.5e9 / div)
        log(f"   lambda/{div:<2d}: SBR {sig:8.4g} m2 ({db(sig):+6.2f} dBsm) | first-hit PO {po:.4g} m2")

    log("4. Sweep az 0..90 at el 35.26 (rays lambda/10)")
    az = np.arange(0, 91, 1.0)
    sweep = {}
    for band, f in bands.items():
        vals = [sbr(tri, a, EL_AXIS, f, C / f / 10)[:2] for a in az]
        sweep[band] = np.array(vals)
        log(f"   {band}: done, peak SBR {db(sweep[band][:, 0].max()):+.2f} dBsm at az {az[np.argmax(sweep[band][:, 0])]:.0f}")

    with open(os.path.join(HERE, "results.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    json.dump(out, open(os.path.join(HERE, "results.json"), "w"), indent=1)
    np.savetxt(os.path.join(HERE, "sweep.csv"), np.c_[az, sweep["X"], sweep["W"]], delimiter=",",
               header="az_deg,X_sbr_m2,X_po_m2,W_sbr_m2,W_po_m2", comments="")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(11, 6))
    for band, col in (("X", "tab:blue"), ("W", "tab:red")):
        f = bands[band]
        th = 4 * math.pi * L ** 4 / (3 * (C / f) ** 2)
        ax.plot(az, [db(v) for v in sweep[band][:, 0]], "-", color=col, lw=2, label=f"{band} SBR+PO (Python)")
        ax.plot(az, [db(v) for v in sweep[band][:, 1]], ":", color=col, label=f"{band} first-hit PO (Python)")
        ax.axhline(db(th), ls="--", color=col, alpha=0.6, label=f"{band} theory {th:.3g} m$^2$")
        m = matlab_csv(f"{band}-band_PO.csv")
        if m is not None:
            ax.plot(m[:, 0], [db(v) for v in m[:, 1]], "o", ms=3, color=col, alpha=0.5, label=f"{band} MATLAB PO")
    m = matlab_csv("X-band_MoM.csv")
    if m is not None:
        ax.plot(m[:, 0], [db(v) for v in m[:, 1]], "s", ms=6, color="k", label="X MATLAB MoM")
    ax.set(xlabel="azimuth [deg] (45 = straight into the corner)", ylabel="RCS [dBsm]",
           title=f"Corner reflector L = {L} m, el {EL_AXIS:.2f} deg: SBR+PO vs theory, MATLAB PO and MoM",
           ylim=(-70, 25))
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, ncol=2, loc="lower center")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "sbr_vs_theory.png"), dpi=90)
    log(f"Saved {os.path.join(HERE, 'sbr_vs_theory.png')}")


if __name__ == "__main__":
    main()
