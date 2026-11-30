"""Predict the canal ground rings from the targeted sampler, spoke by spoke, and compare
with the library output (ground echo = full - no_flat). A faithful port of
fmcw_radar/src/sampling/TargetedSampler.cpp and the bench's bounding spheres; no library change.

    python3 results/flat_ground_ray_sampling/predict_canal_rings.py
"""
import json, math, os, struct, sys
import numpy as np

LAB = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(LAB, "tools"))
import scenes  # noqa: E402

RUNS = os.path.join(LAB, "results", "canal", "v3_tests_capture", "runs")
GROUND_Z = 1.19                      # paved ground / walkway height in canal_v3 [m]


def read_stl(p):
    b = open(p, "rb").read(); n = struct.unpack("<I", b[80:84])[0]
    return np.frombuffer(b[84:84 + 50 * n], np.dtype([("n", "<3f4"), ("v", "<9f4"), ("a", "<u2")]))["v"].reshape(-1, 3, 3).astype(float)


def bounds(scene, names):
    """Bench bounding spheres in the radar frame (x east, y up, -z north): AABB centre, max vertex distance."""
    sc = scenes.load(scene); e0, n0, h = sc["radar"]["east"], sc["radar"]["north"], sc["radar"]["height_m"]
    out = {}
    for name, path in scenes.world_parts(sc["world"]):
        if name not in names:
            continue
        v = read_stl(path).reshape(-1, 3)
        p = np.stack([v[:, 0] - e0, v[:, 2] - h, -(v[:, 1] - n0)], 1)
        c = (p.min(0) + p.max(0)) / 2
        out[name] = (c, float(np.sqrt(((p - c) ** 2).sum(1)).max()))
    return out


def wrap(a):
    return math.remainder(a, 2 * math.pi)


def targeted_samples(bnds, beam_az, win, spacing, max_rays, k_max=512.0):
    """Port of targetedSamples(): returns [(az, el, box name)]."""
    boxes = []
    for name, (c, r) in bnds.items():
        horiz = math.hypot(c[0], c[2]); dist = math.hypot(horiz, c[1])
        az_h, el_h, caz, cel = math.pi, math.pi / 2, 0.0, 0.0
        if dist > r:
            ang = math.asin(r / dist)
            caz = wrap(math.atan2(c[0], -c[2]) - beam_az)
            cel = math.atan2(c[1], horiz)
            el_h = ang
            ce = math.cos(math.atan2(c[1], horiz))
            az_h = math.asin(math.sin(ang) / ce) if ce > math.sin(ang) else math.pi
        az0, az1 = max(-win["haz"], caz - az_h), min(win["haz"], caz + az_h)
        el0, el1 = max(-win["hel"], cel - el_h), min(win["hel"], cel + el_h)
        if not (az1 > az0 and el1 > el0):
            continue
        near = max(0.5, dist - r); step = spacing / near
        n_az = min(k_max, math.ceil((az1 - az0) / min(step, win["gaz"])))
        n_el = min(k_max, math.ceil((el1 - el0) / min(step, win["gel"])))
        boxes.append([az0, az1, el0, el1, (az1 - az0) / n_az, (el1 - el0) / n_el, name])
    total = sum(round((b[1] - b[0]) / b[4]) * round((b[3] - b[2]) / b[5]) for b in boxes)
    if max_rays > 0 and total > max_rays:
        widen = math.sqrt(total / max_rays)
        for b in boxes:
            n_az = max(1.0, math.floor((b[1] - b[0]) / (b[4] * widen)))
            n_el = max(1.0, math.floor((b[3] - b[2]) / (b[5] * widen)))
            b[4], b[5] = (b[1] - b[0]) / n_az, (b[3] - b[2]) / n_el
    boxes.sort(key=lambda b: b[4] * b[5])
    out = []
    for i, b in enumerate(boxes):
        n_az, n_el = round((b[1] - b[0]) / b[4]), round((b[3] - b[2]) / b[5])
        for y in range(n_el):
            el = b[2] + (y + 0.5) * b[5]
            for x in range(n_az):
                az = b[0] + (x + 0.5) * b[4]
                if any(e[0] <= az < e[1] and e[2] <= el < e[3] for e in boxes[:i]):
                    continue
                out.append((az, el, b[6]))
    return out, boxes, total


def main(band="halo20"):
    cfg = json.load(open(os.path.join(RUNS, f"{band}_full", "radar.json")))
    ns, n_az_spokes = cfg["numerical_sampling"], cfg["sensor"]["azimuth_count"]
    win = {"haz": math.radians(ns["horizontal_half_span_deg"]), "hel": math.radians(ns["vertical_half_span_deg"])}
    win["gaz"], win["gel"] = 2 * win["haz"] / ns["horizontal_samples"], 2 * win["hel"] / ns["vertical_samples"]
    names = {t["name"] for t in scenes.world_targets("canal_v3_capture")}
    bnds = bounds("canal_v3_capture", names)
    h = scenes.radar_height("canal_v3_capture") - GROUND_Z
    full = np.load(os.path.join(RUNS, f"{band}_full", "power_000.npy")).astype(float)
    nof = np.load(os.path.join(RUNS, f"{band}_no_flat", "power_000.npy")).astype(float)
    ground = np.clip(full - nof, 0, None)
    bm = json.load(open(os.path.join(RUNS, f"{band}_full", "meta.json")))["bin_m"]
    print(f"{band}: window +-{ns['horizontal_half_span_deg']} x +-{ns['vertical_half_span_deg']} deg, grid step "
          f"{math.degrees(win['gel']):.3f} deg, spacing {ns['target_ray_spacing_m']} m, budget {ns['max_rays_per_azimuth']}")
    print("  radar inside these bounding spheres (full-window boxes):",
          sorted(n for n, (c, r) in bnds.items() if np.linalg.norm(c) <= r))
    for brg in [200, 215, 230, 245]:
        k = int(round(brg / 360 * n_az_spokes)) % n_az_spokes
        samples, boxes, total = targeted_samples(bnds, math.radians(brg), win, ns["target_ray_spacing_m"], ns["max_rays_per_azimuth"])
        els = sorted({round(e, 9) for a, e, _ in samples if e < 0})
        R = np.array(sorted(h / math.tan(-e) for e in els)); R = R[(R > 20) & (R < 300)]
        prof = ground[k]; r = (np.arange(len(prof)) + 0.5) * bm
        thr = prof.max() * 1e-3
        pk = np.array([r[i] for i in range(1, len(prof) - 1) if prof[i] > thr and prof[i] >= prof[i - 1] and prof[i] >= prof[i + 1] and 20 < r[i] < 300])
        d = [np.min(np.abs(R - p)) for p in pk] if len(R) else []
        print(f"  bearing {brg}: {len(samples)} rays (budget {'hit, widened x%.2f' % math.sqrt(total / ns['max_rays_per_azimuth']) if total > ns['max_rays_per_azimuth'] else 'not hit'}), "
              f"{len(boxes)} boxes; predicted ground hits 20-300 m: {len(R)}; library ground peaks: {len(pk)}; "
              f"median |peak - nearest predicted| {np.median(d) if d else float('nan'):.2f} m (cell {bm:.2f} m)")
        print(f"      predicted: {np.round(R[:8], 1)}\n      peaks:     {np.round(pk[:8], 1)}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "halo20")
