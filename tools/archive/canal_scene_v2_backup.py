"""
Canal scene (Serangoon Reservoir arm, SIT Punggol / Coney Island) for the radar lab,
built from canal_replica_package/ (1:1 trace of Google Earth imagery, 23 Mar 2026).

    python3 tools/canal_scene.py            # build the scene, run HALO20 + MAS10, draw
    python3 tools/canal_scene.py --scene    # build the scene and the 3D page only
    python3 tools/canal_scene.py --redraw   # redraw from the saved runs

World frame: x east, y north, z up, metres; origin = west end of the dam face
(1.415842 N, 103.914207 E), water surface z = 0.

What is in the scene (v2: package + OpenStreetMap, canal_osm/osm_canal.json, 17 Nov 2026)
                                                        source
  west wall   vertical concrete wall on the canal_bank  [package] line (+/-1-3 m)
              west line, top 2.5 m above water          [assumed] height
  railing     1.1 m on the wall top, drawn solid        [assumed] height; real railings are open
  promenade   flat ground behind the wall, 3D view only [assumed]; left out of the radar runs
              (SURF lights flat ground at grazing far too brightly)
  SIT campus  OSM buildings west of the canal; height = [OSM] footprints, floor counts;
              floors x 4 m (university) / 3 m (other),  [assumed] floor heights
              4 floors where OSM has no count
  scrub       OSM scrub patches, 3 m                    [OSM] outlines, [assumed] height
  east forest tree line along the canopy_edge east      [package] line (+/-3-6 m)
              line, 20 m, solid block 60 m deep         [NParks: casuarinas 20-40 m] lower end; depth [assumed]
  overhangs   the 39 canopy patches over the water,     [package] outlines
              from 4 m to the canopy top                [assumed] base
  dam         Serangoon West Dam, an embankment about   [OSM] outline; [assumed] 4 m crest
              45 m deep (south face to the sea)
  bridge      Punggol Promenade Nature Walk footbridge  [OSM] line; [assumed] 4 m wide deck at 3 m
              at the south end
  platform    round deck 7.5 m + walkway, level with    [package] outline; [assumed] deck level
              the wall top (the walkway joins the bank)
  radar       centre of the platform, 4.0 m above water [assumed] spot (RADAR_XY) and 1.5 m pedestal
Not in the scene: boats, bank slopes, trees on the SIT side (OSM has none mapped), railing gaps.
The forest is a solid surface (SURF), as the library models all land today: no
volume scattering in the canopy.

Radar runs (library output, no Python post-processing):
  HALO20  lab HALO20 settings (tools/halo20_ppi.py: 9.41 GHz, 48 MHz, 4.9 x 25 deg flat
          beam, 10 W, Hann range blur), scattering SURF
  MAS10   M2.1: lab radar.json, measured MAS10 antenna pattern and range blur, SURF
          (tools/mas10_coast.py configs)
Pictures: wiki-style PPIs (dB above the floor, 0-60 dB), and a Simrad-style picture
(north-up, black / blue / white, two thresholds [assumed display gain]) to set beside
the real capture.
Output: results/canal_2026-11/ (geom/, runs/, ppi_*.jpg, simrad_style_*.png, scene_3d.html).
"""

import base64
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # tools/ (archived script)
import csv
import json
import os
import subprocess
import sys

import numpy as np
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_coast as C          # noqa: E402  STL helpers
import halo20_ppi as H            # noqa: E402  HALO20 settings, bench path
import halo20_look as smudge      # noqa: E402  power -> counts
import wiki_ppi                   # noqa: E402

PKG = os.path.join(H.LAB, "inputs", "canal_replica_package")
OUT = os.path.join(H.LAB, "results", "canal_2026-11")
GEOM = os.path.join(OUT, "geom")

WALL_TOP_M = 2.5          # [assumed] west wall top above water
GROUND_DEPTH_M = 40.0     # [assumed] flat ground behind the wall
TREE_HEIGHT_M = 20.0      # NParks: Casuarina equisetifolia 20-40 m; lower end taken
FOREST_DEPTH_M = 60.0     # [assumed] depth of the solid forest block (only the front face is seen)
RAILING_M = 1.1           # [assumed] railing height on the wall top
SCRUB_M = 3.0             # [assumed]
FLOOR_UNI_M, FLOOR_OTHER_M, DEFAULT_FLOORS = 4.0, 3.0, 4   # [assumed]
OSM_FILE = os.path.join(H.LAB, "inputs", "canal_osm", "osm_canal.json")
OSM_RADIUS_M = 900.0      # OSM objects kept within this distance of the radar
NOT_IN_RADAR = {"promenade"}   # parts drawn in the 3D page but left out of the radar runs
OVERHANG_BASE_M = 4.0     # [assumed] bottom of canopy patches over the water
DAM_HEIGHT_M = 4.0        # [assumed] crest above water
DECK_M = WALL_TOP_M       # [assumed] deck level with the bank (package placeholder was 0.5 m)
RADAR_XY = (19.37, -46.62)  # [assumed] radar at the platform centre (package platform layer)
RADAR_HEIGHT_M = 4.0      # [assumed] deck 2.5 m + 1.5 m pedestal
HALO_FLOOR_DBW = -160.0   # HALO20 display floor (tools/halo20_ppi.py)


# ---------------------------------------------------------------- package
def load_package():
    pts = {}
    for row in csv.DictReader(open(os.path.join(PKG, "outline_points.csv"))):
        pts.setdefault(row["layer"], []).append((float(row["x_east_m"]), float(row["y_north_m"])))
    centre = []
    for row in csv.DictReader(open(os.path.join(PKG, "canal_cross_sections.csv"))):
        w = np.array([float(row["bank_west_x"]), float(row["bank_west_y"])])
        e = np.array([float(row["bank_east_x"]), float(row["bank_east_y"])])
        centre.append((w + e) / 2)
    return {k: np.array(v) for k, v in pts.items()}, np.array(centre)


def chain_between(poly, start_xy, end_xy):
    """Polygon vertices walking forward (with wrap) from the vertex nearest start_xy to the
    one nearest end_xy. The package outlines run dam west -> dam east -> east bank south ->
    south end -> west bank north."""
    i = int(np.argmin(np.linalg.norm(poly - start_xy, axis=1)))
    j = int(np.argmin(np.linalg.norm(poly - end_xy, axis=1)))
    idx = list(range(i, j + 1)) if j >= i else list(range(i, len(poly))) + list(range(0, j + 1))
    return poly[idx]


def outward(chain_pts, centre):
    """Unit vectors pointing away from the canal at each chain point."""
    out = []
    for p in chain_pts:
        q = centre[int(np.argmin(np.linalg.norm(centre - p, axis=1)))]
        v = p - q
        out.append(v / max(np.linalg.norm(v), 1e-9))
    return np.array(out)


# ---------------------------------------------------------------- geometry
def quad(a, b, c, d):
    return [(a, b, c), (a, c, d)]


def strip_wall(line, z0, z1):
    """Vertical faces along a polyline."""
    tris = []
    for (x0, y0), (x1, y1) in zip(line[:-1], line[1:]):
        tris += quad((x0, y0, z0), (x1, y1, z0), (x1, y1, z1), (x0, y0, z1))
    return tris


def strip_flat(line_a, line_b, z):
    tris = []
    for k in range(len(line_a) - 1):
        a0, a1, b0, b1 = line_a[k], line_a[k + 1], line_b[k], line_b[k + 1]
        tris += quad((*a0, z), (*a1, z), (*b1, z), (*b0, z))
    return tris


def prism(poly, z0, z1):
    """Polygon footprint pushed up from z0 to z1 (sides + fan top; footprints are small)."""
    poly = np.asarray(poly)
    if np.allclose(poly[0], poly[-1]):
        poly = poly[:-1]
    tris = strip_wall(np.vstack([poly, poly[:1]]), z0, z1)
    c = poly.mean(axis=0)
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
        tris.append(((*c, z1), (*a, z1), (*b, z1)))
    return tris


def platform_outline():
    v = [tuple(map(float, l.split()[1:])) for l in open(os.path.join(PKG, "platform.obj")) if l.startswith("v ")]
    return np.array([(x, -z) for x, _, z in v])           # OBJ: X east, Y up, Z -north


def osm_parts():
    """Buildings, scrub, dam and the south footbridge from OpenStreetMap, in the canal frame."""
    lat0, lon0 = 1.415842, 103.914207
    d = json.load(open(OSM_FILE))
    node = {e["id"]: ((e["lon"] - lon0) * 111320.0 * np.cos(np.radians(lat0)), (e["lat"] - lat0) * 110574.0)
            for e in d["elements"] if e["type"] == "node"}
    x0, y0 = RADAR_XY
    out = {"sit_buildings": [], "scrub": [], "dam": [], "bridge": []}
    for w in d["elements"]:
        if w["type"] != "way" or "tags" not in w:
            continue
        t = w["tags"]
        c = np.array([node[n] for n in w["nodes"] if n in node])
        if len(c) < 2 or np.hypot(c[:, 0] - x0, c[:, 1] - y0).min() > OSM_RADIUS_M:
            continue
        b = t.get("building")
        if b and b not in ("construction", "proposed", "roof", "bridge") and len(c) >= 4:
            try:
                floors = float(t.get("building:levels", DEFAULT_FLOORS))
            except ValueError:
                floors = DEFAULT_FLOORS
            h = float(t["height"]) if "height" in t else floors * (FLOOR_UNI_M if b == "university" else FLOOR_OTHER_M)
            out["sit_buildings"] += prism(c, 0.0, WALL_TOP_M + h)
        elif t.get("natural") == "scrub" and len(c) >= 4:
            out["scrub"] += prism(c, 0.0, WALL_TOP_M + SCRUB_M)
        elif t.get("waterway") == "dam":
            out["dam"] += prism(c, -0.5, DAM_HEIGHT_M)
        elif t.get("bridge") and "Nature Walk" in t.get("name", ""):
            (ax, ay), (bx, by) = c[0], c[-1]
            out["bridge"] += C.box_triangles((ax + bx) / 2, (ay + by) / 2, 3.0, float(np.hypot(bx - ax, by - ay)) + 10,
                                             4.0, 0.8, yaw_deg=float(np.degrees(np.arctan2(by - ay, bx - ax))))
    return out


def build_scene():
    os.makedirs(GEOM, exist_ok=True)
    pts, centre = load_package()
    sec = list(csv.DictReader(open(os.path.join(PKG, "canal_cross_sections.csv"))))
    sw = np.array([float(sec[-1]["bank_west_x"]), float(sec[-1]["bank_west_y"])])   # south end, west
    se = np.array([float(sec[-1]["bank_east_x"]), float(sec[-1]["bank_east_y"])])   # south end, east
    dam_w, dam_e = pts["canal_bank"][0], pts["canopy_edge"][0]
    west = chain_between(pts["canal_bank"], sw, dam_w)[::-1]                        # dam -> south
    east = chain_between(pts["canopy_edge"], dam_e, se)
    w_out, e_out = outward(west, centre), outward(east, centre)
    parts = {
        "west_wall": strip_wall(west, -0.5, WALL_TOP_M),
        "railing": strip_wall(west, WALL_TOP_M, WALL_TOP_M + RAILING_M),
        "promenade": strip_flat(west, west + GROUND_DEPTH_M * w_out, WALL_TOP_M),
        "east_forest": strip_wall(east, 0.0, TREE_HEIGHT_M)
                       + strip_flat(east, east + FOREST_DEPTH_M * e_out, TREE_HEIGHT_M)
                       + strip_wall((east + FOREST_DEPTH_M * e_out)[::-1], 0.0, TREE_HEIGHT_M),
        "overhangs": sum((prism(pts[k], OVERHANG_BASE_M, TREE_HEIGHT_M)
                          for k in pts if k.startswith("canopy_overhang")), []),
        "platform": prism(platform_outline(), 0.0, DECK_M),
    }
    parts.update({k: v for k, v in osm_parts().items() if v})
    for name, tris in parts.items():
        C.write_stl(os.path.join(GEOM, name + ".stl"), tris)
    return parts, west, east


def bench_targets(parts):
    """Each part rewritten in the bench frame (x north, y west, z up) about the radar."""
    x0, y0 = RADAR_XY
    targets = []
    for name, tris in parts.items():
        if name in NOT_IN_RADAR:
            continue
        w = np.asarray(tris, float)
        bench = np.stack([w[..., 1] - y0, -(w[..., 0] - x0), w[..., 2]], axis=-1)
        path = os.path.join(GEOM, name + "_bench.stl")
        C.write_stl(path, bench)
        targets.append({"mesh": path, "name": name, "range_m": 0.0, "bearing_deg": 0.0, "heading_deg": 0.0})
    return targets


# ---------------------------------------------------------------- radar
def configs():
    halo = H.halo20(H.load_jsonc(H.BASE))
    halo["numerical_sampling"]["max_rays_per_azimuth"] = 60000
    halo["simulation_assumptions"]["scattering_model"] = "surf"
    import mas10_coast as M                                   # imported here: it edits halo20_coast globals
    mas10, _, _ = M.configs(M.DEFAULT_TABLES)                  # M2.1 SURF config
    return {"halo20": (halo, HALO_FLOOR_DBW), "mas10": (mas10, 10 * np.log10(M.NOISE_W) - 10)}


def scan(name, config, targets):
    run = os.path.join(OUT, "runs", name)
    os.makedirs(run, exist_ok=True)
    json.dump(config, open(os.path.join(run, "radar.json"), "w"), indent=1)
    scene = os.path.join(run, "scene.json")
    json.dump({"config": os.path.join(run, "radar.json"), "radar_height_m": RADAR_HEIGHT_M,
               "rotations": 1, "targets": targets}, open(scene, "w"), indent=1)
    r = subprocess.run([H.BENCH, scene, run], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(name + ": " + r.stderr[-2000:])
    print(name, r.stdout.strip().splitlines()[-1], flush=True)
    return load_run(name)


def load_run(name):
    run = os.path.join(OUT, "runs", name)
    return (np.load(os.path.join(run, "power_000.npy")).astype(float),
            json.load(open(os.path.join(run, "meta.json")))["bin_m"])


# ---------------------------------------------------------------- pictures
def labels():
    """Range/bearing from the radar to a few features (for the wiki-style PPI)."""
    x0, y0 = RADAR_XY
    feats = [("dam", (45.0, 5.0), (0, -14)), ("east forest", (200.0, -150.0), (40, 0)),
             ("west wall", (40.0, -240.0), (-40, 0)), ("south end", (360.0, -720.0), (0, 14))]
    out = []
    for text, (x, y), off in feats:
        out.append((text, float(np.hypot(x - x0, y - y0)), float(np.degrees(np.arctan2(x - x0, y - y0)) % 360),
                    "land", off))
    return out


def simrad_style(power, bin_m, path, half_width_m=450.0, px=900):
    """North-up picture like the Simrad screen: black, blue above a low threshold,
    white above a high one. Thresholds [assumed display gain]: 45 and 30 dB below
    the brightest cell. No target expansion or other Simrad processing."""
    db = 10 * np.log10(np.maximum(power, 1e-30))
    top = db.max()
    n_az, n_bins = power.shape
    s = 2 * half_width_m / px
    yy, xx = np.mgrid[0:px, 0:px]
    east, north = (xx - px / 2) * s, (px / 2 - yy) * s
    rng = np.hypot(east, north)
    az = (np.degrees(np.arctan2(east, north)) % 360) / 360 * n_az
    b = (rng / bin_m).astype(int)
    ok = b < n_bins
    v = np.full((px, px), -400.0)
    v[ok] = db[az[ok].astype(int) % n_az, b[ok]]
    img = np.zeros((px, px, 3), np.uint8)
    img[v > top - 45] = (0, 0, 200)
    img[v > top - 30] = (255, 255, 255)
    Image.fromarray(img).save(path)


def scene_page(parts):
    """scene_3d.html: rotate the canal in a browser (three.js)."""
    x0, y0 = RADAR_XY
    colours = {"west_wall": "#9a9a9a", "railing": "#d0d0d0", "promenade": "#6d6a60", "east_forest": "#3f7a3a",
               "overhangs": "#5a9a4a", "dam": "#b0b0b0", "platform": "#a050c0", "sit_buildings": "#c8a27a",
               "scrub": "#7a9a3a", "bridge": "#d0d0d0"}
    groups = [(n, base64.b64encode((np.asarray(t, np.float32) - np.float32([x0, y0, 0])).reshape(-1).tobytes()).decode(),
               colours[n]) for n, t in parts.items()]
    page = PAGE.replace("__DATA__", json.dumps({"groups": groups, "radar": RADAR_HEIGHT_M}))
    open(os.path.join(OUT, "scene_3d.html"), "w").write(page)


PAGE = r"""<!doctype html><html><head><meta charset="utf-8"><title>Canal radar scene</title>
<style>body{margin:0;background:#0d1117;color:#ddd;font:13px sans-serif;overflow:hidden}
#info{position:absolute;top:8px;left:10px;background:#0009;padding:6px 10px;border-radius:6px;max-width:520px}</style></head><body>
<div id="info"><b>Canal scene</b> (SIT Punggol / Coney Island), radar at the platform (red).
Drag = rotate, wheel = zoom, right-drag = pan. Grey = west wall, railing, dam and footbridge, tan = SIT campus
(OSM), green = forest, canopy over the water and scrub, purple = platform. Rings every 100 m. Heights x<span id="ex">1</span>
<button id="b">toggle height x1 / x3</button></div>
<script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
<script>
const D=__DATA__;
const scene=new THREE.Scene();scene.background=new THREE.Color(0x0d1117);
const cam=new THREE.PerspectiveCamera(50,innerWidth/innerHeight,0.5,10000);cam.up.set(0,0,1);cam.position.set(-350,-500,300);
const ren=new THREE.WebGLRenderer({antialias:true});ren.setSize(innerWidth,innerHeight);document.body.appendChild(ren.domElement);
const ctl=new THREE.OrbitControls(cam,ren.domElement);ctl.target.set(120,-300,0);ctl.update();
scene.add(new THREE.HemisphereLight(0xffffff,0x334455,0.9));const sun=new THREE.DirectionalLight(0xffffff,0.6);sun.position.set(-1,-2,3);scene.add(sun);
const world=new THREE.Group();scene.add(world);
const sea=new THREE.Mesh(new THREE.PlaneGeometry(3000,3000),new THREE.MeshPhongMaterial({color:0x1d4f7a}));sea.position.z=-0.05;world.add(sea);
for(const [name,b64,col] of D.groups){const bin=atob(b64);const u8=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)u8[i]=bin.charCodeAt(i);
 const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(new Float32Array(u8.buffer),3));g.computeVertexNormals();
 world.add(new THREE.Mesh(g,new THREE.MeshPhongMaterial({color:col,side:THREE.DoubleSide,flatShading:true})));}
const radar=new THREE.Mesh(new THREE.ConeGeometry(2,5,12),new THREE.MeshPhongMaterial({color:0xff3030}));radar.rotation.x=-Math.PI/2;radar.position.set(0,0,D.radar+2.5);world.add(radar);
for(let r=100;r<=900;r+=100){world.add(new THREE.Mesh(new THREE.RingGeometry(r-0.6,r+0.6,256),new THREE.MeshBasicMaterial({color:0x6688aa,side:THREE.DoubleSide})));}
let ex=1;document.getElementById('b').onclick=()=>{ex=ex==3?1:3;world.scale.set(1,1,ex);document.getElementById('ex').textContent=ex;};
addEventListener('resize',()=>{cam.aspect=innerWidth/innerHeight;cam.updateProjectionMatrix();ren.setSize(innerWidth,innerHeight);});
(function loop(){requestAnimationFrame(loop);ctl.update();ren.render(scene,cam);})();
</script></body></html>"""


# ---------------------------------------------------------------- main
def main():
    os.makedirs(OUT, exist_ok=True)
    parts, west, east = build_scene()
    scene_page(parts)
    print("parts:", {k: len(v) for k, v in parts.items()}, "west chain", len(west), "east chain", len(east), flush=True)
    if "--scene" in sys.argv:
        return
    cfgs = configs()
    if "--redraw" in sys.argv:
        power = {k: load_run(k) for k in cfgs}
    else:
        targets = bench_targets(parts)
        power = {k: scan(k, c, targets) for k, (c, _) in cfgs.items()}
    for k, (p, bin_m) in power.items():
        counts = smudge.to_counts(p, cfgs[k][1])
        wiki_ppi.save(counts, bin_m, labels(), os.path.join(OUT, f"ppi_{k}.jpg"), range_max=500.0, ring_step_m=100.0)
        simrad_style(p, bin_m, os.path.join(OUT, f"simrad_style_{k}.png"))
        print(f"{k}: cells above floor {(counts > 0).sum()}, brightest {counts.max() * 0.5:.1f} dB", flush=True)


if __name__ == "__main__":
    main()
