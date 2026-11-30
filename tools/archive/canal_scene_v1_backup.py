"""
Canal scene (Serangoon Reservoir arm, SIT Punggol / Coney Island) for the radar lab,
built from canal_replica_package/ (1:1 trace of Google Earth imagery, 23 Mar 2026).

    python3 tools/canal_scene.py            # build the scene, run HALO20 + MAS10, draw
    python3 tools/canal_scene.py --scene    # build the scene and the 3D page only
    python3 tools/canal_scene.py --redraw   # redraw from the saved runs

World frame: x east, y north, z up, metres; origin = west end of the dam face
(1.415842 N, 103.914207 E), water surface z = 0.

What is in the scene                                    source
  west wall   vertical concrete wall on the canal_bank  [package] line (+/-1-3 m)
              west line, top 2.5 m above water          [assumed] height
              flat ground 40 m behind it (SIT side)     [assumed]
  east forest tree line along the canopy_edge east      [package] line (+/-3-6 m)
              line, 15 m high, a solid block 25 m deep  [assumed] height, depth
  overhangs   the 39 canopy patches over the water,     [package] outlines
              from 4 m to 15 m                          [assumed] heights
  dam         box along the dam face, 4 m high, 8 m     [package] line; [assumed] size
              thick
  platform    round deck 7.5 m + walkway, deck 0.5 m    [package] outline and placeholder height
  radar       centre of the platform, 2.5 m above water [assumed] spot and height (RADAR_XY)
Not in the scene: railings, SIT buildings, trees on the SIT side, boats, bank slopes.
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
TREE_HEIGHT_M = 15.0      # [assumed] Coney Island canopy height
FOREST_DEPTH_M = 25.0     # [assumed] depth of the solid forest block (only the front face is seen)
OVERHANG_BASE_M = 4.0     # [assumed] bottom of canopy patches over the water
DAM_HEIGHT_M = 4.0        # [assumed]
DAM_THICK_M = 8.0         # [assumed]
DECK_M = 0.5              # [package placeholder] platform deck height
RADAR_XY = (19.37, -46.62)  # [assumed] radar at the platform centre (package platform layer)
RADAR_HEIGHT_M = 2.5      # [assumed] 0.5 m deck + about 2 m pedestal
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
        "west_wall": strip_wall(west, -0.5, WALL_TOP_M)
                     + strip_flat(west, west + GROUND_DEPTH_M * w_out, WALL_TOP_M),
        "east_forest": strip_wall(east, 0.0, TREE_HEIGHT_M)
                       + strip_flat(east, east + FOREST_DEPTH_M * e_out, TREE_HEIGHT_M)
                       + strip_wall((east + FOREST_DEPTH_M * e_out)[::-1], 0.0, TREE_HEIGHT_M),
        "overhangs": sum((prism(pts[k], OVERHANG_BASE_M, TREE_HEIGHT_M)
                          for k in pts if k.startswith("canopy_overhang")), []),
        "platform": prism(platform_outline(), 0.0, DECK_M),
    }
    a, b = np.array(dam_w), np.array(dam_e)   # dam face: west end -> east end
    d = (b - a) / np.linalg.norm(b - a)
    n = np.array([-d[1], d[0]])                                 # points north (seaward)
    dam = [a, b, b + DAM_THICK_M * n, a + DAM_THICK_M * n]
    parts["dam"] = prism(dam, -0.5, DAM_HEIGHT_M)
    for name, tris in parts.items():
        C.write_stl(os.path.join(GEOM, name + ".stl"), tris)
    return parts, west, east


def bench_targets(parts):
    """Each part rewritten in the bench frame (x north, y west, z up) about the radar."""
    x0, y0 = RADAR_XY
    targets = []
    for name, tris in parts.items():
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
    colours = {"west_wall": "#9a9a9a", "east_forest": "#3f7a3a", "overhangs": "#5a9a4a",
               "dam": "#b0b0b0", "platform": "#a050c0"}
    groups = [(n, base64.b64encode((np.asarray(t, np.float32) - np.float32([x0, y0, 0])).reshape(-1).tobytes()).decode(),
               colours[n]) for n, t in parts.items()]
    page = PAGE.replace("__DATA__", json.dumps({"groups": groups, "radar": RADAR_HEIGHT_M}))
    open(os.path.join(OUT, "scene_3d.html"), "w").write(page)


PAGE = r"""<!doctype html><html><head><meta charset="utf-8"><title>Canal radar scene</title>
<style>body{margin:0;background:#0d1117;color:#ddd;font:13px sans-serif;overflow:hidden}
#info{position:absolute;top:8px;left:10px;background:#0009;padding:6px 10px;border-radius:6px;max-width:520px}</style></head><body>
<div id="info"><b>Canal scene</b> (SIT Punggol / Coney Island), radar at the platform (red).
Drag = rotate, wheel = zoom, right-drag = pan. Grey = west wall and dam, green = forest and canopy
over the water, purple = platform. Rings every 100 m. Heights x<span id="ex">1</span>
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
