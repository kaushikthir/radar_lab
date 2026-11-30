"""
HALO20 lab scene with a coastline, seen by the HALO20 radar settings.

    python3 tools/halo20_coast.py            # build the scene, run the radar, draw pictures
    python3 tools/halo20_coast.py --scene    # build the scene and the 3D views only

WHAT THIS SCRIPT DOES, STEP BY STEP (see main() at the bottom)
  1. Build an invented coast from formulas: mainland with hills, a cliff
     headland, a harbour (breakwater + buildings), an island, a mast.
     Saved as STL files in <output>/geom/.
  2. Place the five LOTUSim ships at sea (SHIPS list below).
  3. Draw the scene (scene_views.png, and scene_3d.html to rotate in a browser).
  4. Run the C++ radar bench FOUR times (each run = one full rotation):
        ships_flat  ships use the MATLAB RCS tables, land present but returns 0
        land_flat   land only, brightness from SURF
        ships_coh   as ships_flat, coherent + narrower beam (for the "realistic" look)
        land_coh    as land_flat,  coherent + narrower beam
     Why separate runs: the radar library can use only ONE scattering model
     per run (RCS tables or SURF), and we want tables for ships but SURF for
     land. So we scan twice and add the two pictures.
  5. Add the pairs:
        ppi_before.png     = ships_flat + land_flat              (flat beam, no noise)
        ppi_realistic.png  = blur(ships_coh + land_coh) + noise  (soft beam, speckle, noise)
     The blur and noise come from tools/halo20_look.py and are applied here in
     Python, after the library (the library itself does not know about them).
  6. Draw close-ups of the harbour, headland, island, beach and one small boat.

Known limits
  - Everything is made up (not a real place).
  - Land brightness (SURF) is NOT calibrated for land at X-band; what the
    picture shows reliably is the PATTERN (what is lit, what is shadowed).
  - In the land-only runs the ships are absent, so they do not shadow the
    land behind them (small error).

Coordinates: radar at the origin, RADAR_HEIGHT_M above the sea,
x = east, y = north, z = up, metres.

Output in results/coast_scene/halo20/coast/ (OUTPUT_DIR below).
tools/mas10_coast.py imports this file and changes COAST_SCALE, OUTPUT_DIR etc.
to reuse the same scene for the MAS10.
"""

import copy
import json
import os
import struct
import subprocess
import sys
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halo20_look as smudge          # noqa: E402  soft beam, speckle, noise (lab-only post-processing)
import halo20_ppi as halo20_setup     # noqa: E402  HALO20 radar settings, bench path, model paths
import ppi_render                     # noqa: E402  draws the round radar picture (PPI)

# ---------------------------------------------------------------- settings
OUTPUT_DIR = os.path.join(halo20_setup.OUT, "coast")
GEOMETRY_DIR = os.path.join(OUTPUT_DIR, "geom")    # STL files of the land
RADAR_HEIGHT_M = 4.0                               # [assumed] small-boat mast
TERRAIN_GRID_M = 10.0                              # spacing of the terrain height grid
TILE_SIZE_M = 300.0                                # mainland is cut into tiles of this size
COAST_SCALE = 1.0                                  # shrinks the coast sideways (MAS10 uses 0.4); heights unchanged

# The ships. One row per ship:
#   label            name shown on the pictures
#   mesh             mesh file inside assets/models
#   scale            scale from the model's .sdf
#   rcs_name         key of this ship in the RCS table file
#   bow_ccw_deg      direction of the bow in the mesh, degrees counter-clockwise from mesh +X
#   range_m          distance from the radar
#   bearing_deg      direction from the radar, clockwise from north
#   aspect_deg       how the radar sees it: 0 bow-on, 90 broadside, 180 stern-on
import scenes  # noqa: E402  assets/scenes/*.json
SHIPS = scenes.ships("coast_halo20")      # defined in assets/scenes/coast_halo20.json

# (label, range_m, bearing_deg) of the land features, for labels on the pictures.
# Filled in by find_landmarks() from the built geometry.
LANDMARKS = []


def range_and_bearing(x, y):
    """Point (east x, north y) -> (distance from radar, bearing clockwise from north)."""
    return float(np.hypot(x, y)), float(np.degrees(np.arctan2(x, y)))


def find_landmarks(land_parts):
    """Work out where each land feature is (centre of its triangles), for labelling."""
    centre_xy = {name: np.asarray(tris).reshape(-1, 3)[:, :2].mean(0) for name, _, tris in land_parts}
    headland_x = -1150 * COAST_SCALE
    beach_x = 1414.0 * COAST_SCALE
    LANDMARKS.clear()
    LANDMARKS.append(("cliff headland", *range_and_bearing(headland_x, shoreline_y(np.array([-1150.0 * COAST_SCALE]))[0])))
    LANDMARKS.append(("breakwater", *range_and_bearing(*centre_xy["breakwater"])))
    LANDMARKS.append(("harbour buildings", *range_and_bearing(*centre_xy["buildings"])))
    LANDMARKS.append(("island", *range_and_bearing(*centre_xy["island"])))
    LANDMARKS.append(("beach", *range_and_bearing(beach_x, shoreline_y(np.array([beach_x]))[0])))


# ================================================================ STEP 1: build the land
def smooth_noise(shape, smoothness_cells, seed):
    """Smooth random bumps (zero mean, std 1) on a grid. Larger smoothness_cells
    = wider, gentler bumps. Fixed seed, so the same land every run."""
    rng = np.random.default_rng(seed)
    spectrum = np.fft.fft2(rng.standard_normal(shape))
    freq_y = np.fft.fftfreq(shape[0])[:, None]
    freq_x = np.fft.fftfreq(shape[1])[None, :]
    spectrum *= np.exp(-(freq_x ** 2 + freq_y ** 2) * (smoothness_cells ** 2) * 2 * np.pi ** 2)   # low-pass
    noise = np.real(np.fft.ifft2(spectrum))
    return noise / noise.std()


def shoreline_y(x):
    """North coordinate of the mainland shoreline at east coordinate x [m]."""
    return COAST_SCALE * _shoreline_y_unscaled(np.asarray(x) / COAST_SCALE)


def _shoreline_y_unscaled(x):
    return (1950                                          # shore about 1.95 km north
            + 180 * np.sin(x / 600) + 120 * np.sin(x / 230 + 1)   # gentle wiggles
            - 620 * np.exp(-((x + 1150) / 260) ** 2)      # headland sticking out to sea (west)
            + 260 * np.exp(-((x - 420) / 170) ** 2))      # harbour bay cut inland (east)


def mainland():
    """Height grid of the mainland: X, Y, Z arrays [m]."""
    xs = np.arange(-3000 * COAST_SCALE, 3000 * COAST_SCALE + TERRAIN_GRID_M, TERRAIN_GRID_M)
    ys = np.arange(1200 * COAST_SCALE, 3300 * COAST_SCALE + TERRAIN_GRID_M, TERRAIN_GRID_M)
    X, Y = np.meshgrid(xs, ys)
    inland_m = Y - shoreline_y(X)                       # > 0 on land, < 0 at sea
    # hills rise to ~45 m going inland, with random bumps
    hills = 45 * (1 - np.exp(-np.maximum(inland_m, 0) / (700 * COAST_SCALE))) * \
        (0.75 + 0.35 * smooth_noise(X.shape, 25 * COAST_SCALE * 10 / TERRAIN_GRID_M, 1))
    beach = 2.5 * np.clip(inland_m / 45, 0, 1)          # 2.5 m beach over the first 45 m
    near_headland = np.exp(-((X + 1150 * COAST_SCALE) / (300 * COAST_SCALE)) ** 2)   # 1 at the headland, 0 far away
    cliff = 26 * near_headland * np.clip(inland_m / 12, 0, 1)                         # 26 m cliff, 12 m wide edge
    height = np.where(
        inland_m > 0,
        np.maximum(beach + hills * (1 - near_headland),
                   cliff + 6 * near_headland * np.clip(inland_m / (200 * COAST_SCALE), 0, 1) + beach * (1 - near_headland)),
        inland_m / 15)                                  # under water: slopes down 1 in 15
    height += 1.2 * smooth_noise(X.shape, 2, 2) * (inland_m > 30)   # small roughness inland
    return X, Y, np.maximum(height, -3.0)               # sea floor no deeper than -3 m (not visible anyway)


def island():
    """Height grid of the island (a ~20 m hill, 1.45 km at bearing 100 deg)."""
    xs = np.arange(1000 * COAST_SCALE, 1900 * COAST_SCALE + TERRAIN_GRID_M, TERRAIN_GRID_M)
    ys = np.arange(-650 * COAST_SCALE, 50 * COAST_SCALE + TERRAIN_GRID_M, TERRAIN_GRID_M)
    X, Y = np.meshgrid(xs, ys)
    centre_x = 1450 * COAST_SCALE * np.sin(np.radians(100))
    centre_y = 1450 * COAST_SCALE * np.cos(np.radians(100))
    distance = np.hypot((X - centre_x) / 1.6, Y - centre_y)     # stretched east-west by 1.6
    height = 20 * np.exp(-(distance / (95 * COAST_SCALE)) ** 2) - 2.0 + 0.8 * smooth_noise(X.shape, 2, 3)
    return X, Y, np.maximum(height, -3.0)


def grid_to_triangles(X, Y, Z, row_start, row_end, col_start, col_end):
    """Turn the grid cells [row_start:row_end, col_start:col_end] into triangles
    (2 per cell). Cells that stay under the sea are dropped."""
    triangles = []
    for i in range(row_start, min(row_end, X.shape[0] - 1)):
        for j in range(col_start, min(col_end, X.shape[1] - 1)):
            corners = [(X[i, j], Y[i, j], Z[i, j]), (X[i, j + 1], Y[i, j + 1], Z[i, j + 1]),
                       (X[i + 1, j + 1], Y[i + 1, j + 1], Z[i + 1, j + 1]), (X[i + 1, j], Y[i + 1, j], Z[i + 1, j])]
            for tri in ((corners[0], corners[1], corners[2]), (corners[0], corners[2], corners[3])):
                if max(v[2] for v in tri) > 0.05:      # some part above the sea
                    triangles.append(tri)
    return triangles


def box_triangles(centre_x, centre_y, base_z, length_x, width_y, height, yaw_deg=0.0):
    """A rectangular box (12 triangles), rotated yaw_deg about its centre."""
    cos_yaw, sin_yaw = np.cos(np.radians(yaw_deg)), np.sin(np.radians(yaw_deg))
    corners = []
    for z in (base_z, base_z + height):
        for sign_x, sign_y in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
            dx, dy = sign_x * length_x / 2, sign_y * width_y / 2
            corners.append((centre_x + cos_yaw * dx - sin_yaw * dy, centre_y + sin_yaw * dx + cos_yaw * dy, z))
    faces = [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]  # bottom, top, 4 sides
    triangles = []
    for a, b, c, d in faces:
        triangles += [(corners[a], corners[b], corners[c]), (corners[a], corners[c], corners[d])]
    return triangles


def write_stl(path, triangles):
    """Save triangles as a binary STL file."""
    tris = np.asarray(triangles, float)
    normals = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-30)
    with open(path, "wb") as f:
        f.write(b"halo20 coast lab".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for k in range(len(tris)):
            f.write(struct.pack("<12fH", *normals[k], *tris[k].ravel(), 0))


def read_stl(path):
    """Triangles (n, 3, 3) from a binary STL file."""
    with open(path, "rb") as f:
        f.read(80)
        count = struct.unpack("<I", f.read(4))[0]
        records = np.frombuffer(f.read(50 * count), dtype=np.dtype([("normal", "<3f4"), ("v", "<9f4"), ("attr", "<u2")]))
    return records["v"].astype(float).reshape(-1, 3, 3)


def coast_world_id():
    """Asset id of the coast world these settings describe (assets/worlds/<id>/)."""
    if (COAST_SCALE, TERRAIN_GRID_M, TILE_SIZE_M) == (1.0, 10.0, 300.0):
        return "coast_v1"
    if (COAST_SCALE, TERRAIN_GRID_M, TILE_SIZE_M) == (0.4, 4.0, 120.0):
        return "coast_v1_mas10"
    raise ValueError(f"no coast world for scale {COAST_SCALE}, grid {TERRAIN_GRID_M}, tile {TILE_SIZE_M}; "
                     "build one with tools/build_assets.py")


def build_land():
    """The land pieces of the coast world, loaded from assets/worlds/<id>/ (east, north,
    up, metres, in world coordinates). Nothing is generated here; the world is built
    once by tools/build_assets.py. Returns a list of (name, stl_path, triangles)."""
    import scenes
    return [(name, path, read_stl(path)) for name, path in scenes.world_parts(coast_world_id())]


def generate_land(out_dir):
    """Generate all land pieces from the terrain settings above and save each as an
    STL in world coordinates in out_dir. Only tools/build_assets.py calls this.
    Returns a list of (name, stl_path, triangles)."""
    os.makedirs(out_dir, exist_ok=True)
    parts = []

    # mainland, cut into square tiles so no single file is huge
    X, Y, Z = mainland()
    cells_per_tile = int(TILE_SIZE_M / TERRAIN_GRID_M)
    tile_number = 0
    for row in range(0, X.shape[0] - 1, cells_per_tile):
        for col in range(0, X.shape[1] - 1, cells_per_tile):
            tris = grid_to_triangles(X, Y, Z, row, row + cells_per_tile, col, col + cells_per_tile)
            if tris:                                    # skip tiles that are all sea
                parts.append((f"land_{tile_number:03d}", tris))
                tile_number += 1

    Xi, Yi, Zi = island()
    parts.append(("island", grid_to_triangles(Xi, Yi, Zi, 0, Xi.shape[0], 0, Xi.shape[1])))

    # harbour: a breakwater from the east side of the bay towards the west ...
    bay_x = 420.0 * COAST_SCALE
    shore_y_east_of_bay = shoreline_y(np.array([bay_x + 260 * COAST_SCALE]))[0]
    parts.append(("breakwater", box_triangles(bay_x + 120 * COAST_SCALE, shore_y_east_of_bay - 170 * COAST_SCALE,
                                              base_z=-3, length_x=380 * COAST_SCALE, width_y=14, height=8.5,
                                              yaw_deg=-15)))
    # ... and 14 buildings of random size on the shore behind it (fixed seed: same town every run)
    rng = np.random.default_rng(5)
    buildings = []
    for n in range(14):
        x = bay_x - 220 * COAST_SCALE + 32 * max(COAST_SCALE, 0.8) * n + rng.uniform(-6, 6)
        y = shoreline_y(np.array([x]))[0] + 45 * max(COAST_SCALE, 0.6) + rng.uniform(0, 60 * COAST_SCALE)
        buildings += box_triangles(x, y, 0.0, rng.uniform(14, 26), rng.uniform(12, 30), rng.uniform(6, 24),
                                   yaw_deg=rng.uniform(-10, 10))
    parts.append(("buildings", buildings))

    # a 30 m mast on top of the headland cliff
    headland_x = -1150 * COAST_SCALE
    parts.append(("mast", box_triangles(headland_x, shoreline_y(np.array([headland_x]))[0] + 40 * COAST_SCALE,
                                        base_z=26, length_x=2, width_y=2, height=30)))

    result = []
    for name, tris in parts:
        path = os.path.join(out_dir, name + ".stl")
        write_stl(path, tris)
        result.append((name, path, tris))
    return result


# ================================================================ STEP 2: targets for the bench
def make_ship_targets():
    """Ships as scene.json targets: mesh, scale, name (for the RCS table) and placement."""
    return [{"mesh": os.path.join(halo20_setup.MODELS, mesh), "scale": [scale, scale, scale], "name": rcs_name,
             "range_m": range_m, "bearing_deg": bearing_deg,
             "heading_deg": halo20_setup.heading(bearing_deg, aspect_deg, bow_ccw_deg)}
            for _, mesh, scale, rcs_name, bow_ccw_deg, range_m, bearing_deg, aspect_deg in SHIPS]


def write_land_in_bench_frame(land_parts):
    """Kept for the callers: the world STLs are used as they are (no files written).
    Returns a list of (name, stl_path)."""
    return [(name, path) for name, path, _ in land_parts]


def make_land_targets(land_files):
    """Land as scene.json targets. The world STLs are in east-north-up with the radar
    at the origin; the bench puts a mesh's x along the heading and y to its left, so
    heading 90 maps east -> east and north -> north."""
    return [{"mesh": path, "name": name, "range_m": 0.0, "bearing_deg": 0.0, "heading_deg": 90.0}
            for name, path in land_files]


# ================================================================ STEP 4: radar settings and runs
def make_configs():
    """The four radar configs (one per bench run). Returns (configs, missing),
    where missing = ships with no RCS table (they get a 100 m2 placeholder)."""
    base = halo20_setup.load_jsonc(halo20_setup.BASE)      # the library's default radar.json (MAS10)
    flat_beam = halo20_setup.halo20(base)                  # overwritten with the HALO20 values
    flat_beam["numerical_sampling"]["max_rays_per_azimuth"] = 60000   # land needs many rays

    rcs_tables = json.load(open(halo20_setup.TABLES))["models"] if os.path.exists(halo20_setup.TABLES) else {}
    missing = [ship[3] for ship in SHIPS if ship[3] not in rcs_tables]
    for name in missing:
        rcs_tables[name] = [[0, 100.0], [180, 100.0]]

    # ships run: RCS tables. Anything not named in the tables (= all land) gets
    # RCS 0, so land is still there (blocks rays, casts shadows) but returns nothing.
    ships_rcs = copy.deepcopy(flat_beam)
    ships_rcs["simulation_assumptions"]["scattering_model"] = "aspect_rcs"
    ships_rcs["aspect_rcs"]["models"] = rcs_tables
    ships_rcs["aspect_rcs"]["default"] = [[0, 0.0], [180, 0.0]]

    # land run: SURF (brightness from the angle each ray hits each triangle)
    land_surf = copy.deepcopy(flat_beam)
    land_surf["simulation_assumptions"]["scattering_model"] = "surf"

    def coherent_narrow_beam(config):
        """For the realistic look: a narrower beam (the rest of the beam width is
        added later by the Python blur) and coherent sum (gives speckle)."""
        config = copy.deepcopy(config)
        config["antenna"]["horizontal_beamwidth_deg"] = smudge.SUB
        config["numerical_sampling"]["horizontal_half_span_deg"] = smudge.SUB / 2
        config["measurement"].update(model="fmcw_hann_coherent")
        return config

    configs = {"ships_flat": ships_rcs, "land_flat": land_surf,
               "ships_coh": coherent_narrow_beam(ships_rcs), "land_coh": coherent_narrow_beam(land_surf)}
    return configs, missing


def scan_with_bench(run_name, config, targets):
    """One full radar rotation with the C++ bench (which calls the fmcw_radar library).
    Writes radar.json and scene.json to <output>/runs/<run_name>/, runs the bench,
    and returns (power per azimuth x range bin [W], range bin size [m])."""
    run_dir = os.path.join(OUTPUT_DIR, "runs", run_name)
    os.makedirs(run_dir, exist_ok=True)
    config_path = os.path.join(run_dir, "radar.json")
    json.dump(config, open(config_path, "w"), indent=1)
    scene_path = os.path.join(run_dir, "scene.json")
    json.dump({"config": config_path, "radar_height_m": RADAR_HEIGHT_M, "rotations": 1, "targets": targets},
              open(scene_path, "w"), indent=1)
    scenes.record_assets(run_dir, targets)
    result = subprocess.run([halo20_setup.BENCH, scene_path, run_dir], capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(run_name + ": " + result.stderr[-2000:])
    print(run_name, result.stdout.strip().splitlines()[-1], flush=True)
    meta = json.load(open(os.path.join(run_dir, "meta.json")))
    return np.load(os.path.join(run_dir, "power_000.npy")).astype(float), meta["bin_m"]


# ================================================================ STEPS 5-6: pictures
def picture_marks():
    """Rings and labels drawn on the PPI: blue = ships, green = land features."""
    marks = [{"range_m": range_m, "bearing_deg": bearing_deg % 360, "label": label,
              "colour": (120, 200, 255), "radius_m": 90}
             for label, _, _, _, _, range_m, bearing_deg, _ in SHIPS]
    marks += [{"range_m": range_m, "bearing_deg": bearing_deg % 360, "label": label,
               "colour": (140, 255, 140), "radius_m": 0}
              for label, range_m, bearing_deg in LANDMARKS]
    return marks


def save_ppi(counts, bin_m, title, subtitle, path):
    """Draw and save one round radar picture."""
    settings = SimpleNamespace(bin_size_m=bin_m, model=title)
    rgb = ppi_render.render(counts, np.ones(counts.shape[0], bool), settings, marks=picture_marks(), title=title,
                            subtitle=subtitle, size=900, zoom_m=0)
    ppi_render.save_png(rgb, path)


def save_closeups(images, bin_m):
    """Close-up boxes (north up) around each feature, one row per picture.
    images = {row name: counts array}. Shown as dB above the median of each range bin."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    landmark = {label: (range_m, bearing_deg) for label, range_m, bearing_deg in LANDMARKS}
    commando = [ship for ship in SHIPS if ship[3] == "commando"][0]
    commando_range, commando_bearing = commando[5], commando[6]
    # (title, range, bearing, half box size [m])
    spots = [("harbour: breakwater, buildings, FREMM", *landmark["breakwater"], max(60, 450 * COAST_SCALE)),
             ("cliff headland", *landmark["cliff headland"], max(60, 300 * COAST_SCALE)),
             ("island", *landmark["island"], max(60, 300 * COAST_SCALE)),
             ("beach", *landmark["beach"], max(60, 300 * COAST_SCALE)),
             (f"commando {commando_range} m", commando_range, commando_bearing, max(40, 120 * COAST_SCALE))]
    fig, axes = plt.subplots(len(images), len(spots), figsize=(3.3 * len(spots), 3.3 * len(images)),
                             squeeze=False)
    pixels = 260
    for row, (image_name, counts) in enumerate(images.items()):
        counts = counts.astype(float)
        background = np.median(counts, axis=0)          # per range bin
        n_azimuths = counts.shape[0]
        for col, (title, range_m, bearing_deg, half) in enumerate(spots):
            # x/y of every pixel in the box, then look up its azimuth and range bin
            centre_x, centre_y = range_m * np.sin(np.radians(bearing_deg)), range_m * np.cos(np.radians(bearing_deg))
            v, u = np.mgrid[0:pixels, 0:pixels]
            x = centre_x + ((u + 0.5) / pixels * 2 - 1) * half
            y = centre_y - ((v + 0.5) / pixels * 2 - 1) * half
            azimuth = (np.mod(np.arctan2(x, y), 2 * np.pi) / (2 * np.pi) * n_azimuths).astype(int) % n_azimuths
            range_bin = np.clip((np.hypot(x, y) / bin_m).astype(int), 0, counts.shape[1] - 1)
            ax = axes[row, col]
            im = ax.imshow((counts[azimuth, range_bin] - background[range_bin]) * 0.5,   # 0.5 dB per count
                           cmap="inferno", vmin=0, vmax=60, extent=[-half, half, -half, half])
            ax.set_xticks([]); ax.set_yticks([])
            if row == 0:
                ax.set_title(f"{title}\n(box ±{half} m)", fontsize=8)
            if col == 0:
                ax.set_ylabel(image_name, fontsize=8)
    fig.colorbar(im, ax=axes, shrink=0.5, label="dB above background")
    fig.suptitle(os.path.basename(os.path.dirname(OUTPUT_DIR)) + " lab with a coastline: close-ups (north up)",
                 fontsize=10)
    fig.savefig(os.path.join(OUTPUT_DIR, "closeups.png"), dpi=100)


# ================================================================ STEP 3: scene views
def ships_in_world():
    """Ship triangles in world coordinates, placed the same way the bench places
    them (only for the scene views; the bench loads the meshes itself)."""
    sys.path.insert(0, os.path.join(halo20_setup.LAB, "results", "ship_rcs/xband_tables_matlab"))
    import dae_reader
    result = []
    for label, mesh, scale, _, bow_ccw_deg, range_m, bearing_deg, aspect_deg in SHIPS:
        path = os.path.join(halo20_setup.MODELS, mesh)
        if path.endswith(".stl"):   # lab mesh (the upright DTMB)
            tris = read_stl(path) * scale
        else:
            tris = np.concatenate([t for _, t in dae_reader.load(path)]) * scale
        heading = np.radians(halo20_setup.heading(bearing_deg, aspect_deg, bow_ccw_deg))  # mesh +X, clockwise from north
        forward = np.array([np.sin(heading), np.cos(heading)])
        left = np.array([-np.cos(heading), np.sin(heading)])
        centre = range_m * np.array([np.sin(np.radians(bearing_deg)), np.cos(np.radians(bearing_deg))])
        xy = centre + tris[..., :1] * forward + tris[..., 1:2] * left
        result.append((label, np.concatenate([xy, tris[..., 2:3]], axis=-1)))
    return result


def save_scene_views(land_parts, ships):
    """scene_views.png: a top-view map and a 3D view."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    fig = plt.figure(figsize=(16, 7.5))

    # --- top view
    ax = fig.add_subplot(1, 2, 1)
    X, Y, Z = mainland()
    ax.contourf(X, Y, np.where(Z > 0, Z, np.nan), levels=12, cmap="YlOrBr")
    Xi, Yi, Zi = island()
    ax.contourf(Xi, Yi, np.where(Zi > 0, Zi, np.nan), levels=6, cmap="YlOrBr")
    for name, _, tris in land_parts:
        if name in ("breakwater", "buildings", "mast"):
            tris = np.asarray(tris)
            ax.scatter(tris[..., 0].ravel(), tris[..., 1].ravel(), s=0.5, c="k")
    for label, tris in ships:
        # outline = all ship points sorted by angle around the ship's centre
        points = tris[..., :2].reshape(-1, 2)
        offset = points - points.mean(0)
        order = np.argsort(np.arctan2(offset[:, 1], offset[:, 0]))
        ax.fill(*points[order].T, color="tab:blue")
        cx, cy = tris[..., 0].mean(), tris[..., 1].mean()
        ax.annotate(label, (cx, cy), xytext=(cx + 120 * COAST_SCALE, cy + 120 * COAST_SCALE), fontsize=8,
                    color="tab:blue", arrowprops=dict(arrowstyle="-", color="tab:blue"))
    ax.plot(0, 0, "r^", ms=10)
    ax.annotate("radar (4 m)", (0, 0), xytext=(60 * COAST_SCALE, -180 * COAST_SCALE), color="r")
    for ring_m in (1000 * COAST_SCALE, 2000 * COAST_SCALE, 3000 * COAST_SCALE):
        ax.add_patch(plt.Circle((0, 0), ring_m, fill=False, ls=":", color="grey"))
    ax.set_aspect("equal")
    ax.set_xlim(-3100 * COAST_SCALE, 3100 * COAST_SCALE); ax.set_ylim(-3100 * COAST_SCALE, 3300 * COAST_SCALE)
    ax.set_facecolor("#cfe3f3"); ax.set_title("Top view (x east, y north; land height colour, 0-70 m)")
    ax.set_xlabel("east (m)"); ax.set_ylabel("north (m)")

    # --- 3D view
    ax3 = fig.add_subplot(1, 2, 2, projection="3d")
    every = 3                                           # thin the grid so it draws quickly
    Xs, Ys, Zs = X[::every, ::every], Y[::every, ::every], Z[::every, ::every]
    ax3.plot_surface(Xs, Ys, np.where(Zs > 0, Zs, np.nan), cmap="YlOrBr", linewidth=0, antialiased=False)
    ax3.plot_surface(Xi[::2, ::2], Yi[::2, ::2], np.where(Zi[::2, ::2] > 0, Zi[::2, ::2], np.nan),
                     cmap="YlOrBr", linewidth=0)
    for name, _, tris in land_parts:
        if name in ("breakwater", "buildings", "mast"):
            ax3.add_collection3d(Poly3DCollection(np.asarray(tris), facecolor="grey", edgecolor="none"))
    for label, tris in ships:
        above_sea = tris[tris[..., 2].mean(1) > 0]
        ax3.add_collection3d(Poly3DCollection(above_sea, facecolor="tab:blue", edgecolor="none"))
    ax3.scatter([0], [0], [RADAR_HEIGHT_M], c="r", marker="^", s=60)
    ax3.set_xlim(-3000 * COAST_SCALE, 3000 * COAST_SCALE); ax3.set_ylim(-3000 * COAST_SCALE, 3300 * COAST_SCALE)
    ax3.set_zlim(0, 300 * COAST_SCALE)
    ax3.set_box_aspect((1, 1, 0.12)); ax3.view_init(elev=18, azim=-110)
    ax3.set_title("3D view from the south-west (height x10)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_DIR, "scene_views.png"), dpi=95)


def save_scene_3d_html(land_parts, ships):
    """scene_3d.html: a page you open in a browser and rotate with the mouse.
    The geometry is packed into the page (base64 float32), drawn with three.js."""
    import base64

    def pack(triangles):
        return base64.b64encode(np.asarray(triangles, np.float32).reshape(-1).tobytes()).decode()

    X, Y, Z = mainland()
    every = 2                                           # half-resolution land keeps the page small
    groups = [("land", pack(grid_to_triangles(X[::every, ::every], Y[::every, ::every], Z[::every, ::every],
                                              0, 10 ** 6, 0, 10 ** 6)), "#b49a6a")]
    Xi, Yi, Zi = island()
    groups.append(("island", pack(grid_to_triangles(Xi, Yi, Zi, 0, 10 ** 6, 0, 10 ** 6)), "#b49a6a"))
    for name, _, tris in land_parts:
        if name in ("breakwater", "buildings", "mast"):
            groups.append((name, pack(tris), "#8c8c8c"))
    for label, tris in ships:
        groups.append((label, pack(tris), "#2a78d6"))
    labels = [(label, float(tris[..., 0].mean()), float(tris[..., 1].mean()), float(tris[..., 2].max()))
              for label, tris in ships]
    labels += [(label, r * np.sin(np.radians(b)), r * np.cos(np.radians(b)), 60.0) for label, r, b in LANDMARKS]
    data = json.dumps({"groups": groups, "labels": labels, "radar": RADAR_HEIGHT_M, "S": COAST_SCALE})
    page = HTML_TEMPLATE.replace("__DATA__", data)
    open(os.path.join(OUTPUT_DIR, "scene_3d.html"), "w").write(page)


# The 3D page. __DATA__ is replaced by the geometry above. D.S = COAST_SCALE.
HTML_TEMPLATE = r"""<!doctype html><html><head><meta charset="utf-8"><title>HALO20 lab coast scene</title>
<style>body{margin:0;background:#0d1117;color:#ddd;font:13px sans-serif;overflow:hidden}
#info{position:absolute;top:8px;left:10px;background:#0008;padding:6px 10px;border-radius:6px}
.lab{position:absolute;color:#fff;font-size:12px;pointer-events:none;text-shadow:0 0 3px #000}</style></head><body>
<div id="info"><b>HALO20 lab scene</b> (invented coast). Drag = rotate, wheel = zoom, right-drag = pan.<br>
Blue = LOTUSim ships (true size), grey = breakwater / buildings, red cone = radar (4 m).
Heights x<span id="ex">3</span> <button id="b">toggle height x1 / x3</button></div>
<script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
<script>
const D=__DATA__;
const scene=new THREE.Scene();scene.background=new THREE.Color(0x0d1117);
const cam=new THREE.PerspectiveCamera(50,innerWidth/innerHeight,1,20000);cam.up.set(0,0,1);cam.position.set(-1500*D.S,-3500*D.S,1500*D.S);
const ren=new THREE.WebGLRenderer({antialias:true});ren.setSize(innerWidth,innerHeight);document.body.appendChild(ren.domElement);
const ctl=new THREE.OrbitControls(cam,ren.domElement);ctl.target.set(0,800*D.S,0);ctl.update();
scene.add(new THREE.HemisphereLight(0xffffff,0x334455,0.9));const sun=new THREE.DirectionalLight(0xffffff,0.6);sun.position.set(-1,-2,3);scene.add(sun);
const world=new THREE.Group();scene.add(world);
const sea=new THREE.Mesh(new THREE.PlaneGeometry(8000,8000),new THREE.MeshPhongMaterial({color:0x1d4f7a,transparent:true,opacity:0.85}));world.add(sea);
for(const [name,b64,col] of D.groups){const bin=atob(b64);const buf=new Float32Array(bin.length/4);const dv=new DataView(new ArrayBuffer(bin.length));
 for(let i=0;i<bin.length;i++)dv.setUint8(i,bin.charCodeAt(i));for(let i=0;i<buf.length;i++)buf[i]=dv.getFloat32(i*4,true);
 const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(buf,3));g.computeVertexNormals();
 world.add(new THREE.Mesh(g,new THREE.MeshPhongMaterial({color:col,side:THREE.DoubleSide,flatShading:true})));}
const radar=new THREE.Mesh(new THREE.ConeGeometry(25*D.S,60*D.S,12),new THREE.MeshPhongMaterial({color:0xff3030}));radar.rotation.x=-Math.PI/2;radar.position.set(0,0,D.radar+30*D.S);world.add(radar);
for(const r of [1000*D.S,2000*D.S,3000*D.S]){const c=new THREE.RingGeometry(r-2-2*D.S,r+2+2*D.S,128);world.add(new THREE.Mesh(c,new THREE.MeshBasicMaterial({color:0x6688aa,side:THREE.DoubleSide})));}
let ex=3;world.scale.set(1,1,ex);document.getElementById('b').onclick=()=>{ex=ex==3?1:3;world.scale.set(1,1,ex);document.getElementById('ex').textContent=ex;};
const els=D.labels.map(([t,x,y,z])=>{const e=document.createElement('div');e.className='lab';e.textContent=t;document.body.appendChild(e);return [e,x,y,z];});
addEventListener('resize',()=>{cam.aspect=innerWidth/innerHeight;cam.updateProjectionMatrix();ren.setSize(innerWidth,innerHeight);});
(function loop(){requestAnimationFrame(loop);ctl.update();ren.render(scene,cam);
 for(const [e,x,y,z] of els){const v=new THREE.Vector3(x,y,(z+20)*ex).project(cam);e.style.display=v.z<1?'block':'none';
  e.style.left=((v.x+1)/2*innerWidth)+'px';e.style.top=((1-v.y)/2*innerHeight)+'px';}})();
</script></body></html>"""


# ================================================================ main
def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # STEP 1: build the land (STL files) and find where its features are
    land_parts = build_land()
    find_landmarks(land_parts)
    print("landmarks", [(label, round(r), round(b)) for label, r, b in LANDMARKS], flush=True)
    print("land parts", len(land_parts), "triangles", sum(len(t) for _, _, t in land_parts), flush=True)

    # STEP 3: pictures of the scene itself
    ships = ships_in_world()
    save_scene_views(land_parts, ships)
    save_scene_3d_html(land_parts, ships)
    print("wrote scene_views.png and scene_3d.html", flush=True)
    if "--scene" in sys.argv:
        return

    # STEP 2: targets for the bench
    land_targets = make_land_targets(write_land_in_bench_frame(land_parts))
    ship_targets = make_ship_targets()

    # STEP 4: four radar runs. The library uses one scattering model per run, so
    # ships (RCS tables) and land (SURF) are scanned separately and added below.
    configs, missing = make_configs()
    ships_flat, bin_m = scan_with_bench("ships_flat", configs["ships_flat"], ship_targets + land_targets)
    land_flat, _ = scan_with_bench("land_flat", configs["land_flat"], land_targets)
    ships_coherent, _ = scan_with_bench("ships_coh", configs["ships_coh"], ship_targets + land_targets)
    land_coherent, _ = scan_with_bench("land_coh", configs["land_coh"], land_targets)

    # STEP 5: add ships + land into one picture
    picture_before = ships_flat + land_flat
    # realistic: blur across azimuth (soft beam, rest of the 4.9 deg), then receiver noise
    beam_blur, _ = smudge.sub_kernel()
    rng = np.random.default_rng(11)
    noise = rng.exponential(smudge.NOISE_W, picture_before.shape)
    picture_realistic = smudge.spread(ships_coherent + land_coherent, beam_blur) + noise

    # power [W] -> display counts, with the floor 10 dB below the noise
    display_floor_dbw = 10 * np.log10(smudge.NOISE_W) - 10
    counts_before = smudge.to_counts(picture_before, display_floor_dbw)
    counts_realistic = smudge.to_counts(picture_realistic, display_floor_dbw)

    subtitle = "HALO20 lab, radar 4 m; ships: MATLAB X-band tables" + (
        f" (100 m2 placeholder: {', '.join(missing)})" if missing else "") + "; land: SURF (uncalibrated)"
    save_ppi(counts_before, bin_m, "Coast, before: flat beam, no noise", subtitle,
             os.path.join(OUTPUT_DIR, "ppi_before.png"))
    save_ppi(counts_realistic, bin_m, "Coast, realistic look: soft beam + speckle + noise", subtitle,
             os.path.join(OUTPUT_DIR, "ppi_realistic.png"))

    # STEP 6: close-ups
    save_closeups({"before": counts_before, "realistic": counts_realistic}, bin_m)
    print("done", flush=True)


if __name__ == "__main__":
    main()
