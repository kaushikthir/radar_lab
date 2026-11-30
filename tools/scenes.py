"""Scenes from saved assets: nothing is generated at run time.

    assets/models/<model>/...        meshes (copied from LOTUSim, now ours), shapes/
    assets/worlds/<world>/*.stl      static environments, east-north-up, metres, sea level z = 0
    assets/scenes/<scene>.json       which models and worlds, where, and the radar pose
    assets/assets.json               registry: every asset file with its sha256

Worlds and models are built once with tools/build_assets.py; a changed world is a new
id (canal_v4), never an overwrite. Every bench run records the files it used and their
sha256 in assets_used.json (record_assets), so runs can be shown to share geometry.
"""
import hashlib, json, math, os

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ASSETS = os.path.join(LAB, "assets")
MODELS = os.path.join(ASSETS, "models")
WORLDS = os.path.join(ASSETS, "worlds")
SCENES = os.path.join(ASSETS, "scenes")
REGISTRY = os.path.join(ASSETS, "assets.json")


def load(name):
    """The scene definition assets/scenes/<name>.json."""
    return json.load(open(os.path.join(SCENES, name + ".json")))


def registry():
    return json.load(open(REGISTRY))


def world_parts(world_id):
    """[(part name, absolute stl path)] of a world, in registry order."""
    w = registry()["worlds"][world_id]
    return [(p["name"], os.path.join(ASSETS, p["file"])) for p in w["parts"]]


def world_tags(world_id):
    """{part name: [tags]} of a world."""
    return {p["name"]: p.get("tags", []) for p in registry()["worlds"][world_id]["parts"]}


def ships(name):
    """Ships of a scene as the tuples the coast scripts use:
    (label, mesh path under assets/models, scale, rcs_name, bow_ccw_deg, range_m, bearing_deg, aspect_deg)."""
    return [(s["label"], s["mesh"], s["scale"], s["rcs_name"], s["bow_ccw_deg"], s["range_m"],
             s["bearing_deg"], s["aspect_deg"]) for s in load(name).get("ships", [])]


def world_targets(name, drop_tags=(), keep_tags=None):
    """Bench targets for the world of a scene, placed relative to the scene's radar.
    World STLs are east-north-up in world coordinates; the bench puts a mesh's x along
    the target heading and y to its left, so heading 90 maps east -> east, north -> north.
    The world origin sits at (-radar_east, -radar_north) from the radar.
    drop_tags: leave out parts with any of these tags. keep_tags: keep only parts with one of these."""
    sc = load(name)
    world = sc["world"]
    e, n = sc["radar"].get("east", 0.0), sc["radar"].get("north", 0.0)
    rng = math.hypot(e, n)
    brg = math.degrees(math.atan2(-e, -n)) if rng > 0 else 0.0
    tags = world_tags(world)
    out = []
    for part, path in world_parts(world):
        t = set(tags[part])
        if t & set(drop_tags) or (keep_tags is not None and not t & set(keep_tags)):
            continue
        out.append({"mesh": path, "name": part, "range_m": rng, "bearing_deg": brg, "heading_deg": 90.0})
    return out


def radar_height(name):
    return load(name)["radar"]["height_m"]


_hash_cache = {}


def sha256(path):
    st = os.stat(path)
    key = (path, st.st_size, st.st_mtime_ns)
    if key not in _hash_cache:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        _hash_cache[key] = h.hexdigest()
    return _hash_cache[key]


def record_assets(run_dir, targets, scene=None):
    """Write <run_dir>/assets_used.json: every mesh a run used, with its sha256."""
    used = {}
    for t in targets:
        p = os.path.abspath(t["mesh"])
        if os.path.exists(p):
            used[os.path.relpath(p, LAB)] = sha256(p)
    json.dump({"scene": scene, "files": used}, open(os.path.join(run_dir, "assets_used.json"), "w"), indent=1)
