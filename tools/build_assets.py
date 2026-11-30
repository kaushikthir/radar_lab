"""Build assets once. Run only on purpose; experiments never generate geometry.

    python3 tools/build_assets.py coast_v1          full-size synthetic coast (HALO20 tests)
    python3 tools/build_assets.py coast_v1_mas10    the MAS10 coast (0.4 x sideways, 4 m grid, 120 m tiles)
    python3 tools/build_assets.py canal_v3          canal groups from assets/worlds/canal_v3/source/canal_scene_v3.html
    python3 tools/build_assets.py registry          rewrite assets/assets.json (files, tags, sha256)

A world that already exists is never overwritten: build a new id instead (e.g. canal_v4).
Worlds are written east-north-up, metres, sea level z = 0, in world coordinates.
"""
import base64, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scenes as SC  # noqa: E402

COAST = {"coast_v1": (1.0, 10.0, 300.0), "coast_v1_mas10": (0.4, 4.0, 120.0)}   # scale, grid, tile
COAST_TAGS = {"island": ["land"], "breakwater": ["structure"], "buildings": ["structure"], "mast": ["structure"]}
CANAL_PAGE = os.path.join(SC.WORLDS, "canal_v3", "source", "canal_scene_v3.html")
CANAL_TAGS = {
    "flat": {"land_west", "land_coney", "promenade", "cycle_path", "path_red_lines", "path_dashes", "dam_road"},
    "trees": {"jungle_forest", "understory", "rain_trees", "overhangs"},
    "rail": {"railing", "parapet", "path_lamps", "lamp_heads", "benches", "dam_fence", "lamp_posts"},
}


def new_world_dir(world_id):
    d = os.path.join(SC.WORLDS, world_id)
    if os.path.exists(d) and any(f.endswith(".stl") for f in os.listdir(d)):
        sys.exit(f"{d} already has geometry: build a new world id instead of overwriting")
    os.makedirs(d, exist_ok=True)
    return d


def build_coast(world_id):
    import halo20_coast as C
    C.COAST_SCALE, C.TERRAIN_GRID_M, C.TILE_SIZE_M = COAST[world_id]
    parts = C.generate_land(new_world_dir(world_id))
    meta = {"source": "tools/halo20_coast.py generate_land()", "settings": dict(zip(["scale", "grid_m", "tile_m"], COAST[world_id])),
            "order": [n for n, _, _ in parts]}
    json.dump(meta, open(os.path.join(SC.WORLDS, world_id, "world.json"), "w"), indent=1)
    print(world_id, len(parts), "parts")


def build_canal_v3():
    import halo20_coast as C
    s = open(CANAL_PAGE).read()
    i = s.index("const D=") + 8
    d = json.loads(s[i:s.index(";\n", i)])
    out = new_world_dir("canal_v3")
    names = []
    for name, b64, _ in d["groups"]:
        tris = np.frombuffer(base64.b64decode(b64), np.float32).reshape(-1, 3, 3).astype(float)
        C.write_stl(os.path.join(out, name + ".stl"), tris)
        names.append(name)
    meta = {"source": "source/canal_scene_v3.html (the user's v3 scene page)", "radar_height_m": float(d["radar"]),
            "order": sorted(names)}
    json.dump(meta, open(os.path.join(out, "world.json"), "w"), indent=1)
    print("canal_v3", len(names), "groups, radar height", d["radar"])


def tags_for(world_id, part):
    if world_id.startswith("coast"):
        return ["land"] if part.startswith("land_") else COAST_TAGS.get(part, [])
    if world_id.startswith("canal"):
        return [t for t, members in CANAL_TAGS.items() if part in members]
    return []


def build_registry():
    reg = {"models": {}, "worlds": {}}
    for m in sorted(os.listdir(SC.MODELS)):
        files = []
        for root, _, fs in os.walk(os.path.join(SC.MODELS, m)):
            for f in sorted(fs):
                if f.lower().endswith((".dae", ".stl", ".obj")):
                    p = os.path.join(root, f)
                    files.append({"file": os.path.relpath(p, SC.ASSETS), "sha256": SC.sha256(p)})
        reg["models"][m] = {"files": files}
    for w in sorted(os.listdir(SC.WORLDS)):
        meta = json.load(open(os.path.join(SC.WORLDS, w, "world.json")))
        parts = [{"name": n, "file": f"worlds/{w}/{n}.stl", "tags": tags_for(w, n),
                  "sha256": SC.sha256(os.path.join(SC.WORLDS, w, n + ".stl"))} for n in meta["order"]]
        reg["worlds"][w] = {k: v for k, v in meta.items() if k != "order"} | {"parts": parts}
    json.dump(reg, open(SC.REGISTRY, "w"), indent=1)
    print("registry:", len(reg["models"]), "models,", len(reg["worlds"]), "worlds")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what in COAST:
        build_coast(what)
    elif what == "canal_v3":
        build_canal_v3()
    elif what == "registry":
        build_registry()
    else:
        sys.exit(__doc__)
