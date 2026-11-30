"""Canal v3 forest: the Sketchfab "Jungle Tree" (KirillSeO, CC BY 4.0) in place of the
generated casuarinas (merged 2026-11-19; old casuarinas.stl and page in
assets/worlds/canal_v3/backup_2026-11-19_casuarinas/).

Inputs (assets/worlds/canal_v3/source/jungle_tree/):
  Tree.obj                 the downloaded model as is: bark mesh + leaf cards, y-up, 3.82 m tall
  placements.json          one row per tree, page frame: [east_m, north_m, base_z_m, scale, turn_rad]
                           (474 trees: casuarina trunk spots thinned so crowns just touch,
                           scaled uniformly to each casuarina's height, 13.5-20.2 m)
Outputs:
  assets/worlds/canal_v3/jungle_forest.stl      all trees, page frame (x east, y north, z up)
  source/canal_scene_v3.html                    casuarinas group removed, jungle trees drawn as instances

    python3 tools/canal_jungle_forest.py           # writes the STL and patches the page (once)
    python3 tools/build_assets.py registry         # then refresh sha256 in assets/assets.json

Note: tools/build_assets.py canal_v3 rebuilds parts from the page's groups only; the
jungle forest is not a page group, it comes from this script.
"""
import json, os, struct, sys
import numpy as np

LAB = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
W = os.path.join(LAB, "assets", "worlds", "canal_v3")
SRC = os.path.join(W, "source", "jungle_tree")
PAGE = os.path.join(W, "source", "canal_scene_v3.html")
MARK = "/* jungle_forest instances */"


def obj_parts(p):
    V, parts, mat = [], {}, None
    for line in open(p, errors="ignore"):
        t = line.split()
        if not t:
            continue
        if t[0] == "v":
            V.append([float(x) for x in t[1:4]])
        elif t[0] == "usemtl":
            mat = t[1]
        elif t[0] == "f":
            i = [int(q.split("/")[0]) - 1 for q in t[1:]]
            parts.setdefault(mat, []).extend((i[0], i[k], i[k + 1]) for k in range(1, len(i) - 1))
    V = np.array(V)
    V = np.stack([V[:, 0], -V[:, 2], V[:, 1]], 1)            # y-up -> z-up
    return {m: V[np.array(f)] for m, f in parts.items()}


def write_stl(p, tris):
    tris = tris.astype(np.float32)
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12)
    rec = np.zeros(len(tris), np.dtype([("n", "<3f4"), ("v", "<9f4"), ("a", "<u2")]))
    rec["n"], rec["v"] = n, tris.reshape(-1, 9)
    with open(p, "wb") as f:
        f.write(b"canal_v3 jungle_forest".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        f.write(rec.tobytes())


def main():
    import base64
    parts = obj_parts(os.path.join(SRC, "Tree.obj"))
    tree = np.concatenate(list(parts.values()))
    place = json.load(open(os.path.join(SRC, "placements.json")))
    out = []
    for e, n, z0, s, a in place:
        R = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
        out.append(tree @ R.T * s + np.array([e, n, z0]))
    out = np.concatenate(out)
    write_stl(os.path.join(W, "jungle_forest.stl"), out)
    print("jungle_forest.stl:", len(place), "trees,", len(out), "triangles")

    page = open(PAGE).read()
    if MARK in page:
        print("page already has the jungle forest")
        return
    i = page.index("const D=") + 8
    j = page.index(";\n", i)
    d = json.loads(page[i:j])
    d["groups"] = [g for g in d["groups"] if g[0] != "casuarinas"]
    b64 = lambda a: base64.b64encode(np.ascontiguousarray(a, np.float32).tobytes()).decode()  # noqa: E731
    jt = {"bark": b64(parts["Trank_bark"]), "leaves": b64(parts["polySurface1SG1"]), "inst": place}
    code = (MARK + "\nconst JT=" + json.dumps(jt) + ";\n"
            "function jtGeom(b){const bin=atob(b);const u8=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)u8[i]=bin.charCodeAt(i);"
            "const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(new Float32Array(u8.buffer),3));g.computeVertexNormals();return g;}\n"
            "for(const [b,col] of [[JT.bark,0x6b4a2b],[JT.leaves,0x2f5f30]]){const im=new THREE.InstancedMesh(jtGeom(b),"
            "new THREE.MeshPhongMaterial({color:col,side:THREE.DoubleSide,flatShading:true}),JT.inst.length);"
            "const m=new THREE.Matrix4(),q=new THREE.Quaternion(),ax=new THREE.Vector3(0,0,1);"
            "JT.inst.forEach(([e,n,z,s,a],i)=>{q.setFromAxisAngle(ax,a);m.compose(new THREE.Vector3(e,n,z),q,new THREE.Vector3(s,s,s));im.setMatrixAt(i,m);});"
            "world.add(im);}\n")
    hook = "const radar=new THREE.Mesh("
    page = page[:i] + json.dumps(d) + page[j:]
    page = page.replace(hook, code + hook, 1)
    page = page.replace("greens = trees (leaf clumps)",
                        "greens = trees (east forest: Sketchfab \"Jungle Tree\" by KirillSeO, CC BY 4.0, 474 copies)", 1)
    open(PAGE, "w").write(page)
    print("page patched:", PAGE)


if __name__ == "__main__":
    sys.exit(main())
