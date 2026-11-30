"""
COLLADA (.dae) reader for the LOTUSim vessel meshes, in metres, z up.

Fixes over ../xband_ship_check_2026-11/rawdae.py (which returned 0 triangles
for WAM-V and DTMB):
- reads <polylist> and <polygons> as well as <triangles> (fan-triangulated);
- applies <unit meter=...> (WAM-V is in centimetres);
- applies <up_axis> Y_UP -> Z_UP as (x, y, z) -> (x, -z, y) (DTMB);
- applies every node's <matrix> (FREMM has two nodes).
load(path) -> list of (node name, (N, 3, 3) triangles).
"""
import xml.etree.ElementTree as ET

import numpy as np

NS = {"c": "http://www.collada.org/2005/11/COLLADASchema"}


def _faces(prim, P, vin, stride):
    idx = np.array(prim.find("c:p", NS).text.split(), int).reshape(-1, stride)[:, int(vin.get("offset"))]
    tag = prim.tag.split("}")[1]
    if tag == "triangles":
        return P[idx.reshape(-1, 3)]
    if tag == "polylist":
        counts = np.array(prim.find("c:vcount", NS).text.split(), int)
    else:  # polygons: one <p> per polygon
        polys = [np.array(p.text.split(), int).reshape(-1, stride)[:, int(vin.get("offset"))]
                 for p in prim.findall("c:p", NS)]
        counts = np.array([len(p) for p in polys]); idx = np.concatenate(polys)
    tris, k = [], 0
    for n in counts:
        v = idx[k:k + n]; k += n
        for j in range(1, n - 1):
            tris.append((v[0], v[j], v[j + 1]))
    return P[np.array(tris)] if tris else np.zeros((0, 3, 3))


def load(path):
    r = ET.parse(path).getroot()
    u = r.find(".//c:asset/c:unit", NS)
    scale = float(u.get("meter")) if u is not None else 1.0
    ua = r.find(".//c:asset/c:up_axis", NS)
    yup = ua is not None and ua.text.strip() == "Y_UP"
    geo = {}
    for g in r.iterfind(".//c:library_geometries/c:geometry", NS):
        m = g.find("c:mesh", NS)
        if m is None:
            continue
        src = {}
        for s in m.iterfind("c:source", NS):
            fa = s.find("c:float_array", NS)
            if fa is not None and fa.text:
                acc = s.find(".//c:accessor", NS)
                st = int(acc.get("stride", 3)) if acc is not None else 3
                src["#" + s.get("id")] = np.array(fa.text.split(), float).reshape(-1, st)[:, :3]
        vert = {"#" + v.get("id"): src[v.find("c:input[@semantic='POSITION']", NS).get("source")]
                for v in m.iterfind("c:vertices", NS)}
        tris = []
        for prim in list(m):
            if prim.tag.split("}")[1] not in ("triangles", "polylist", "polygons"):
                continue
            ins = prim.findall("c:input", NS)
            stride = max(int(i.get("offset")) for i in ins) + 1
            vin = [i for i in ins if i.get("semantic") == "VERTEX"][0]
            tris.append(_faces(prim, vert[vin.get("source")], vin, stride))
        geo["#" + g.get("id")] = np.concatenate(tris) if tris else np.zeros((0, 3, 3))
    out = []

    def walk(node, M):
        mt = node.find("c:matrix", NS)
        if mt is not None:
            M = M @ np.array(mt.text.split(), float).reshape(4, 4)
        for ig in node.findall("c:instance_geometry", NS):
            T = geo[ig.get("url")]
            H = np.c_[T.reshape(-1, 3), np.ones(len(T) * 3)] @ M.T
            P = H[:, :3] * scale
            if yup:
                P = np.c_[P[:, 0], -P[:, 2], P[:, 1]]
            out.append((node.get("name"), P.reshape(-1, 3, 3)))
        for ch in node.findall("c:node", NS):
            walk(ch, M)

    for n in r.find(".//c:library_visual_scenes/c:visual_scene", NS).findall("c:node", NS):
        walk(n, np.eye(4))
    return out
