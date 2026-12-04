"""
SBR + PO monostatic RCS of a triangle mesh (perfect metal), any size.

Same physics as ../sbr_corner_check/sbr_corner.py:
  rays = parallel tubes from the radar, mirror bounces (PEC: E' = 2(n.E)n - E),
  at every hit the tube's surface patch radiates back with J = 2 n x H.
Upgrade: each tube's patch is integrated exactly (parallelogram footprint,
linear phase across it -> sinc factors), so tubes can be much wider than
lambda/10. Ray-mesh hits from embree (trimesh); hit points recomputed in
float64 for phase accuracy. A hit after a bounce only counts if its path
back to the radar is clear (occlusion test).
Optional sea: a flat metal plane at z = sea_z. Its own backscatter is not
counted (that is clutter); sea hits count only after the ray has hit the ship,
so hull -> sea -> radar and sea -> hull -> radar paths are included.

    sigma = 4 pi | k/(2 pi) * sum_hits p.[n x (d x E)] e^{jk r.x} |e1 x e2| F |^2
    F = sinc(g.e1 / 2) sinc(g.e2 / 2),  g = k (r - d)   (sinc(x) = sin x / x)
"""
import math

import numpy as np
import trimesh

C = 299792458.0


def direction(az, el):
    az, el = math.radians(az), math.radians(el)
    return np.array([math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el)])


def h_pol(az):
    """Horizontal polarisation (phi-hat)."""
    return np.array([-math.sin(math.radians(az)), math.cos(math.radians(az)), 0.0])


class Target:
    """A triangle mesh ready for ray tracing, optionally on a flat metal sea at z = sea_z."""

    def __init__(self, tris, sea_z=None, min_el=0.4):
        tris = np.asarray(tris, float)
        ship = tris.reshape(-1, 3)
        self.size = float(np.linalg.norm(ship.max(0) - ship.min(0)))
        self.sea_z = sea_z
        self.grid_pts = ship                        # what the ray grid must cover
        is_sea = np.zeros(len(tris), bool)
        if sea_z is not None:
            # Sea big enough for rays that reach the top of the ship via the sea at min_el.
            self.zspan = float(ship[:, 2].max() - sea_z)
            half = self.zspan / math.tan(math.radians(min_el)) + 2 * self.size
            cx, cy = ship[:, 0].mean(), ship[:, 1].mean()
            P = np.array([[cx - half, cy - half, sea_z], [cx + half, cy - half, sea_z],
                          [cx + half, cy + half, sea_z], [cx - half, cy + half, sea_z]])
            tris = np.concatenate([tris, P[[[0, 1, 2], [0, 2, 3]]]])
            is_sea = np.r_[is_sea, True, True]
            self.sea_half, self.min_el = half, min_el
            mirrored = ship.copy()
            mirrored[:, 2] = 2 * sea_z - mirrored[:, 2]
            self.grid_pts = np.vstack([ship, mirrored])  # ship + its mirror image in the sea
        self.is_sea = is_sea
        verts = tris.reshape(-1, 3)
        faces = np.arange(len(verts)).reshape(-1, 3)
        self.mesh = trimesh.Trimesh(verts, faces, process=False)
        self.ray = trimesh.ray.ray_pyembree.RayMeshIntersector(self.mesh)
        self.v0 = tris[:, 0]
        n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
        self.n = n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)

    @classmethod
    def from_stl(cls, path, sea_z=None):
        m = trimesh.load(path, force="mesh", process=False)
        return cls(m.vertices[m.faces], sea_z=sea_z)

    def hit(self, o, d, o_true=None):
        """Nearest hit from query origins o: (ray index, triangle index, t from o_true)."""
        tri, ray = self.ray.intersects_id(o, d, multiple_hits=False, return_locations=False)
        tri, ray = np.asarray(tri), np.asarray(ray)
        o_true = o if o_true is None else o_true
        n = self.n[tri]
        t = np.einsum("ij,ij->i", n, self.v0[tri] - o_true[ray]) / np.einsum("ij,ij->i", n, d[ray])
        return ray, tri, t


def sbr(target, az, el, f, spacing, max_bounce=6, footprint=True, chunk=2_000_000, occlusion=True):
    """Monostatic HH RCS [m^2]: (sigma_sbr, sigma_first_hit_po, rays hitting per bounce)."""
    k = 2 * math.pi * f / C
    r = direction(az, el)
    pol = h_pol(az)
    u, v = pol, np.cross(r, pol)
    a, b = target.grid_pts @ u, target.grid_pts @ v
    ga = np.arange(a.min() + spacing / 2, a.max(), spacing)
    gb = np.arange(b.min() + spacing / 2, b.max(), spacing)
    z0 = (target.grid_pts @ r).max() + 0.01 * target.size
    if target.sea_z is not None:
        if el < target.min_el:
            raise ValueError(f"el {el} below the sea's design minimum {target.min_el}")
        z0 += target.zspan / math.sin(math.radians(el))  # start before the sea hits in front
    eps = 1e-6 * target.size
    nudge = 1e-5 * target.size + 1e-6  # off-surface restart for bounced rays [m]
    total = first = 0j
    counts = np.zeros(max_bounce, int)
    A, B = np.meshgrid(ga, gb)
    A, B = A.ravel(), B.ravel()
    for c0 in range(0, len(A), chunk):
        a_, b_ = A[c0:c0 + chunk], B[c0:c0 + chunk]
        o = a_[:, None] * u + b_[:, None] * v + z0 * r
        d = np.tile(-r, (len(o), 1))
        s = o @ -r
        e = np.tile(pol.astype(complex), (len(o), 1))
        tu = np.tile(u * spacing, (len(o), 1))
        tv = np.tile(v * spacing, (len(o), 1))
        touched = np.zeros(len(o), bool)              # ray has hit the ship
        oq = o                                        # query origin (nudged off the surface)
        nprev = None
        for bounce in range(max_bounce):
            ray, tri, t = target.hit(oq, d, o)
            for step in (10, 100):                    # float32 BVH: re-query rays that self-hit
                bad = t <= 0
                if nprev is None or not bad.any():
                    break
                rb = ray[bad]
                oq2 = o[rb] + step * nudge * nprev[rb]
                r2, tri2, t2 = target.hit(oq2, d[rb], o[rb])
                keep = np.ones(len(ray), bool)
                keep[np.nonzero(bad)[0]] = False
                ray, tri, t = np.r_[ray[keep], rb[r2]], np.r_[tri[keep], tri2], np.r_[t[keep], t2]
            ok = t > 0
            ray, tri, t = ray[ok], tri[ok], t[ok]
            counts[bounce] += len(ray)
            if len(ray) == 0:
                break
            o, d, e, s, tu, tv, touched = o[ray], d[ray], e[ray], s[ray], tu[ray], tv[ray], touched[ray]
            x = o + t[:, None] * d
            s = s + t
            n = target.n[tri]
            nd = np.einsum("ij,ij->i", n, d)
            n = np.where((nd > 0)[:, None], -n, n)
            nd = -np.abs(nd)
            E = e * np.exp(-1j * k * s)[:, None]
            cur = np.cross(n, np.cross(d, E))
            e1 = tu - (np.einsum("ij,ij->i", n, tu) / nd)[:, None] * d
            e2 = tv - (np.einsum("ij,ij->i", n, tv) / nd)[:, None] * d
            area = np.linalg.norm(np.cross(e1, e2), axis=1)
            if footprint:
                g = k * (r - d)
                F = np.sinc(np.einsum("ij,ij->i", g, e1) / (2 * math.pi)) * \
                    np.sinc(np.einsum("ij,ij->i", g, e2) / (2 * math.pi))
            else:
                F = 1.0
            if occlusion and bounce > 0:  # patch must see the radar (first hits always do)
                facing = (n @ r) > 0                  # lit side faces the radar
                blocked = target.ray.intersects_any(x + nudge * n, np.tile(r, (len(x), 1)))
                F = F * (facing & ~blocked)
            sea = target.is_sea[tri]
            F = F * (~sea | touched)       # sea counts only after the ray has hit the ship
            touched = touched | ~sea
            part = np.sum((cur @ pol) * np.exp(1j * k * (x @ r)) * area * F)
            total += part
            if bounce == 0:
                first += part
            mirror = lambda w: w - 2 * np.einsum("ij,ij->i", w, n)[:, None] * n
            e = 2 * np.einsum("ij,ij->i", n, e)[:, None] * n - e
            d, tu, tv = mirror(d), mirror(tu), mirror(tv)
            o = x                                     # phase measured from the true hit point
            nprev = n                                 # faces the outgoing side
            oq = x + nudge * n
    sig = lambda zz: 4 * math.pi * abs(k / (2 * math.pi) * zz) ** 2
    return sig(total), sig(first), counts
