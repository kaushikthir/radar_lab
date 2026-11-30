"""Monostatic physical-optics (PO) RCS of a triangle mesh, perfect metal.

sigma = 4*pi/lambda^2 * | sum_lit (n.r) * Integral_T exp(j*2k r.x) dA |^2

The triangle integral is exact for any triangle size (divided-difference /
Hermite-Genocchi form), so big flat panels need no fine mesh. Single bounce
only. Facets are two-sided (game meshes have unreliable normals); a facet is
lit if a ray from its centroid towards the radar hits nothing else.
"""
import numpy as np
import scipy.linalg
import trimesh

C = 299792458.0


def _dd2(x0, x1, x2):
    """exp divided difference exp[x0,x1,x2] (complex arrays)."""
    out = np.empty_like(x0)
    d01, d12, d02 = x1 - x0, x2 - x1, x2 - x0
    tol = 1e-4
    good = (np.abs(d01) > tol) & (np.abs(d12) > tol) & (np.abs(d02) > tol)
    e0, e1, e2 = np.exp(x0[good]), np.exp(x1[good]), np.exp(x2[good])
    a = (e1 - e0) / d01[good]
    b = (e2 - e1) / d12[good]
    out[good] = (b - a) / d02[good]
    bad = ~good
    if bad.any():  # near-coincident nodes: exact via 3x3 matrix exponential
        n = bad.sum()
        M = np.zeros((n, 3, 3), complex)
        M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = x0[bad], x1[bad], x2[bad]
        M[:, 0, 1] = M[:, 1, 2] = 1.0
        out[bad] = scipy.linalg.expm(M)[:, 0, 2]
    return out


class PO:
    def __init__(self, tris):
        self.T = np.asarray(tris, float)
        v0, v1, v2 = self.T[:, 0], self.T[:, 1], self.T[:, 2]
        cr = np.cross(v1 - v0, v2 - v0)
        self.area = 0.5 * np.linalg.norm(cr, axis=1)
        keep = self.area > 1e-12
        self.T, self.area, cr = self.T[keep], self.area[keep], cr[keep]
        self.n = cr / (2 * self.area[:, None])
        self.cent = self.T.mean(axis=1)
        mesh = trimesh.Trimesh(self.T.reshape(-1, 3), np.arange(len(self.T) * 3).reshape(-1, 3), process=False)
        self.ray = trimesh.ray.ray_pyembree.RayMeshIntersector(mesh)
        self.size = np.ptp(self.T.reshape(-1, 3), axis=0).max()

    def lit(self, r):
        cosang = self.n @ r
        cand = np.abs(cosang) > 1e-6
        idx = np.nonzero(cand)[0]
        eps = 1e-4 * self.size
        origins = self.cent[idx] + r * eps
        hit = self.ray.intersects_any(origins, np.broadcast_to(r, origins.shape))
        mask = np.zeros(len(self.T), bool)
        mask[idx[~hit]] = True
        return mask, np.abs(cosang)

    def rcs(self, freq, r, mask=None):
        """r: unit vector from target towards radar. Returns sigma in m^2."""
        lam = C / freq
        k = 2 * np.pi / lam
        if mask is None:
            mask, cosang = self.lit(r)
        else:
            cosang = np.abs(self.n @ r)
        T = self.T[mask]
        q = 2j * k * (T @ r)  # (N,3) phases at vertices
        I = 2 * self.area[mask] * _dd2(q[:, 0], q[:, 1], q[:, 2])
        s = np.sum(cosang[mask] * I)
        return 4 * np.pi / lam**2 * np.abs(s) ** 2


def direction(az_deg, el_deg):
    """Unit vector towards the radar; az about +z, el above horizontal."""
    a, e = np.radians(az_deg), np.radians(el_deg)
    return np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
