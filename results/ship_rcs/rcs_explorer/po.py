"""Coherent physical optics (PO), monostatic, perfect metal, single bounce, per triangle
(closed-form triangle integral). Same physics as MATLAB rcs(...,Solver="PO") in the far field.
    sigma = 4 pi / lam^2 * | sum_i lit_i (n_i . d) 2 A_i F_i exp(j 2k d . r0_i) |^2
"""
import numpy as np

C0 = 299792458.0


def tri_F(a, b, eps=1e-4):
    """F = int_0^1 int_0^(1-u) exp(j(a u + b v)) dv du, vectorised, with the limits for
    a ~ 0, b ~ 0, a ~ b (error O(eps))."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    out = np.empty(a.shape, complex)
    za, zb, zab = np.abs(a) < eps, np.abs(b) < eps, np.abs(a - b) < eps

    def g1(x):   # int_0^1 (1-u) e^{jxu} du = (e^s - 1 - s)/s^2, s = jx  (-> 1/2)
        s = 1j * x; o = np.full(x.shape, 0.5 + 0j); m = np.abs(x) >= eps
        o[m] = (np.exp(s[m]) - 1 - s[m]) / s[m]**2; return o

    def g2(x):   # int_0^1 t e^{jxt} dt = (e^s (s-1) + 1)/s^2  (-> 1/2)
        s = 1j * x; o = np.full(x.shape, 0.5 + 0j); m = np.abs(x) >= eps
        o[m] = (np.exp(s[m]) * (s[m] - 1) + 1) / s[m]**2; return o

    m = zb; out[m] = g1(a[m])
    m = za & ~zb; out[m] = g1(b[m])
    m = zab & ~za & ~zb; out[m] = g2(a[m])
    m = ~(za | zb | zab)
    aa, bb = a[m] + 0j, b[m] + 0j
    ea, eb = np.exp(1j * aa), np.exp(1j * bb)
    out[m] = ((ea - eb) / (1j * (aa - bb)) - (ea - 1) / (1j * aa)) / (1j * bb)
    return out


def contributions(tri, d, f, lit):
    """Complex PO amplitude of each triangle for unit direction d (towards the radar)."""
    k = 2 * np.pi * f / C0
    r0, e1, e2 = tri[:, 0], tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]
    nA = 0.5 * np.cross(e1, e2)                      # area * normal (winding)
    A = np.linalg.norm(nA, axis=1)
    cosn = (nA @ d) / np.maximum(A, 1e-30)
    F = tri_F(2 * k * (e1 @ d), 2 * k * (e2 @ d))
    c = np.abs(cosn) * 2 * A * F * np.exp(2j * k * (r0 @ d))
    return np.where(lit, c, 0)


def sigma(c, f):
    lam = C0 / f
    return 4 * np.pi / lam**2 * np.abs(c.sum(-1))**2
