# Canonical shapes: simulator RCS vs exact physics (2026-11-03)

No recordings involved. Five metal shapes with known radar cross-section
(RCS) at 76.5 GHz, each 300 m away, radar level with its centre, turned
through every aspect psi (0 = the shape's front at the radar).

## How it was made

1. Meshes: `assets/models/shapes/*.stl`. Sphere r 0.25 m, disc r 0.25 m,
   cylinder r 0.1 m x 0.5 m (upright, so always seen side-on), 90 deg
   dihedral with 0.5 m square plates, square trihedral with 0.5 m edges.
2. Exact RCS:
   - sphere, disc, cylinder: MATLAB R2026a Radar Toolbox `rcssphere`,
     `rcsdisc`, `rcscylinder` (`matlab_reference.m` -> `matlab_reference.csv`).
     They agree with the textbook formulas (pi a^2, 4 pi A^2/lambda^2,
     2 pi a L^2/lambda) to 0.1 %.
   - dihedral: geometric optics 16 pi a^2 b^2/lambda^2 sin^2(45 - |psi|).
   - square trihedral: 12 pi a^4/lambda^2 on axis.
3. Simulator RCS: `aspect_tool/build/canonical_rcs` (src library). It
   uses the energy over one rotation, divided by that of a 1 m^2 point
   target hit by the same rays. Configs are in `configs/`; results are
   in `sim/`.
4. Analysis and charts: `python3 tools/canonical.py` produces
   `results.json`, `rcs_vs_aspect.png` and `rcs_error.png`.

## Result (dBsm; exact first)

| Shape | Exact | SURF today | SURF + multipath | Constant RCS (V0) | Best single SURF |
|---|---|---|---|---|---|
| Sphere (every aspect) | -7.1 | -16.3 | -16.3 | -30.5 | +23.6 |
| Disc, face-on | 45.0 | -6.6 | -6.6 | -30.5 | 37.1 |
| Disc, mean over aspects | 16.6 | -14.2 | -14.2 | -32.3 | 22.2 |
| Cylinder, side-on | 16.0 | -21.3 | -21.3 | -33.9 | 11.7 |
| Dihedral, on axis | 50.1 | -16.8 | -4.3 | -27.5 | 39.1 |
| Trihedral, on axis | 51.9 | -16.2 | -4.4 | -26.9 | 38.8 |

**Best single SURF:** n 2048, A 0.006, R_eff 24,000. The RMS error is still
**15 dB**: the plates and corners stay about 10 dB too faint while the
sphere becomes 30 dB too bright.

## What it means

- **SURF's brightness is capped at roughly each surface's own area.**
  This holds whatever its settings: SURF adds up ray powers, each
  ray's share proportional to the area it covers.
- **A flat metal surface facing the radar returns far more than its
  area.** It returns 4 pi A^2 / lambda^2, which is its area times
  4 pi A / lambda^2. At 3.9 mm wavelength, a 0.2 m^2 disc returns
  about 160,000 times its area. Corner reflectors do the same from many
  directions.
- **No single SURF setting can serve a curved shape and a flat or
  cornered one at once.** A sphere returns its area (pi a^2), and the
  gap between "area" and "4 pi A^2 / lambda^2" grows with the size of
  the flat face. This is a limit of the formula, not of its numbers.
- **This explains, at least in part, why sim ships are 20-30 dB too
  faint.** Real hulls, wheelhouses and railings are full of flat panels
  and corners.
- **Multipath does what it should:** corners gain 12 dB (dihedral) and
  12 dB (trihedral). It still starts from SURF's area-limited level.
- **Constant RCS (V0) is not a physical model for single objects.** It
  gives every ray a fixed share of 10 m^2.

## Options (not built)

1. **A physical-optics term for flat facets:** each large flat facet
   returns 4 pi A^2 / lambda^2 times its angular pattern. This needs the
   meshes' flat panels identified.
2. **Aspect RCS with tables from MATLAB physical optics on the vessel
   meshes** (test 2) instead of from SURF.
3. **Keep SURF for shape and spread, but set its level per vessel from
   1 or 2.**

## Limits

- The exact values are for ideal smooth metal (perfect conductors). Real
  painted or dented surfaces return less.
- The dihedral and trihedral formulas are geometric optics (peak values;
  the dihedral pattern is approximate).
- The single-plate "flashes" of the dihedral at 45 and 135 deg are not
  shown as exact.
- Only one size of each shape was tested. The flat/curved gap grows with
  size and frequency.
