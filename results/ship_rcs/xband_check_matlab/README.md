# X-band ship RCS ballpark check with MATLAB (2026-11-11)

**Question:** does MATLAB's own radar cross-section (RCS) solver, run on
LOTUSim ship meshes, give medians in the same range as published values for
real ships? And does it agree with the earlier Python physical-optics run in
`../xband_ship_check_2026-11/`?

**Scope:** offline, in the lab only. Nothing in `src/` was changed, and
LOTUSim/Gazebo was not run.

Every number is labelled by where it comes from:
- **[MATLAB]:** computed by MATLAB.
- **[textbook]:** an exact formula.
- **[published]:** a literature value.
- **[Python]:** the earlier Python run.
- **[assumed]:** a guess we chose.

## Tools (Step 0)

- **MATLAB R2026a** Update 5 (26.1.0.3346908), Linux. The full list from
  `ver` is in `step0_tools.log`.
- **Toolboxes used:**
  - Antenna Toolbox: `platform`, `rcs`, `mesh`
  - Radar Toolbox
  - Parallel Computing Toolbox: GPU
- **GPU:** NVIDIA RTX 3070 Laptop (8 GB). It was used: `UseGPU="auto"`, and
  the solver called `em.EmStructures.findLitRegionsOnGpu`.
- **Function files:**
  - `rcs`: `which rcs -all` finds nothing, because it is a class method, not
    a standalone function. It lives in
    `toolbox/antenna/antenna/+em/@FieldAnalysisWithWave/rcs.m`, which is
    readable. The PO solver it calls (`posolver`, inside
    `FieldAnalysisWithWave.p`) and `rcspatternparser.p` are **compiled (.p)**.
  - `rcsdisc`: `toolbox/radar/radar/rcsdisc.m`, readable.
  - `platform`: `toolbox/antenna/antenna/platform.m`, readable.

### What the documentation says

**`rcs` help text** (from `rcs.m`; the online reference page returned 404):
- Solvers: "'PO' (Physical Optics) or 'MoM' (Method of Moments) or 'FMM'
  (Fast Multipole Method)".
- Polarization: "HH| VV| VH| HV |HTotal |VTotal. HH implies that an
  H-polarized field is transmitted and received."
- UseGPU: "off" (the default), "on", or "auto" ("Use the local GPU if
  available; otherwise the local CPU").
- Scale: "linear | log".

**`platform`** ([online page](https://www.mathworks.com/help/antenna/ref/platform.html)):
- "You can import platform geometry from STL, STEP, and IGES files".
- "When you specify a geometry file, the platform is treated as metal."
- "By default, the platform mesh is regenerated to meet solver sizing
  requirements. Set the UseFileAsMesh property to true to preserve the
  supplied mesh exactly."

**The PO solver** ([Physical Optics Solver page](https://www.mathworks.com/help/antenna/ug/physical-optics-solver.html)):
- Shadowing is included: "perform a segment-triangle intersection test to
  rigorously determine the value of δ".
- Multiple bounces are not: "The classic physical optics (PO) formulation
  does not support multiple reflections from a physical structure
  illuminated by a plane wave."

**Mesh size for PO:** neither the help text nor the pages we could open give
a rule (no "λ/10" or similar). The automatic mesher (`platform.m`,
`calculateMeshParams`) sizes triangles from the object's size, not from the
wavelength:
- objects over 100 λ get an edge of 1 % of the largest dimension;
- for the 142 m FREMM that is 1.4 m, which is about 45 λ.

So we chose the edge length ourselves, using the plate test below.

## Plate validation (Step 1): passed

`step1_plate.m`:
- **Object:** a 0.5 m × 0.5 m metal plate, normal along +x.
- **Call:** `rcs(p, 9.41e9, az, 0, Solver="PO", Polarization="HH", Scale="linear", UseGPU="auto")`
  for az from 0 to 30° in 0.05° steps.
- **Reference:** the exact formula σ = 4πa⁴/λ² cos²(az) sinc²(k a sin(az)/π)
  **[textbook]**. The peak is 773.8 m², or 28.89 dBsm.

Error is MATLAB minus exact, at the peak of each lobe **[MATLAB]**:

| `mesh(p, MaxEdgeLength=…)` | Triangles | Runtime | Peak | Sidelobe 1 | Sidelobe 2 | Sidelobe 3 |
|---|---|---|---|---|---|---|
| λ = 3.19 cm | 566 | 11.8 s* | −0.32 dB | −0.24 dB | −0.06 dB | +0.37 dB |
| λ/2 | 2,212 | 6.4 s | −0.16 | −0.15 | −0.09 | −0.00 |
| λ/5 | 14,040 | 9.8 s | −0.06 | −0.07 | −0.06 | −0.04 |
| λ/10 | 56,440 | 23.0 s | −0.03 | −0.03 | −0.03 | −0.02 |

\* The first call includes GPU start-up.

- **The coarsest edge within 0.5 dB at the peak and the first sidelobes is
  λ = 3.19 cm.** This is used for ship 1.
- **Rough mesh** for the big ships (`diag/diag7.m`):
  - MaxEdgeLength 2λ (MinEdgeLength λ/2): 140 triangles, peak −0.65 dB,
    sidelobe 1 −0.25 dB.
  - 4λ: peak −1.50 dB, sidelobe 1 +3.41 dB. It also gave NaN on the
    commando, so it was not used.

## Ship meshes (Step 2)

`export_stl.py`:
- reads the .dae files with `../xband_ship_check_2026-11/rawdae.py`, which
  applies every node's transform (FREMM has two nodes);
- turns FREMM with (x, y, z) → (y, −x, z) so its length lies along x;
- keeps only the triangles whose centre is above z = 0 (the waterline);
- works in metres, with x = length and z = up.

This is the same preparation as the Python run.

| STL | Scale | Triangles | Extent x × y × z [m] | Surface area [m²] |
|---|---|---|---|---|
| ship1_commando_8m | 1 | 24,470 | 7.98 × 3.10 × 3.67 | 109.5 |
| ship2_commando_45m | 45/7.98 | 24,470 | 45.0 × 17.5 × 20.7 | 3,481 |
| ship3_fremm_103m | 103/142.3 | 19,086 | 103.0 × 17.6 × 30.4 | 3,891 |
| ship4_fremm_142m | 1 | 19,086 | 142.3 × 24.4 × 42.1 | 7,427 |

The commando is 7.98 m long with z from 0 to 3.66 m, and FREMM is 142.3 m
long, as expected.

## Problems found, and their fixes (Step 3)

1. **NaN from the default remesh.** `mesh(p, MaxEdgeLength=λ)` on the
   commando gave NaN at every angle, on both CPU and GPU.
   - Bisection (`diag/diag4.m`) traced it to a cluster of 138 triangles
     about 1 mm in size that the remesher made around one small feature
     near (−0.65, 0, 3.17) m.
   - The commando's original triangles, and a remeshed closed box, both
     work.
   - **Fix:** `mesh(p, MaxEdgeLength=edge, MinEdgeLength=edge/4)`.
2. **Fixed meshes are not reliable for absolute values.**
   - With `UseFileAsMesh=true` (`diag/diag5.m`, `diag6.m`, `step1b_plate.m`):
     - a 2-triangle plate came out 9.5 dB low;
     - plates split by our own `subdivide.py` came out 3.0 dB low at any
       triangle size;
     - a grid plate came out −3.0 dB on one face and −0.2 dB on the other.
   - MATLAB's own remesh of the same plates was within 0.3 dB.
   - The reason is inside the compiled solver and was not found.
   - **So every ship run uses MATLAB's remesher, not a fixed mesh.**
   - `subdivide.py` is kept only as a record.
3. **The remesher's MaxEdgeLength is a target, not a hard limit.** On the
   commando at λ, about 64k triangles had edges longer than λ, up to 1.8 λ.
   The plate validation used the same mesher, so the validated accuracy
   already includes this.

### Feasibility

| Ship | Mesh | Triangles | Time per 360 angles | Decision |
|---|---|---|---|---|
| 1 commando 8 m | λ | 411,606 [MATLAB] | about 90 s | Run at full spec (0.1° steps) |
| 2–4 | λ | about 13M–28M (estimated by area) | — | Too big: see the rough runs |

RESULTS_PENDING

## Limits

- **Perfect metal**, with no paint or other materials.
- **Single bounce only.** PO ignores corner and multiple bounces, so deck
  and superstructure corners are missing, and real ships will be brighter.
- **No sea surface**, so no multipath off the water.
- **The ship types only roughly match the references.** The commando is not
  a fishing boat, the scaled commando is not a coaster, and FREMM is a
  modern stealth-shaped frigate while the table describes 1970s frigates.
- **The references are second-hand:**
  - the Williams et al. 1978 table, quoted in the EMCoS application note
    "RCS Calculation for Ships", frequency not stated;
  - the Skolnik/Knott formula, from the *Radar Handbook* ch. 11.
  - Neither original has been checked here.
- **The FREMM full-load displacement of 6.7 kt is [assumed].**
- **Ships 2–4 used a rough mesh** (2λ, 0.65 dB low on the plate) and 1°
  angle steps. Their medians carry roughly a dB more uncertainty than
  ship 1's.
