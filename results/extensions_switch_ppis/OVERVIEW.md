# Radar work, November 2026: overview

Everything done on 2026-11-03, in order, with the conclusion of each step.
Details are in the linked READMEs. Nothing was run in Gazebo.

Labels used for numbers: **measured** (from a sim run or a recording),
**computed** (from a published formula), **estimated / assumed** (a guess or a fit).

## 1. Extensions built in src (branch `radar-extensions`)

Repo: `~/lotusim_ws/src/LOTUSim`, branch `radar-extensions`. `main` is untouched.

| Extension | Switch in `radar.json` | Commit |
|---|---|---|
| Weather: rain, fog, gas loss (ITU-R P.838 / P.840 / P.676) | `weather.enabled` | 8ced08d |
| Doppler range shift (moving targets appear shifted in range) | `doppler.enabled` | 3ff1193 |
| Aspect RCS (one RCS per vessel, from a table of RCS vs viewing angle) | `scattering_model: "aspect_rcs"` | 45cd8b3, c475e17 |
| Multipath (mirror bounces between objects and off the sea) | `multipath.enabled` | dc21e56 |

- **Every switch is off by default, and with all of them off the output is
  bit-identical to before.** A regression test hashes every range bin for 6
  configs.
- Unit tests: 49 before, **71 after, all pass**.
- Details: [extensions_2026-11/README.md](extensions_2026-11/README.md), and the
  `CONFIG_NOTES` and README in the src package.

## 2. Lab synced with src

- `radar_lab/fmcw_radar/` now mirrors the src library. The old copy is backed
  up in `radar_lab/backups/2026-11-03_before_src_sync/`.
- The 17 lab configs were converted from `surface_gamma` to the equivalent
  SURF settings. **Old and new lab builds give identical output** (checked on
  6 configs × 4 targets).

## 3. PPI pictures: one switch at a time

Script: `tools/extensions_ppi.py`. Pictures: [extensions_2026-11/ppi/](extensions_2026-11/ppi/)
(`ppi_grid.png`, `closeups.png`, `targets.csv`). Lab bench, radar 2 m above a
flat sea, six targets, one rotation.

Change in peak power against "all off" (**measured**, dB):

| Setting | Commando away 10 m/s, 300 m | Commando broadside, 150 m | Commando bow-on, 600 m | Box ship, 450 m | Corner reflector, 200 m | Tower, 850 m |
|---|---|---|---|---|---|---|
| Rain 20 mm/h | −6.0 | −3.0 | −12.0 | −9.0 | −4.0 | −17.0 |
| Doppler | −0.4 (and 1.01 m farther) | 0 | 0 | 0 | 0 | 0 |
| Aspect RCS (commando table, others 100 m² placeholder) | −2.4 | −1.1 | −1.6 | +18.7 | +37.9 | +3.4 |
| Multipath, sea waves 0.1 m RMS | +0.4 | 0 | +1.5 | +0.1 | +13.1 | +0.2 |
| Multipath, flat calm sea | +4.9 | +6.0 | +6.0 | +5.4 | +17.6 | +3.0 |

**Conclusion:**
- Rain and aspect RCS change the picture clearly.
- The Doppler shift is real (1 m, as computed) but too small to see at PPI scale.
- Multipath on a rough sea only matters for corners. A calm sea brightens
  everything by 3–6 dB.

## 4. Accuracy scorecard against the real MAS10 recordings

Script: `tools/evaluate.py`. Details and the full table:
[accuracy_2026-11/summary.md](accuracy_2026-11/summary.md). Charts:
`scorecard.png`, `tower_brightness_vs_range.png`, `fog_ship.png`, `runtime.png`.

The comparison uses Navtech's example recordings: the Rampion windfarm towers
and the support ship in the fog recording. There is no "M1" yet; in the lit
review that is our own dataset, which doesn't exist.

| Result (measured) | Value |
|---|---|
| Tower RMS error, constant RCS + MAS10 antenna → + SURF | 29.3 → **12.4 dB** |
| Best combination for the towers: SURF + calm-sea multipath | **9.0 dB** RMS |
| Ship peak, real vs best sim | 36.2 vs 13.0 dB above background: **≥ 23 dB too faint in every combination** |
| Coherent (phase) summing | about **6× slower** (4.8 s vs 0.75 s per rotation) |
| Weather in clear air | negligible |

### Blind spots of this comparison (why it can't prove accuracy)

**Targets:**
- **Tower shape and reflectivity are unknown.** The sim tower is two plain
  cylinders (5 m wide to 20 m, then 4 m wide to 84 m), with "typical" sizes
  rather than Rampion's real ones.
- **The sim tower has no nacelle, blades, platforms, ladders or railings.**
  At 77 GHz these small metal corners are probably the brightest parts.
- **At long range the beam reaches the nacelle and blades** (−3 dB edge about
  130 m up at 900 m), which the sim tower lacks. That alone could explain the
  real towers' slow fade with range, which would make "calm-sea multipath fixes
  the slope" a coincidence.
- **The fog ship is a stand-in:** the commando scaled 3.5× to 28 m. Its viewing
  angle comes from AIS, which is good only to a few degrees.

**Radar and conditions:**
- **Every absolute level rests on one estimate:** the noise power 5.2e-19 W,
  fitted to Navtech's SNR figures, not measured.
- **Mount heights (about 4 m and 1.5 m), sea state and fog loss are
  estimated or unknown.** The calm-sea result depends entirely on the wave
  height chosen.
- **Own-boat pitch and roll are ignored.**

**Method:**
- **The range-spread (PSF) and azimuth checks are partly circular:** the PSF
  was fitted to these same towers.
- **Real and sim are processed differently:** the real values are medians over
  many rotations and 5 towers; the sim is one rotation of one ideal tower.
- **Near range (< 45 m) is excluded.**
- **The sample is small:** 5 towers and 1 ship.
- **No agreed pass/fail thresholds** (objective E1).

**Still safe:**
- clear-air weather is negligible;
- the PSF doesn't change total power;
- coherent summing is about 6× slower;
- the MAS10 antenna gives a realistic azimuth shape.

**Probably true, size uncertain:** ships are much too faint.

**Not trustworthy yet:**
- SURF vs aspect RCS;
- whether multipath explains the tower slope;
- any absolute level.

## 5. Sim-only test 1: canonical shapes vs exact physics

This test was run to get a ground truth without the unknown towers. Script:
`tools/canonical.py`. Details: [canonical_2026-11/README.md](canonical_2026-11/README.md).
Charts: `rcs_vs_aspect.png`, `rcs_error.png`.

- **Five ideal metal shapes at 300 m, turned through 0–180°:** a sphere, a
  disc, a cylinder, a dihedral and a trihedral.
- **Exact values:**
  - sphere, disc and cylinder: MATLAB R2026a Radar Toolbox (`rcssphere`,
    `rcsdisc`, `rcscylinder`), which agrees with the textbook formulas to 0.1 %;
  - the two corners: geometric-optics formulas.

RCS in dBsm (dB relative to 1 m²). Exact values are **computed**; the
simulator values are **measured**:

| Shape | Exact | SURF today | SURF + multipath | Gap |
|---|---|---|---|---|
| Sphere r 0.25 m | −7.1 | −16.3 | −16.3 | 9 dB too faint |
| Disc r 0.25 m, face-on | 45.0 | −6.6 | −6.6 | 52 dB |
| Cylinder 0.1 × 0.5 m, side-on | 16.0 | −21.3 | −21.3 | 37 dB |
| Dihedral, 0.5 m plates, on axis | 50.1 | −16.8 | −4.3 | 54–67 dB |
| Square trihedral, 0.5 m edge, on axis | 51.9 | −16.2 | −4.4 | 56–68 dB |

- **The best single SURF setting** (n 2048, A 0.006, R_eff 24,000; fitted) is
  **still 15 dB RMS off**. Retuning SURF can't fix this.

**Conclusion:**
- **SURF's brightness is limited to roughly each surface's area.** It adds
  ray powers, so σ grows with area.
- **A flat metal face returns 4πA²/λ²**, which grows with area squared. At
  λ = 3.9 mm that is up to 10⁵–10⁶ times more.
- **Round objects are roughly right; flat panels and corners are 50–70 dB
  too faint.** This is the most likely main cause of sim ships being ≥ 23 dB
  too faint against the recordings.
- **Caveat:** the exact values are for ideal smooth metal. Real painted,
  curved hulls return less, so a real ship's gap is smaller. It is still
  large, and in the same direction.

## 6. Next steps (proposed, not agreed)

**Sim-only tests still on the list:**
- **Test 2 (suggested next):** MATLAB physical-optics RCS of a mesh. Start
  with a small object to see how slow it is at 77 GHz, then the vessel
  meshes. This would give aspect-RCS tables that don't depend on SURF.
- **Test 3:** cross-check the FMCW signal chain (beat signal → FFT → range
  bins) against MATLAB's FMCW tools.
- **Test 4:** flicker statistics, i.e. how much a target's brightness varies
  between rotations, compared with the standard Swerling models.
- **Test 5:** compute cost with several radars in one scene.

**Decisions still open:**
- How to fix flat-surface brightness: a physical-optics flat-panel term in
  SURF, or aspect tables from test 2.
- The Gazebo test of `radar-extensions`, which only you can run.
- Whether to merge `radar-extensions` into `main`.
- Whether +X is the bow in every model (assumed).
- Navtech's chirp length and sweep direction (Doppler size depends on them),
  and the polarisation (multipath's sea reflection depends on it).
