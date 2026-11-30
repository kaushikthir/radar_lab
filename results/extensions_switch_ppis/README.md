# Radar extensions, November 2026: results

Four extensions were added to the **src** radar library, on branch
`radar-extensions` of `~/lotusim_ws/src/LOTUSim`. Each has its own switch in
`radar.json`, and every switch is **off**. They were built in src, not in the
lab, because the user decided so on 2026-11-03.

- **With every switch off, the output is unchanged, bit for bit.**
  `test/test_regression.cpp` hashes every range bin for 6 configurations
  and compares the hashes with a baseline recorded before the work began.
- **Unit tests:** 49 before, 71 after. All pass.
- **Gazebo:** nothing has been run in Gazebo.

Each number below is marked by where it comes from: **computed** (worked out
here from a published formula), **from the task** (values the user supplied),
or **assumed**.

| Extension | Commit | Switch |
|---|---|---|
| Weather (rain, fog, gas) | 8ced08d | `weather.enabled` |
| Doppler range bias | 3ff1193 | `doppler.enabled` |
| Aspect RCS | 45cd8b3 + c475e17 | `scattering_model: "aspect_rcs"` |
| Multipath | dc21e56 | `multipath.enabled` |

## Weather

- Rain at 20 mm/h, horizontal polarisation, costs 9.69 dB/km one way, so
  **19.4 dB two-way over 1 km** (**computed**, ITU-R P.838-3).
- The fog coefficient K_l at 76.5 GHz is **2.896 at 15 °C and 2.486 at 25 °C**.
  These are **computed** from the C++ code and match the `itur` values
  given in the task. (`itur` is not installed here.)
- Gas absorption is 0.35 dB/km with normal humidity and 0.96 dB/km in
  humid tropical air (**from the task**, ITU-R P.676).
- Sea clutter loses the same amount as the ships.
- **Not modelled:** echoes from the rain itself (rain clutter).

## Doppler range bias

- A target moving away at 10 m/s appears **0.989 m (6.4 range bins) farther**.
- **The chirp settings are assumed**, because Navtech has not published them:
  chirp length 1.25 ms (an upper bound), bandwidth 967 MHz, and an
  upward sweep.
- A test confirms the shift moves the echo but not its power.
- **Gazebo:** the adapter reads each vessel's velocity from LOTUSim's physics
  plugin. Models without a velocity, such as static ones, count as still.
  **Untested in Gazebo.**

## Aspect RCS

- **What it does:** one radar cross-section for the whole vessel, taken from
  a table of brightness against viewing angle. The vessel's rays share it,
  and the vessel's total stays the same whatever its ray count (tested: 10
  rays vs 10,000 agree within 1 %).
- **Absolute level:** within 0.2 % of the radar equation, checked with a
  constant-gain antenna.
- **The default table is a placeholder:** a flat 100 m².
- **Table tool:** `radar_lab/aspect_tool/aspect_rcs_table RADAR.json MESH`
  builds a table from a mesh using the SURF model. For each viewing angle,
  it sets σ so the vessel's power over a whole rotation matches SURF's.
- **Commando result:** `commando_aspect_rcs_300m.json`, 300 m, 2 m mount.
  - It ranges from **0.6 to 6.8 m²**: about 6.8 broadside, about 3.2 bow-on,
    and 0.6–0.9 at the quarters and stern.
  - **It is no better calibrated than SURF, which is not calibrated.**
- **Bow direction:** taken as each Gazebo model's +X axis, which is
  **assumed**.

## Multipath

These are the user's mirror-bounce rules: at each surface the ray reflects
like a mirror, and the last surface echoes back to the radar.

- The sea's electrical properties at 76.5 GHz, 20 °C and 35 ppt salt are
  **ε = 9.50 − j18.39** (**computed**, ITU-R P.527-6 eqs. 14–27). As a check,
  the same code gives 59.2 − j34.7 at 10 GHz, close to classic seawater
  values.
- How much power a smooth sea reflects (Fresnel), at 1° / 10° grazing:
  - horizontal polarisation: 0.987 / 0.878;
  - vertical polarisation: 0.757 / 0.085.
- **Waves remove the sea mirror** (Ament roughness). Power factor for
  0.1 m RMS waves:

  | Grazing angle | Power factor |
  |---|---|
  | 0.1° | 0.73 |
  | 0.5° | 4e-4 |
  | 1° | 3e-14 |

  So at 77 GHz any realistic wave height wipes out the sea reflection except
  at very low grazing angles. With a 2 m mount, the angle drops below 0.5°
  only beyond about 230 m. This could matter for the windfarm towers, whose
  brightness falls off more slowly with range than the simulation predicts
  (−5.8 dB per doubling in the recordings).
- A 90° corner (dihedral) gets more than 10× brighter with 2 bounces. Its
  extra echo lands at the corner's range, within one bin.
- Turning multipath on with `max_bounces` = 1 and no sea gives exactly the
  same output as off.
- **Cost** per rotation on the box test scene, relative to multipath off:

  | Setting | Extra time |
  |---|---|
  | 2 bounces | +34 % |
  | 3 bounces | +44 % |
  | 2 bounces + smooth sea | +127 % |

- **Assumed:** each object bounce keeps 0.8 of the power.
- **Limits:**
  - The sea is a flat plane, valid only while the radar is level.
  - Bounces between two objects are counted in one direction only, so they
    can be up to 3 dB too weak.
  - No diffraction.
  - No Doppler shift on bounced echoes.
  - The Gazebo adapter cuts each ray segment at 1000 m.
- **One change of ours, not in the lit review:** when an echo leaves a
  surface in a different direction from the one it arrived in, SURF now
  aims its bright spot at the direction halfway between the two
  (Blinn-Phong). This is what makes corner reflectors bright. Direct echoes
  are unchanged.

## Before trying them in Gazebo

1. Rebuild all four packages.
2. With every switch off, the picture should match the previous version.
   The start-up log should show `weather=off`, `doppler=off` and
   `multipath=off`.
3. Turn on one switch at a time.
