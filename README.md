# radar_lab: MAS10 radar simulator

A simulator of the Navtech MAS10 FMCW radar (76.5 GHz). It turns a 3D scene into the radar's own output: 400 spokes per rotation, 6,452 range bins of 0.155 m, 8-bit values, 2 rotations per second.

## 1. Project

**Objective.** Build a radar simulator that outputs the same kind of data as the Navtech MAS10: intensity over range, azimuth and time, I(R, θ, t). Use it to find which radar effects actually matter for detecting and tracking vessels, keep it cheap enough for 20+ vessels each running a radar, and check it against real MAS10 recordings.

**Problem.** It is unknown which modelling components are needed to make simulated MAS10 data realistic for multi-vessel crossing encounters, and which can be dropped so that 20+ radars run in real time.

**Solved when** simulated bins match real MAS10 bins (comparison method to be confirmed), with 20+ radars running at 2 Hz.

## 2. System boundary

![System boundary](docs/system_boundary.png)

The simulator is a black box. The blue boxes are its four interfaces, the only things defined, and what each one carries. The 3D scene stays in the host simulator: the simulator sends it rays and gets back the first hit of each (IF2).

**Definitions**
- **Spoke:** one antenna direction. The radar measures one spoke every 0.9°, so 400 spokes make one rotation.
- **Range bin:** a 0.155 m slice of distance along a spoke. 1000 m ÷ 0.155 m = 6,452 bins per spoke.
- **Rotation:** all 400 spokes, taken in 0.5 s.

| Interface | Between | Carries | In the code |
|---|---|---|---|
| IF1 Scan request | host → simulator, once per rotation | radar pose: position x, y, z [m], attitude yaw, pitch, roll [rad], rotation start time t₀ [s] | [`FmcwRadar::scan()`](fmcw_radar/include/fmcw_radar/fmcw_radar.hpp#L34-L37), [`RadarPose`](fmcw_radar/include/fmcw_radar/FmcwRadarPrimitives.hpp#L88-L94) |
| IF2 Scene query | simulator ↔ host, once per ray | out: a ray, start point [m], unit direction, max range [m]. Back: the first surface it hits, range R [m], object id and name, and that ship's position [m] and heading (for aspect RCS). No hit = nothing back | [`IFmcwRadarScene`](fmcw_radar/include/fmcw_radar/IFmcwRadarScene.hpp#L18-L57): [`traceNearest()`](fmcw_radar/include/fmcw_radar/IFmcwRadarScene.hpp#L37), [`targetBounds()`](fmcw_radar/include/fmcw_radar/IFmcwRadarScene.hpp#L27-L30), [`Ray`](fmcw_radar/include/fmcw_radar/FmcwRadarPrimitives.hpp#L36-L40), [`SurfaceHit`](fmcw_radar/include/fmcw_radar/FmcwRadarPrimitives.hpp#L42-L79) |
| IF3 Configuration | settings file → simulator, at start | radar.json: MAS10 hardware numbers and which method to use for each mechanic | [`FmcwRadar(configFile)`](fmcw_radar/include/fmcw_radar/fmcw_radar.hpp#L24), [`radar.json`](fmcw_radar/configs/radar.json), [`FmcwRadarConfig`](fmcw_radar/include/fmcw_radar/FmcwRadarConfig.hpp) |
| IF4 Scan result | simulator → user, once per rotation | power array I[a][k], intensity array C[a][k], and each spoke's direction θ[a] [rad] and time t[a] [s] (described below) | [`RadarFrame`](fmcw_radar/include/fmcw_radar/FmcwRadarPrimitives.hpp#L157-L161), [`AzimuthProfile`](fmcw_radar/include/fmcw_radar/FmcwRadarPrimitives.hpp#L123-L131), [`IntensityMapping::toCount()`](fmcw_radar/include/fmcw_radar/output/IntensityMapping.hpp#L22) |

| Output | Description |
|---|---|
| Power array I[a][k] | 2D array of floats, 400 rows × 6,452 columns. Row a is spoke a, column k is range bin k. Each element is the total received power [W] from that range bin along that spoke: the sum of the radar-equation powers of every echo that landed there, plus noise and sea clutter if enabled |
| Intensity array C[a][k] | the same 400 × 6,452 array, each power converted to an 8-bit integer count [0–255] on a dB scale (8.14). This is the format the real MAS10 outputs |

Spoke a points at θ[a] = 0.9° × a and is measured at t[a] = t₀ + 1.25 ms × a.

The power array: one row per spoke, one column per range bin. I[a][k] is the power [W] received on spoke a from range bin k:

| Spoke a ↓ / Bin k → | k = 0 (0–0.155 m) | k = 1 (0.155–0.31 m) | … | k = 645 (99.98–100.13 m) | … | k = 6451 (999.9–1000 m) |
|---|---|---|---|---|---|---|
| a = 0 (0°) | I[0][0] | I[0][1] | … | I[0][645] | … | I[0][6451] |
| a = 1 (0.9°) | I[1][0] | I[1][1] | … | I[1][645] | … | I[1][6451] |
| … | … | … | … | … | … | … |
| a = 399 (359.1°) | I[399][0] | I[399][1] | … | I[399][645] | … | I[399][6451] |

e.g. I[1][645] = power from 99.98–100.13 m away, in the direction 0.9°.

The real MAS10 recording uses the same layout, but to about 1201 m (7,744 bins).

## 3. Assumptions

- Assume free-space propagation: no weather or atmospheric loss.
- Assume each ray returns only from the first surface it hits (no bounces, no multipath).
- Assume the sea surface returns nothing directly. Any sea return is added statistically (sea clutter).
- Assume the radar stays level: own-ship roll and pitch are ignored.
- Assume the antenna gain in any direction is the azimuth gain times the elevation gain.
- Assume echoes falling in the same range bin add as power, without phase.
- Assume each spoke is one measurement, with no averaging of several chirps.

## 4. Features

M1 (Baseline) is the textbook model. M2 is what runs now. M3 is built only if the validation tests show it's needed. Struck-through features were built and then removed or replaced.

| Feature | M1 (Baseline) | M2 (now) | M3 (if needed) | Validated in Gantt increment |
|---|---|---|---|---|
| Rotating scan, beam, first-hit rays, range bins, radar equation | ✓ | ✓ | ✓ | 1 Base, align with buoys and AIS |
| Constant RCS, flat beam | ✓ | | | 1 |
| Brightness scale (W to counts) | ✓ | ✓ | ✓ | 2 Noise floor and brightness offset |
| Receiver noise | | ✓ | ✓ | 2 |
| PSF (range spreading) | | ✓ | ✓ | 4 |
| Ship meshes, occlusion | | ✓ | ✓ | 5 Occlusion |
| MAS10 antenna pattern | | ✓ | ✓ | Navtech data, used as given |
| Aspect RCS | | ✓ | ✓ | 6 Ship brightness vs angle |
| ~~Surface response (SURF)~~ | | | | |
| Sea clutter | | | ✓ | 3 Keep or drop |
| Phase + coherent sum | | | ✓ | 7 Keep or drop |
| ~~Multipath~~ | | | ✓ | 8 |
| ~~Doppler range bias~~ | | | ✓ | 9 (TBC) |
| ~~Weather attenuation~~ | | | | |

Out of scope unless validation needs it: full FMCW signal synthesis, raw ADC/IF samples, full EM scattering, dynamic sea.

## 5. Plan

Increments are ordered by how easy they are to validate and how much they matter:

![Increment priority](docs/increment_priority.png)

![Gantt chart 2027](docs/gantt_2027.png)

## 6. How it works

**The real radar.** The MAS10 spins twice a second. Every 0.9° it sends out a short radio sweep along that direction (a spoke) and listens for echoes. The time an echo takes to come back gives its range, and its strength gives the intensity. Writing the strength of each echo into the right range bin, spoke after spoke, builds up the radar picture.

**The simulator copies that chain,** swapping the radio wave for rays:

![One spoke, start to finish](docs/how_it_works.png)

**The core is the radar equation**, the power returned by one hit:

$$P_r = \frac{P_t\, G^2\, g^2\, \lambda^2\, \sigma}{(4\pi)^3\, R^4}$$

- Pₜ = 3.8e-4 W, transmit power (EIRP 26 dBm ÷ gain)
- G = 1047 (30.2 dBi), antenna gain at the beam centre
- λ = 3.92 mm, wavelength at 76.5 GHz
- R: how far the hit is. Comes from the rays (8.2, 8.3)
- g: how strong the beam is in that ray's direction. Comes from the antenna gain (8.5)
- σ: how much the target reflects. Comes from the reflectivity model (8.6)

*(Navtech datasheet and CST data)*

Everything else either supplies one of these symbols or works on the bins after them. Section 7 shows how to set the radar up, and section 8 goes through each mechanic in the order of the chain.

## 7. Configuration

All settings live in one file, [`fmcw_radar/configs/radar.json`](fmcw_radar/configs/radar.json), read once when the radar starts (IF3). Edit, save, restart. No rebuild. To try another file without editing this one: `export FMCW_RADAR_CONFIG=/path/to/test.json`.

**How the file is laid out.** One block per mechanic. Each block has a `model` switch that picks the method, and each method's settings sit under its own name. Only the settings of the chosen method are used. Example:

```jsonc
"noise": {
  "model": "none",                                   // none | thermal
  "thermal": { "mean_power_w": 5.2e-19, "seed": 1 }  // used only when model = thermal
}
```

Changing `"none"` to `"thermal"` turns receiver noise on with a mean of 5.2e-19 W. Keys left out keep their defaults. A bad value or combination stops the radar at start with `Invalid radar config: <reason>`.

| Block | What it sets | Options (in use first) | Mechanic |
|---|---|---|---|
| `sensor` | MAS10 hardware: frequency, max range, bin size, spokes per rotation, rotation rate, transmit power, gain. Fixed by Navtech, leave as is | none | 8.1, 8.4, 8.7 |
| `antenna` | beam gain g by direction | `mas10_measured`, `flat` | 8.5 |
| `rays` | where rays go inside the beam, and how many | `targeted`, `grid` | 8.2 |
| `scattering` | reflectivity σ of each hit | `aspect_rcs`, `constant_rcs` | 8.6 |
| `range` → `psf` | how one echo spreads over nearby bins | `mas10_measured`, `hann`, `none` | 8.9 |
| `range` → `combine` | how echoes in one bin add up | `sum`, `max`, `coherent` | 8.8 |
| `noise` | receiver noise | `none`, `thermal` | 8.12 |
| `clutter` | sea clutter | `none`, `sea_git` | 8.13 |
| `output` | power to counts: dB per count, offset | no switch, two numbers | 8.14 |

**Combinations the radar refuses:**

| Combination | Why |
|---|---|
| `combine: coherent` with `psf: mas10_measured` | the measured spread has no phase to add |
| `combine: max` with any `psf` other than `none` | max is only defined for unspread echoes |
| `antenna: flat` with a ray window wider than [0.9°, 8.0°] | rays outside the beam would get full gain and widen it |

**Switching to M1 (Baseline):** `antenna.model: flat`, `rays.window_half_span_deg: [0.9, 8.0]`, `rays.mode: grid`, `scattering.model: constant_rcs`, `range.psf: none`.

Every key, with its value and source: [`fmcw_radar/configs/README.md`](fmcw_radar/configs/README.md).

## 8. Mechanics

Each mechanic is one physical effect the radar picture depends on. For each one, the table lists the methods we found in the literature, why you'd pick each, and what backs it up. ✓ = the method in use now. Struck through = tried and removed. A method with no tick is available but not in use.

Source status: **sourced** = paper, datasheet or measurement. **fitted** = tuned to data. **assumed** = our choice. **unsure** = not confirmed.

### 8.1 Rotating scan

The antenna turns, so each spoke is measured in a different direction at a different time.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Discrete spokes | spoke a at θ = 0.9° × a, t = t₀ + 1.25 ms × a | matches how the MAS10 reports data: 400 spokes per rotation at 2 Hz | LR Eqs. 37–38, MAS10 datasheet and recordings (sourced) | ✓ |

### 8.2 Beam sampling

The beam isn't a line. It covers 1.8° × 16° (MAS10 datasheet), so a target anywhere inside it can echo.

![Beam sampling methods](docs/beam_sampling.png)

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| One ray per spoke | a single ray along the beam centre | cheapest, but misses anything off-centre and the beam's width | LR §6.3.9 (sourced) | |
| Grid over the beam | fixed grid of rays, each weighted by its share of the beam (weights add to 1) | covers the whole beam, and more rays don't add power | LR Eq. 39, Holder et al. [23] (sourced) | |
| Rays aimed at targets | same weighting, but rays only where targets are, at fixed spacing on the target | far targets get enough rays to be stable. On the grid 99.9% of rays hit nothing | our own method, not from a paper (**assumed**). Tested against a 15.5 M-ray reference grid, 4 ships at 100 / 400 / 800 m: error 0.2 / 0.2 / 2.9 dB, against 0.3 / 1.5 / 8 dB for the 55 × 81 grid, with 14× fewer rays ([`CONFIG_NOTES.md`](fmcw_radar/configs/CONFIG_NOTES.md)) | ✓ |

### 8.3 Scene interaction

What a ray does when it meets the scene, which sets the range R and what can be seen.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| First hit | each ray stops at the first surface, R = distance to it | gives range and occlusion (hidden ships stay hidden) at low cost | LR Eq. 40, §6.2.2 (sourced) | ✓ |
| ~~Multipath~~ | rays carry on after a hit and return along bounce paths | ghosts and fading from sea and ship bounces | LR Eq. 53, RadaRays [2], Thieling [27] (sourced) | |

### 8.4 Echo strength

How much power comes back from one hit.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Radar equation | Pᵣ = Pₜ G² g² λ² σ / ((4π)³ R⁴) | standard monostatic power budget, cheap | Barton Eqs. 1.2–1.6 and LR Eq. 42, FERS/SOARS [30] (sourced) | ✓ |
| Full EM scattering | solve the wave physics over the hull | most accurate | lit review: far too slow for 20+ radars (deferred) | |

### 8.5 Antenna gain g

The beam is strongest at its centre and weaker off-centre, with sidelobes.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Constant gain | g = 1 everywhere in the beam | baseline, simple | LR Eq. 42 (sourced) | |
| Measured MAS10 pattern | g from the azimuth and elevation cuts, multiplied | the real beam fades towards its edges, so a ship shows up on a few neighbouring spokes, strongest when the beam points straight at it. With constant gain, it's equally bright on every spoke the beam touches | LR Eq. 65, Thieling [27], Fourier Tracing [23]. Values from Navtech CST plots (sourced, read by eye, multiplying the cuts assumed) | ✓ |

### 8.6 Target reflectivity σ

How strongly a target reflects, depending on what it is and how it's seen.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Constant σ | the same σ for every hit | baseline, isolates geometry from reflectivity | LR Eq. 42 (sourced form, 10 m² assumed) | |
| ~~Surface response (SURF)~~ | each hit reflects by its surface angle: A + D cosⁿ(α) | per-surface detail from the mesh | LR Eqs. 47–48, RadaRays [2] (sourced). Removed: ships came out ≥23 dB too faint against recordings | |
| Aspect RCS | whole-ship σ by viewing angle, shared over the rays that hit it | one σ per ship, whatever the ray count, easy to check against real angles | LR Eqs. 49–51, Li et al. [16] (sourced). Tables from our SBR + physical optics runs (simulated, not measured) | ✓ |

### 8.7 Bin formation

How echoes become the range bins the radar outputs.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Direct to bins | bin k = floor(R ÷ 0.155 m), i.e. R ÷ 0.155 rounded down to a whole number | output is already bins, fast (about 1.1 ms against 539–1612 ms for full FMCW, LR Table 3) | LR Eq. 43, RadaRays [2] (sourced) | ✓ |
| Full FMCW synthesis | build the raw chirp signal and process it like the real radar | closest to the hardware | LR Table 3: about 500× slower (deferred) | |

| Ray | R | Pᵣ | k = floor(R ÷ 0.155) | bin[k] after this ray |
|---|---|---|---|---|
| 1 | 100.02 m | 2 nW | 645 | 2 nW |
| 2 | 100.10 m | 3 nW | 645 | 5 nW |
| 3 | 100.30 m | 1 nW | 647 | 1 nW |

### 8.8 Combining echoes in a bin

Several echoes can land in the same bin.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Sum of powers | bin = Σ Pᵣ | power adds when phases are random | LR Eq. 44, Thieling [27] (sourced) | ✓ |
| Strongest only | bin = max Pᵣ | dominant scatterer, no build-up from many rays | RadaRays [2] (sourced) | |
| Coherent sum | give each echo a phase, bin = \|Σ √Pᵣ e^(jφ)\|² | echoes can cancel: speckle and flicker | LR Eqs. 62–64, Fourier Tracing [23] (sourced) | |

### 8.9 Range spreading (PSF)

A real echo spreads over neighbouring bins rather than sitting in one. Each method spreads every bin with a set of weights that add to 1 (a convolution in range).

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| None | each echo stays in one bin | ideal radar, baseline | LR §6.2.4 (sourced) | |
| Window (Hann) | weights = response of a Hann-windowed FMCW range FFT | theory of how FMCW processing spreads a point target | Fourier Tracing [23] (window spreading), Richards [31]. MAS10 chirp settings unknown (assumed) | |
| Measured | weights = the MAS10's own range response, median of 497 isolated returns | the real radar's spreading, whatever its processing | LR Eqs. 67–68, RadSimReal [18] (measured-PSF principle), Navtech windfarm recording (sourced) | ✓ |

Proof, spread at ±1 bin: real MAS10 −1.5 to −2.5 dB, measured PSF −2.0 dB, Hann −6 dB, none −∞. The measured PSF was checked against the same recording it came from, so this is circular.

### 8.10 Propagation loss

Loss along the path besides spreading.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Free space | no extra loss | short range (≤1 km), clear weather assumed | assumption | ✓ |
| ~~Weather attenuation~~ | Pᵣ × L_weather from gas, rain, fog | rain and fog matter at 77 GHz | LR Eq. 66, ITU-R P.676 / P.838 / P.840, Thieling [27] (sourced). Removed: weather not controlled in trials | |

### 8.11 Doppler range shift

A moving target appears slightly shifted in range on an FMCW radar.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| None | range = true range | shift is small | | ✓ |
| ~~Doppler range bias~~ | a moving target shows up slightly nearer or further than it is: range shift = −(carrier frequency × speed towards the radar) ÷ (sweep bandwidth ÷ sweep time) | real FMCW effect | LR Eqs. 57–60, Richards [31] (sourced). Removed: the shift is under 1 m, smaller than the error in the AIS ship positions we compare against, and Navtech hasn't given the sweep settings needed to compute it | |

### 8.12 Receiver noise

Every bin gets random noise from the receiver electronics.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| None | no noise | baseline | | ✓ |
| Exponential, mean from physics | noise power exponential, mean kT₀FₙB | textbook thermal noise | Rosenberg Eqs. 3, 14 and Barton Eq. 6.4, pp. 59–60 (sourced). Not possible yet: Navtech hasn't given Fₙ or B | |
| Exponential, mean fitted | same shape, mean = our reflector power − Navtech SNR = 5.2e-19 W | uses the only noise data we have | Rosenberg Eq. 14 and Barton pp. 59–60 (sourced shape). Navtech SNR email, 7 Oct 2026 (**fitted** level) | |

### 8.13 Sea clutter

Echo from the sea surface itself.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| None | sea returns nothing | baseline, may sit below noise | LR §6.2.2 (sourced) | ✓ |
| Rayleigh | mean sea power × exponential speckle | simplest statistical sea | Rosenberg Eq. 9 (sourced). Only valid for coarse resolution (Rosenberg §III-B) | |
| K-distribution | mean × gamma texture × exponential speckle, with the mean from GIT σ⁰ and the radar equation | fine-resolution sea is spiky, and K is the standard model | Rosenberg Eqs. 3, 4, 9, 12, 15 and Ward et al. [7] (sourced). GIT: Horst et al. 1978 via NRL App. A (**unsure**: 10–100 GHz form unchecked). Settings **assumed**. LR plans to fit them to empty-sea MAS10 data | |

### 8.14 Power to counts

The MAS10 outputs 8-bit counts, not watts.

| Method | Idea | Why | Source / proof | In use |
|---|---|---|---|---|
| Linear in dB | count = (10 log₁₀ P − offset) ÷ dB per count, clipped to 0–255 | the radar's output is log-compressed | 0.5 dB per count from Navtech (**unsure**, TBC). Offset −192 dBW (**assumed**, calibrate in increment 2). Check: gives SNR 62 / 50 / 38 dB against Navtech's 61 / 50 / 38.5 | ✓ |

## 9. Build and run

```bash
# from the repository root
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/minimal_example
```

The minimal example scans three ship meshes (commando, pha, fremm), prints where each one shows up and how bright it is, and saves `ppi.png`: the radar picture, radar at the centre, ahead is up.

Needs: CMake 3.16+, a C++17 compiler, nlohmann_json.

To use the radar in your own code:
1. Implement `IFmcwRadarScene`: answer "what does this ray hit?" (`traceNearest`), and optionally where the targets are (`targetBounds`). This is IF2.
2. `FmcwRadar radar("path/to/radar.json");` (IF3)
3. `RadarFrame frame = radar.scan(scene, pose, time);` gives one rotation of power per range bin (IF1 in, IF4 out).
4. `IntensityMapping` turns power into 8-bit counts.

`examples/minimal_example.cpp` does exactly this.

## 10. Repository layout

| Path | What |
|---|---|
| `README.md` | this file |
| `ROADMAP.md` | features built now, planned, and which validation test checks each |
| `docs/` | figures used in this README. Block diagrams: edit the `.drawio` file, then export a PNG with the same name |
| `fmcw_radar/` | the radar model (library) |
| `fmcw_radar/configs/radar.json` | the settings. Edit, save, restart, no rebuild. Every key is explained in `fmcw_radar/configs/README.md` |
| `fmcw_radar/data/rcs_tables.json` | ship RCS tables, with their sources |
| `examples/minimal_example.cpp` | start here: three ship meshes, one rotation, no Gazebo |
| `examples/mesh_scene.hpp` | loads STL ships and answers the radar's ray queries |
| `examples/ppi_image.hpp` | draws a rotation as a PPI and saves it as a PNG |
| `tools/` | analysis scripts (Python) |
| `results/` | experiment outputs (text and tables only, images are regenerated) |
| `assets/ships/` | ship meshes used by the example (STL, waterline at z = 0) |
| `assets/` | other models and test shapes |

## 11. References

- Barton, D. K. (2012). *Radar Equations for Modern Radar.* Artech House.
- Skolnik, M. I. *Introduction to Radar Systems.* McGraw-Hill.
- Rosenberg, L., Watts, S. & Greco, M. S. (2019). Modeling the statistics of microwave radar sea clutter. *IEEE AES Magazine* 34(10), 44–75. doi:10.1109/MAES.2019.2901562
- Gregers-Hansen, V. & Mital, R. (2012). An improved empirical model for radar sea clutter reflectivity. NRL/MR/5310-12-9346.
- Horst, M. M., Dyer, F. B. & Tuley, M. T. (1978). Radar sea clutter model. Georgia Tech.
- [2] Mock, A., Magnusson, M. & Hertzberg, J. (2025). RadaRays: real-time simulation of rotating FMCW radar for mobile robotics via hardware-accelerated ray tracing. *IEEE RA-L* 10(3), 2470–2477. doi:10.1109/LRA.2025.3531689
- [16] Li, C., Yang, X., Ren, H., Li, S. & Feng, X. (2025). Marine radar target ship echo generation algorithm and simulation based on radar cross-section. *J. Mar. Sci. Eng.* 13(2), 348.
- [18] Bialer, O. & Haitman, Y. (2024). RadSimReal: bridging the gap between synthetic and real data in radar object detection with simulation. CVPR.
- [23] Holder, M. F., Linnhoff, C., Rosenberger, P. & Winner, H. (2019). The Fourier Tracing approach for modeling automotive radar sensors. IRS. doi:10.23919/IRS.2019.8768113
- [27] Thieling, J., Frese, S. & Roßmann, J. (2021). Scalable and physical radar sensor simulation for interacting digital twins. *IEEE Sensors J.* 21(3), 3184–3192. doi:10.1109/JSEN.2020.3026416
- [7] Ward, K. D., Tough, R. J. A. & Watts, S. (2013). *Sea Clutter: Scattering, the K Distribution and Radar Performance*, 2nd ed. IET.
- [31] Richards, M. A. (2014). *Fundamentals of Radar Signal Processing*, 2nd ed. McGraw-Hill.
- [30] Martin, M. Y. (2023). Investigating the use of ray tracing for signal-level radar simulation in space monitoring applications. PhD thesis, University of Cape Town.
- Navtech MAS10 datasheet, Navtech CST far-field plots (not public), J. Mulford (Navtech), email, 7 Oct 2026.
- Navtech MAS10 offshore windfarm recording (measured PSF).
- LR = our lit review, *Radar Simulation Methodologies for Maritime Vessel Perception* (v9-4), §6.2–6.3. Bracketed numbers [n] are its reference numbers.
