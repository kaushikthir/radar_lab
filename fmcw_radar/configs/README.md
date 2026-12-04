# radar.json

The radar reads `radar.json` (this folder) when it starts. Edit, save, restart. No rebuild.
To try another file without editing this one: `export FMCW_RADAR_CONFIG=/path/to/test.json`.

Every block has a `model` switch. The settings for each option sit under that option's name, so you only touch the block of the option you use. Keys you leave out keep their defaults, which equal this file.

A bad value or combination stops the radar at start with `Invalid radar config: <reason>`.

## sensor: MAS10 hardware (leave as is)

| Key | Value | Meaning | Source |
|---|---|---|---|
| `carrier_frequency_hz` | 76.5e9 | radio frequency | MAS10 datasheet |
| `max_range_m` | 1000 | longest range | MAS10 datasheet |
| `range_cell_m` | 0.155 | size of one range cell | MAS10 recordings |
| `spokes_per_rotation` | 400 | beam directions per turn | MAS10 recordings |
| `rotation_rate_hz` | 2 | turns per second | MAS10 datasheet |
| `transmit_power_w` | 3.8e-4 | transmit power, EIRP / gain | Navtech EIRP 26 dBm |
| `boresight_gain` | 1047 | antenna gain at the beam centre (30.2 dBi) | Navtech CST far-field |

## antenna: beam shape

| Option | What it does |
|---|---|
| `mas10_measured` (in use) | gain from Navtech's two far-field cuts |
| `flat` | gain 1 inside the ray window, 0 outside (reference) |

`horizontal_beamwidth_deg` / `vertical_beamwidth_deg` (1.8 / 16): the box size for `flat`, and the sea patch size for sea clutter (whichever antenna model is picked). `mas10_measured` ignores them for gain.

## rays: where rays go inside the beam

| Key | Value | Meaning |
|---|---|---|
| `mode` | `targeted` | `targeted`: rays only on targets. `grid`: even grid over the window |
| `window_half_span_deg` | [2.7, 8.0] | ray window, horizontal and vertical. With `flat` antenna at most [0.9, 8.0] |
| `targeted.spacing_m` | 0.1 | ray spacing on each target. Larger is faster and rougher |
| `targeted.max_rays_per_spoke` | 10000 | ray budget per spoke |
| `grid.count` | [55, 81] | grid rays, horizontal and vertical |

## scattering: how much power a hit sends back

| Option | What it does |
|---|---|
| `aspect_rcs` (in use) | one RCS per vessel from its viewing angle, shared over its rays. Tables in `aspect_rcs.tables` |
| `constant_rcs` | every target has `constant_rcs.rcs_m2` (reference) |

`aspect_rcs.tables` points to `../data/rcs_tables.json`, relative to this file. That file holds one table per vessel with its source and trust level, and a `default` table (a placeholder) for unlisted vessels.

## range: echoes into range cells

| Key | Options | Meaning |
|---|---|---|
| `psf` | `mas10_measured` (in use), `hann`, `none` | how one echo spreads over nearby cells |
| `combine` | `sum` (in use), `max`, `coherent` | how echoes in one cell add up |
| `hann_waveform` | | chirp settings, only for `psf: hann` |

Not allowed: `combine: coherent` with `psf: mas10_measured` (the measured shape has no phase), and `combine: max` with any `psf` other than `none`.

## noise: receiver noise

| Option | What it does |
|---|---|
| `none` (in use) | no noise |
| `thermal` | random noise power per cell, mean `thermal.mean_power_w` (5.2e-19 W, fitted to Navtech's SNR), seeded |

## clutter: sea clutter

| Option | What it does |
|---|---|
| `none` (in use) | no sea return |
| `sea_git` | GIT mean level times compound-K texture and speckle. Settings under `sea_git`. Texture shape, cell and drift are guesses |

## output: power to 8-bit counts

count = (10 log10 P − `db_offset`) / `db_per_count`, clamped to 0–255.

| Key | Value | Status |
|---|---|---|
| `db_per_count` | 0.5 | unconfirmed |
| `db_offset` | −192 dBW | placeholder until calibrated |

## Reference setup (the simplest model)

`antenna.model: flat`, `rays.window_half_span_deg: [0.9, 8.0]`, `rays.mode: grid`, `scattering.model: constant_rcs`, `range.psf: none`.
