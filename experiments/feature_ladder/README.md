# Feature ladder

Lab configs for `tools/lab.py`. Each step adds one feature to the one before.
Step 6 gives the same output as `fmcw_radar/configs/radar.json`.

| Step | Adds |
|---|---|
| 1_baseline | flat beam (±0.9°), constant 10 m² RCS, hard range cells |
| 2_mas10_antenna | measured MAS10 antenna pattern, window ±2.7° |
| 3_measured_range_blur | measured MAS10 range blur |
| 4_surf_scattering | "surf" scattering (specular, exponent 32) instead of constant RCS |
| 5_targeted_rays | rays aimed at targets, 0.1 m apart, instead of the fixed grid |
| 6_surf_diffuse | "surf" diffuse term 0.05 |

Only keys that matter for these runs are set; everything else is the library default
(direct cells, sum, no noise, no clutter).
