# Feature ladder

Lab experiment configs, not the radar's config (that is `fmcw_radar/configs/radar.json`).
Each one adds one feature to the one before. Run with `tools/lab.py`.

| Config | Adds |
|---|---|
| 1_baseline | flat beam, constant 10 m² RCS, hard range cells |
| 2_mas10_antenna | measured MAS10 antenna pattern |
| 3_measured_range_blur | measured MAS10 range blur (PSF) |
| 4_surf_scattering | "surf" scattering (specular exponent 32) instead of constant RCS |
