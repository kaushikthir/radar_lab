# Feature roadmap

What the radar model has now, what may come later, and which validation test checks each feature. The validation tests are the increments in the Jan–Aug 2027 Gantt chart.

- **Baseline**: the textbook model. Still selectable in `radar.json` (flat antenna, constant RCS, no PSF).
- **M1**: what the code runs today.
- **M2**: built only if the validation tests show it is needed.

| Feature | Baseline | M1 (built now) | M2 (future, if needed) | Validated in Gantt increment |
|---|---|---|---|---|
| Scan, beam, first-hit rays, range bins, radar equation | ✓ | ✓ | ✓ | 1 Base, align with buoys and AIS |
| Constant RCS, flat beam | ✓ | – | – | 1 |
| Brightness scale (W to counts) | ✓ | ✓ | ✓ | 2 Noise floor and brightness offset |
| Receiver noise | | ✓ | ✓ | 2 |
| PSF (range blur) | | ✓ | ✓ | 4 |
| Ship meshes, occlusion | | ✓ | ✓ | 5 Occlusion |
| MAS10 antenna pattern | | ✓ | ✓ | (Navtech data, used as given) |
| Aspect RCS | | ✓ | ✓ | 6 Ship brightness vs angle |
| Sea clutter | | | ✓ | 3 (keep or drop) |
| Phase + coherent | | | ✓ | 7 (keep or drop) |
| Multipath | | | ✓ rebuild | 8 |
| Doppler | | | ✓ rebuild | 9 (TBC) |

Sea clutter and phase + coherent are already in the code, switched off: they only need switching on. Multipath and Doppler were removed on 2026-11-30 and would need rebuilding.
