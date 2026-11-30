# Accuracy of effect combinations vs real MAS10 (2026-11-03)

Made by `tools/evaluate.py` (re-run it after any change). Charts here:
`scorecard.png`, `tower_brightness_vs_range.png`, `fog_ship.png`, `runtime.png`;
numbers in `metrics.json`; bench runs in `runs/`.

## Reference values (measured from Navtech's MAS10 example recordings)

- Windfarm towers (Rampion, radar ~4 m): blob total power vs range, 45-900 m;
  slope -5.8 dB per doubling.
- Fog recording support ship (~28 m, from astern): peak 36.2 dB above
  background (median of 120 rotations within 1 km; 10-90 % 31.5-44.0 dB),
  at 936 m.
- Tower point response: -10 dB range width 1.24 m, azimuth -6.5 dB one cell off peak.
- Converting "dB above background" to watts uses the noise power 5.2e-19 W, which
  is **fitted to Navtech's SNR figures (an estimate)**; every absolute level inherits it.

## Results

| Module | Combination | Tower RMS err [dB] | Tower bias [dB] | Slope [dB/dbl] (real -5.8) | Ship peak [dB] (real 36.2) | Range width -10 dB [m] (real 1.24) | Az +-1 cell [dB] (real -6.5) | Runtime [ms/rot] |
|---|---|---|---|---|---|---|---|---|
| M2 | V0 base | 23.3 | -18.1 | -16.1 | -12.3 | 3.56 | -3.0 | 602 |
| M2.1 | + MAS10 antenna | 29.3 | -25.5 | -16.0 | -17.7 | 3.10 | -5.3 | 747 |
| M2.3 | + measured PSF | 29.4 | -25.5 | -16.0 | -20.9 | 3.72 | -4.7 | 805 |
| M2.1 | + surface response (src today) | 12.4 | -10.8 | -9.9 | 7.4 | 2.94 | -5.4 | 750 |
| M2.1 | aspect RCS instead of surface | 12.6 | -9.6 | -11.5 | 2.0 | 3.88 | -4.5 | 734 |
| M2.2 | src + multipath, rough sea | 12.4 | -10.8 | -9.9 | 7.7 | 2.94 | -5.4 | 1372 |
| M2.2 | src + multipath, calm sea | 9.0 | -7.7 | -8.6 | 13.0 | 2.94 | -5.3 | 1988 |
| M2.2 | src + weather (clear air) | 12.7 | -11.1 | -10.0 | 6.7 | 2.94 | -5.4 | 861 |
| M2.2 | src + phase + coherent | 13.5 | -11.2 | -10.5 | 11.9 | 0.31 | -10.7 | 4801 |
| M2.3 | src + receiver noise | 11.5 | -10.3 | -9.2 | 10.8 | n/a | n/a | 962 |
| M2.3 | src + noise + sea clutter | 13.8 | -13.6 | -6.4 | 10.8 | n/a | n/a | 938 |

## Caveats

- The sim scenes are stand-ins: towers = two plain cylinders (Rampion's real
  dimensions unknown); the fog ship = the commando mesh scaled 3.5x.
- The range-width column is measured on the simulated tower (two cylinders with
  front faces 0.5 m apart), so it partly measures the tower model; the earlier
  single-point-target experiment (tools/lab.py point) gave 1.24 m for SURF + PSF.
- Aspect RCS uses sigma from SURF (towers: 30.2 m2 per part, fitted at
  362 m; ship: commando table x 3.5^2), so it is not independent of SURF's level.
- Doppler is not scored: all targets here are still, and no recording with a
  known target speed has been prepared.
- There is no "M1" in the module plan; in the lit review M1 is the own-dataset
  milestone, which does not exist yet. These references are Navtech's examples.
- No pass/fail thresholds have been agreed (objective E1), so this shows errors,
  not passes.
