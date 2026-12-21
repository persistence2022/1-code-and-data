# Channel transfer and calibration envelopes

From the data and code root, run the following commands with Python 3.12. Both programs use the standard library and accept a different output directory via `--output`.

```sh
python -B sensitivity/channel_transfer.py --output sensitivity/rebuilt
python -B sensitivity/calibration.py --output sensitivity/rebuilt
```

The supplied tables are in `results`. Each script also accepts `--data` pointing to a data and code root.

## Moment channels

The calculation uses the joint fit described in [exposure.md](../extension/exposure.md). It holds the 62 multipliers in `extension/results/exposure_weights.csv` fixed. The histories, record strata and grid come from `raw/histories`, `study/inputs/archive/archive_manifest.csv` and `study/inputs/core/markov_normalized_long.csv`.

The program closes each moment history at its first global maximum and uses the three-point count from `extension/check_moment_support.py`. Full ranges fall in left-closed, right-open bins of width 1.30 MN m for bending and 0.18 MN m for torsion. It multiplies each count by the corresponding stratum multiplier and pools over means. The 144 effective stress coefficients in `study/results/core/queries.csv` include the resistance factor. The cycle damage at a full-range bin centre is min(z³, z⁵)/10⁷, where z is stress range divided by the knee stress 45(0.2)^(1/3) MPa.

- `channel_spectra.csv` gives pooled full ranges in N m and counts. Source `Supplied` uses the two manufacturer matrices. Values `80.5` and `87.5` identify simulated output channels in metres. Their comparisons use the same fitted multipliers as a sensitivity analysis.
- `channel_queries.csv` reports signed percentage changes from the supplied damage and classifications at damage ≥ 1.
- `channel_summary.csv` gives the extremes of those changes, classification counts and the fourth-power equivalent range in kN m for 10⁷ cycles.

## Torsion calibration

The original 80 ranges and weights come from `study/results/core/spectra.csv`. The endpoints and the three layouts with nine extra calibration points come from `study/results/envelopes/placements.csv`. With fixed ranges, C3 preserves total count, the global third and fifth moments, and total and low-branch damage at each calibration point.

Adjacent calibration points fix the third and fifth moments in each interior band. At any crossing, contributions from all other bands and both tails are fixed. The objective for the active band is linear in its nonnegative counts. With two independent moment equations an extreme point has at most two positive counts. The program enumerates feasible pairs for bands of three or more ranges. It compensates each change in count using the low-stress tail at 0.09, 1.89 and 7.29 MN m while preserving both moments and checking nonnegativity. Every enumerated vertex extends to a feasible full spectrum here. Between crossings the ratio of two sums of the same two powers is monotone or constant. Crossing extrema and the zero endpoint errors therefore give sharp interval bounds.

All moment constraints, vertex calculations and ratios use exact fractions of the tabulated decimals. At the crossing of range r, the stress ratio for range s is s/r. Output values are rounded to binary64.

- `calibration_summary.csv` reports the remaining degrees of freedom among the 19 interior weights and the maximum absolute relative damage error in percent. The final column imposes a floor at 20% of each original weight. For original counts n and feasible nonnegative counts f, the map f ↦ 0.2n + 0.8f spans that constrained set and multiplies each relative error by 0.8.
- `calibration_crossings.csv` gives the minimum and maximum signed errors in percent with nonnegative weights at each interior crossing. Different crossings may have different extremal spectra.
- `calibration_weights.csv` gives one nonnegative spectrum attaining the largest absolute error for each layout, alongside the original counts. The paired layout uses the original counts as all feasible responses coincide.

