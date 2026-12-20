# Joint fit of the two 20-year moment matrices

From `extension`, use Python 3.12 with NumPy from the package requirements and leave assertions enabled. Choose a new directory for the four output tables.

```powershell
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python check_exposure.py --data-root .. --output ../../checks/exposure
```

The reference fit uses a single thread with NumPy 2.3.5. Thread count and the linear algebra library can change the last digits of the least-squares estimates. Compare fitted results to the precision in the article.

The script uses `check_moment_support.py` for header checks, closed three-point rainflow counting and grid spacing. For each of 342 records and each moment channel labeled 80.5 m, the series starts and ends at its first global maximum. Counts include half cycles with weight 0.5 and full cycles with weight 1. The mean and full-range bins include the lower edge and exclude the upper edge. Both channels must reproduce the complete occupied-cell sets.

Each row of X is an occupied mean–range cell, first for My (1,437 rows) and then for Mz (2,570 rows). Each column sums the counts from records sharing one `stratum_id` in `study/inputs/archive/archive_manifest.csv`. The vector y contains the corresponding positive counts in `study/inputs/core/markov_normalized_long.csv`. One multiplier per stratum applies to both channels. Unconstrained least squares minimizes the sum of squared relative residuals over all 4,007 cells by dividing each row of X by its corresponding y and fitting a vector of ones. The fit and all diagnostics use the same cells. The multipliers depend on the selected channels, counting convention and grouping. They do not establish the manufacturer's exposure weights or the physical source elevation.

- `exposure_weights.csv` lists each stratum, its number of records and its fitted multiplier.
- `exposure_cells.csv` includes X in `count_01` through `count_62`. The bin numbers start at one. `relative_error` is the fitted count divided by the supplied count minus one.
- `exposure_damage.csv` compares the two sets of counts for the 144 queries in `study/results/core/queries.csv`. For each cell, divide the product of `EffectiveA` and full range in N m by the knee stress of 45(0.2)^(1/3) MPa to obtain z. The damage per cycle is min(z³, z⁵)/10⁷. The script checks the supplied-count sums against `ReferenceDamage` in `study/results/core/evaluations.csv`.
- `exposure_summary.csv` reports cell errors and the largest absolute relative damage change by channel. `above_005` counts cells with absolute relative residual above 0.005. The fourth-power equivalent range in kN m is the fourth root of the sum of count times range to the fourth power divided by 10⁷. All changes are fractions relative to the supplied counts.

The scaled matrix has rank 62 and all 62 multipliers are positive. The pooled median absolute relative residual is 0.00717%. Two adjacent My cells at mean 42.25 MN m exceed 0.5%. The residuals are −2.003% for E94 (range 4.55 MN m) and +21.419% for F94 (5.85 MN m). The fourth-power equivalent ranges change by −0.00114% for My and −0.00209% for Mz. The largest absolute relative change in damage over the 144 queries is 0.01158%. The primary analysis retains the supplied counts.
