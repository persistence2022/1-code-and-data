# Additional analyses for the fatigue study

Use the parent package environment and leave the input tree intact. Run the parent workflow first to regenerate the study and projection tables. The commands below also work with the supplied tables. The supplemental analyses have separate entry points. Run the Python commands from this directory with assertions enabled and choose new output directories. The examples write the site calculations to `extension/rebuilt` and the other calculations to `checks` beside the data directory. The reference CSV files are in `results`.

| Section and table | Calculation | Reference outputs |
|---|---|---|
| S8.1, S20 | Sample times for a finite set of directions and for a box of coefficients | direction_records.csv, direction_summary.csv |
| S8.2, S21 | Ranking by peak, duration-normalized peak and estimated peak, plus midpoint compression | selection_pairs.csv and printed summaries |
| S8.3, S22–S23 and Fig. S9 | Additional sites, open-record rainflow counts and three nested grids for the initial X3–G04 records | site_summary.csv, expanded.csv, grid_summary.csv, cycle_checks.csv, top_by_design.csv, combined_errors.csv |
| S8.3, S22 A–B | [Paired four-site comparisons and static ties](README_paired_sites.md) | paired_sites.csv, paired_sites_by_design.csv, tied_sites.csv, tie_positions.csv, tie_peaks.csv, tie_summary.csv, tie_grid.csv |
| S8.3, S22 C and S23 | [Seven static loads, both stages and nine X3–G04 grids](README_seven.md) | seven_sites.csv, seven_peaks.csv, seven_summary.csv, seven_grid.csv |
| S8.3, S23 | [Grids for N–G04, X3–G03 and N–G03](README_fixed_record_grid.md) | fixed_record_grid.csv, fixed_record_profiles.csv, fixed_record_locations.csv |
| S8.4, S24 | Common storage budgets and continuous error extrema | budget_summary.csv, budget_extrema.csv, budget_queries.csv, budget_nodes.csv |
| S8.5, S25 | Lower and upper bin edges, uniform within-bin ranges and a separate scale test | resolution_summary.csv, resolution_queries.csv, scale_sensitivity.csv |
| S8.6, S26 | Per-record spans and occupied cells under two endpoint conventions | moment_spans.csv, moment_span_summary.csv, moment_support.csv, moment_support_summary.csv |
| S8.6 | [Joint fit of exposure multipliers](exposure.md) and damage sensitivity | exposure_cells.csv, exposure_weights.csv, exposure_damage.csv, exposure_summary.csv |

## Commands

1. Follow [the spatial analysis instructions](README_sites.md) to regenerate the tables for S8.3. MATLAB and Python share the output directory `rebuilt` by default. Finish those steps before using the regenerated `expanded.csv` in step 2.
2. Run the following commands. For a direct check using the supplied site table, replace the input argument `rebuilt` with `results` in the second command. Channels use the simulation output labels. The program `selection.py` writes `selection_pairs.csv`, `top_by_design.csv` and `scale_sensitivity.csv` to the directory supplied as its last argument. The constants for the scale test are the tabulated equivalent ranges in Supplementary Reference S4, Table A.3, in kN m. The scale test changes every range in one channel by the same factor and holds the weights fixed.

```powershell
python directions.py --data-root .. --output ../../checks/directions
python selection.py .. rebuilt ../../checks/selection
python combined_errors.py --source ../../checks/selection --output ../../checks/selection
python benchmark.py --data-root .. --output ../../checks/budget
python verify_benchmark.py --data-root .. --results ../../checks/budget
python check_moment_spans.py --data-root .. --output ../../checks/spans
python check_moment_support.py --data-root .. --output ../../checks/occupancy
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python check_exposure.py --data-root .. --output ../../checks/exposure
```

3. Run the [site comparisons for panels A and B of Table S22](README_paired_sites.md) after computing the selection tables. The comparison using all tied ends requires an additional static solve and access to the raw histories.
4. Follow the [seven-load analysis](README_seven.md) for panel C of Table S22 and the nine X3–G04 rows of Table S23, then the [fixed-record grid analysis](README_fixed_record_grid.md) for the remaining 18 rows of Table S23. Start from this directory for each analysis.
5. To redraw Fig. S9 from the recomputed tables, place a copy of `../../checks/selection/top_by_design.csv` beside `rebuilt/expanded.csv` and follow the [Fig. S9 instructions](../artwork/README_S09.md).
6. See [the approximation and resolution notes](README_benchmark.md) for the independent numerical checks. Compare counts and identifiers exactly and floating-point results to the precision reported in the tables. The column `Truth` is the four-location maximum in the revised design. `Dexpanded` is the maximum over 18 entries. The ratio `shortfall` uses the latter as its denominator. The comparison with grid maxima is made after cycle counting at fixed locations. The angle grids need not include all 18 candidate angles.

In `combined_errors.csv` the ranking selects either all records or the 86 largest direct peaks per design over four (D4) or 18 (D18) entries. Local errors compare the covariance estimate with D4. Combined errors compare the same estimate with D18. Spatial shortfall is 1 − D4/D18. Under and over counts use strict inequalities at the stated tolerance. UnderWithLocalWithin counts pairs for which the absolute local error is at most that tolerance and the combined error is below its negative.

Each record can recur in 12 designs. Rankings are descriptive and carry no lifetime exposure weights. Occupied cells compare the support of the supplied matrices with the support of cycles counted from the records. The exposure fit quantifies agreement conditional on the grouping and closed-record counting rule. The original cell counts define the 20-year spectra.
