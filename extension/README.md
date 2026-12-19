# Additional analyses for the fatigue study

Use the parent package environment and leave the input tree intact. Run the parent workflow first if you wish to regenerate the original study and projection tables. The commands below also work with the supplied tables. The supplemental analyses have separate entry points. Run the Python commands from this directory with assertions enabled and choose new output directories. The examples use a sibling of the data directory. The reference CSV files are in `results`.

| Section and table | Calculation | Reference outputs |
|---|---|---|
| S8.1, S20 | Sample times for a finite set of directions and for a box of coefficients | direction_records.csv, direction_summary.csv |
| S8.2, S21 | Ranking by peak, duration-normalized peak and estimated peak, plus midpoint compression | selection_pairs.csv and printed summaries |
| S8.3, S22–S23 and Fig. S9 | Additional sites, open-record rainflow counts and three circumferential grids | site_summary.csv, expanded.csv, grid_summary.csv, cycle_checks.csv, top_by_design.csv |
| S8.4, S24 | Common storage budgets and continuous error extrema | budget_summary.csv, budget_extrema.csv, budget_queries.csv, budget_nodes.csv |
| S8.5, S25 | Lower and upper bin edges, uniform within-bin ranges and a separate scale test | resolution_summary.csv, resolution_queries.csv, scale_sensitivity.csv |
| S8.6, S26 | Per-record spans and occupied cells under two endpoint conventions | moment_spans.csv, moment_span_summary.csv, moment_support.csv, moment_support_summary.csv |

## Commands

1. Follow [the spatial analysis instructions](README_sites.md) to regenerate the tables for S8.3. MATLAB and Python share the output directory `rebuilt` by default. Finish those steps before using the regenerated `expanded.csv` in step 2.
2. Run the following commands. For a direct check using the supplied site table, replace the input argument `rebuilt` with `results` in the second command. Channels use the simulation output labels. The constants for the scale test are the tabulated equivalent ranges in Supplementary Reference S8, Table A.3, in kN m. The scale test changes every range in one channel by the same factor and holds the weights fixed.

```powershell
python directions.py --data-root .. --output ../../checks/directions
python selection.py .. rebuilt ../../checks/selection
python benchmark.py --data-root .. --output ../../checks/budget
python verify_benchmark.py --data-root .. --results ../../checks/budget
python check_moment_spans.py --data-root .. --output ../../checks/spans
python check_moment_support.py --data-root .. --output ../../checks/occupancy
```

3. See [the approximation and resolution notes](README_benchmark.md) for the independent numerical checks. Compare counts and identifiers exactly and floating-point results to the precision reported in the tables. The column `Truth` is the four-location maximum in the revised design. `Dexpanded` is the maximum over 18 entries. The ratio `shortfall` uses the latter as its denominator. The comparison with grid maxima is made after cycle counting at fixed locations. The angle grids need not include all 18 candidate angles.

Each record can recur in 12 designs. Rankings are descriptive and carry no lifetime exposure weights. Occupied cells compare the support of the supplied matrices with the support of cycles counted from the records. These files do not reconstruct the manufacturer's 20-year weights or assign physical elevations to the output channels.
