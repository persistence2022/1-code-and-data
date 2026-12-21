# Reusing load histories and rainflow spectra for fatigue assessment of wind turbine towers

## Data and code

The repository for this study is [persistence2022/1-code-and-data](https://github.com/persistence2022/1-code-and-data). Clone it with `git clone https://github.com/persistence2022/1-code-and-data.git` or extract the accompanying archive. The root directory contains this README and the MATLAB entry point.

The main workflow below covers the calculations in Supplementary Sections S1–S7. **Run the [additional analyses](extension/README.md) separately** for the finite projection sets, duration and site comparisons, combined peak errors, storage benchmarks, load sensitivity tests and joint exposure fit in Section S8 and Tables S20–S26. The [four-site comparison and tied-end calculations](extension/README_paired_sites.md) give panels A and B of Table S22. The [seven-load analysis](extension/README_seven.md) gives panel C and the X3–G04 rows of Table S23. The [fixed-record grids](extension/README_fixed_record_grid.md) give the other 18 rows of Table S23. The scripts and reference tables for these analyses are in `extension`.

The manufacturer supplied two 20-year range–mean matrices derived from load histories. The model applies the spectra separately at the 87.5 m node. Under the counting and binning conventions of Section S8.6, the closed records labeled 80.5 m reproduce the occupied cells of both matrices. The joint fit estimates a common exposure multiplier per stratum for sensitivity analysis. All reference damage values use the supplied counts. Station labels identify the simulation channels. The six-action analysis uses the synchronous channels labeled 87.5 m.

## Angular searches and sensitivity analyses

Use the [spatial analysis](spatial/README.md) for the 32- and 64-angle searches, fixed-site accumulation, and sample retention in Section S8.7, Tables S27–S28 and Fig. 12. For the channel comparison in Section S8.6 and calibration bounds in Section S8.8 and Table S29, follow the [sensitivity calculations](sensitivity/README.md). Both use the fitted multipliers for their respective exposure comparisons. The six-channel site sums use open records. The moment spectra use records closed at the first maximum.

## Reproduce the analysis

Use MATLAB R2024b and Python 3.12 with the packages in `requirements.txt`. The reference comparisons for rainflow counting use Signal Processing Toolbox. The structural, damage and interval calculations use base MATLAB and Python. The drawing workflow has separate dependencies in [artwork/README.md](artwork/README.md).

Change the MATLAB working directory to the folder containing `RUN_REPRODUCIBILITY.m`. Supply the Python executable on PATH or its full path. The following command creates a new directory outside the package.

```matlab
work = tempname;
report = RUN_REPRODUCIBILITY('all', ...
    'PythonExecutable', 'python', 'WorkRoot', work);
disp(report.reproduction_directory)
```

Use a short, unused working path, with room for the nested output directories. The entry point reads the package and writes to the specified work directory. It re-extracts the loading histories, recomputes 36 structural load cases for 12 section variants, evaluates the 144 tower queries, constructs six perturbations of the calibration spectra and calculates interval extrema and calibration ranks. The archive analysis evaluates 25 coefficient intervals for each of 342 records. The workflow also propagates finite calibration errors, classifies the torsion queries at unit damage and moves each normalized evaluation interval to nine positions. The comparisons cover 187 tables for these analyses. A further 28 tables cover reuse after a change in load projection.

The [projection guide](projection/README.md) describes the six simultaneous forces and moments, signed stress coefficients, sample selection, reweighting of the projected spectra and alternative estimates of damage. This part uses the same 342 histories. The stress projections use channels labeled 87.5 m. The normalized single-channel study uses the bending moment labeled 11.5 m. Both analyses retain the original record identifiers.

The run summary is written to `execution_report.json` in the work directory. Within `report.reproduction_directory`, `results` holds the new estimates and `checks/result_equivalence.csv` reports differences by column. The numerical comparison uses an absolute tolerance of 5 × 10⁻¹⁴ plus 3 × 10⁻¹² times the larger absolute value. The scientific tolerances and the coefficient ranges are specified in [the evaluation design](study/config/evaluation_protocol.txt). The supplementary calculations are in the `supplement` directory of the run.

## Inputs

| Location | Scientific content |
|---|---|
| `raw/histories` | 35 ZIP archives containing 342 time histories from the load simulations. Each file retains the channel labels, units and all 55 numeric columns. The first line gives the file name in place of the original machine path. |
| `raw/original_file_manifest.csv` | Run number, volume, member name, byte count, SHA-256 of the distributed record and SHA-256 of the original content after the first line. |
| `raw/load_analysis_manifest.csv` | Design load case (DLC) label, yaw, wind speed, seed where applicable, duration and sample count. The row order defines the run numbers. |
| `study/inputs/core/markov_normalized_long.csv` | Two 128 × 128 mean–range matrices for the 20-year interface spectra, including zero cells. Each row gives the channel, bin indices, source cell, mean, full range, half range and cycle count. The analysis uses full moment ranges in N m. |
| `study/inputs/core/development_queries.csv` | Calibration coefficients. The fitting subset has PrimaryTraining = 1 and GammaM = 1. |
| `study/inputs/core/prior_screen_queries.csv` | Earlier section responses used to choose the principal interval width and to compare controlling locations. |
| `study/inputs/geometry` | Member connectivity, sections, supports, joint data, reference configurations and variant definitions for the two tower topologies. |
| `study/inputs/archive` | Interleaved binary time and moment values, byte offsets, record definitions and loading strata. |
| `study/inputs/efficiency` | Spectra, interval bounds, retained nodes, queries and fatigue parameters used by the indexing comparisons. The entry point rebuilds these inputs. |

The binary file `archive_my_timehistories.f64le` contains IEEE 754 little-endian float64 pairs (time in s, moment about the y axis in N m). The first pair of a record begins at `offset_bytes` in `archive_manifest.csv`. Read `data_rows` consecutive pairs. Columns 1 and 9 of each time history provide the time and the moment labeled 11.5 m, sampled every 0.05 s. The archive calculations use normalized spectra and equal record or stratum weights as specified for each summary. The tower queries use the two interface matrices and the stresses from separate unit moments of 1 N m at 87.5 m.

## Methods and results

| Location | Content |
|---|---|
| `study/code`, `study/config` | MATLAB functions, independent Python calculations, fatigue parameters and evaluation design. |
| `study/results/geometry` | Displacements, actions, reactions, strain energy, stress transfer and controlling locations. For proportional linear elastic loading, ExternalWork_J is one half of the force–displacement product. |
| `study/results/core` | Pooled spectra, calibration fits, interval representations, queries, damage errors, coverage and interval sensitivity. CoreBytes counts numerical storage for the selected representation. ResidentBytes includes the specified fallback. The prefix array starts with zero and the suffix array ends with zero before tail contributions are added. The tabular prefix export lists the positive ranges. |
| `study/results/envelopes` | Endpoints and knee crossings, signed error extrema, calibration bands, constraint ranks, coefficient placements, perturbation curves and exact intervals for the two-extreme construction. |
| `study/results/theory_controls`, `study/checks/science` | Analytical examples, constraint functions and nonnegative reweightings on fixed supports. |
| `study/results/archive/full` | Record-level spectra, domain summaries, query values and aggregates by load case and stratum. |
| `study/results/efficiency` | Numeric storage, agreement across query methods, measured times and paired summaries. |
| `study/figure_data/data` | Structural responses and matched comparisons used by the plotting modules. |
| `projection/code`, `projection/results` | Projection calculations and numerical tables for Figs. 1a, 4 and 5, Tables 3 and S16–S19 and the single-threshold calculation. |
| `tools` | Run preparation, supplementary aggregation and independent checks. |

### Numerical sources for the tables

The paths below start in `study`. Tables 1 and 2 describe the inputs above and the conditions in `config/config.json`, `config/evaluation_protocol.txt` and `code/archive/archive_config.json`. The structural model has two lattice families and six sets of section thicknesses. The 144 damage calculations combine 12 variants, three load directions, two member groups and two resistance factors.

| Table | Data or calculation |
|---|---|
| 3 | `../projection/results/sample_groups.csv` and `../projection/results/joint_response.csv`. Sum retained rows over all design–record pairs before dividing by their total sample count. Use absolute relative error of the largest damage among four candidates. |
| 4 | `results/core/domains.csv`, `results/core/nodes.csv` and `results/efficiency/payload.csv`. Count eight bytes per binary64 value, including scalars. |
| 5 | `results/diagnostics/interval_decisions.csv` and `results/diagnostics/interval_decision_queries.csv`. The classes use both endpoints of each torsion request. |
| S1 | `code/validation/analytical_curves.py`, `code/validation/run_analytical_fixtures.m` and the structural, archive and timing comparisons below. |
| S2 | `results/core/source_qc.csv`, `inputs/archive/archive_manifest.csv` and `results/geometry/new_queries.csv`. |
| S3 | `inputs/geometry/section_variant_catalog.json` and the design and model files for each variant. |
| S4 | `figure_data/data/F05_verification.csv`. Take the largest residual across the three load cases of each variant. |
| S5 | `figure_data/data/F09_positive_ordering.csv` and `results/core/evaluations.csv`. Calculate the quantiles by interpolating at rank p(n−1) starting from zero. |
| S6 | `results/core/combined_domain_summary.csv` and `results/core/uncertainty.csv`. Use one acceptance decision per query, width and half-width. |
| S7 | `checks/science/competing_explanations_summary.csv` and the associated node and curve tables. |
| S8 | `results/archive/full/record_qc.csv`. Group by DLC label and give each record equal weight. |
| S9 | `results/archive/full/overall_domain_summary.csv` and `results/archive/full/domain_summary.csv`. |
| S10 | `results/envelopes/envelopes.csv`. Use the equal-width approximations and multiply the signed errors by 100. |
| S11 | `code/efficiency/run_efficiency.m`, `results/efficiency/numerical_consistency.csv` and `code/efficiency/independent_efficiency_check.py`. |
| S12 | `results/efficiency/known_144_query_summary.csv` and `results/efficiency/repeat/known_144_query_summary.csv`. Use `results/efficiency/paired_primary_contrasts.csv` and its counterpart in `repeat` for the ratios. |
| S13 | `results/diagnostics/decisions.csv` and `results/diagnostics/decision_queries.csv`. The critical coefficient is reported in MPa/(MN m). |
| S14 | `results/diagnostics/scale_summary.csv` and `results/diagnostics/scale_records.csv`. Compute the low-stress and crossing contributions record by record before summarizing them. |
| S15 | `results/efficiency/first_batch_ratios.csv` and `results/efficiency/repeat/first_batch_ratios.csv`. |
| S16 | `../projection/results/joint_response.csv`, `sample_groups.csv`, `sample_records.csv` and `retention_bytes.csv`. The two compression operations have distinct denominators. |
| S17 | `../projection/results/hybrid_limits.csv`, `hybrid_effect.csv`, `hybrid_peak.csv` and `baseline_peak.csv`. |
| S18 | `../projection/results/rank_summary.csv`, `ranks.csv`, `branch_diagnostics.csv` and `residuals.csv`. |
| S19 | `../projection/results/six_effect.csv` and `six_damages.csv`. |

### Calibration, classification and loading-scale analyses

`study/code/run_diagnostics.m` writes twelve tables under `results/diagnostics`. The independent calculation in `study/code/validation/diagnostics.py` uses the same scientific inputs. It checks 512 rational examples of the calibration bound, a three-crossing counterexample and the numerical results. The MATLAB tests cover both orderings of the exponents, including the cases of zero and one crossing. In the counterexample the total and low-stress damage match at both ends, yet the damage differs at the middle crossing. The file `checks/diagnostic_verification.json` in the new analysis directory contains the results of these tests.

- **Calibration.** `conditioning.csv` gives the dimensionless singular value ratios, residuals and amplification factors for 11 layouts. `SingletonBand` is zero for the original bending layout and runs from one to ten for torsion. `weight_directions.csv` gives the relative change in each weight. In `crossing_bounds.csv`, the selected calibration coefficient has no other crossing between it and the listed knee. The smaller of the two factors applies when both adjacent endpoints qualify. The field `BranchResidual` denotes the largest absolute total or low-branch residual divided, at each calibration point, by the reference total. `GainBound` times this residual bounds the maximum relative damage error.
- **Request intervals.** `requests.csv` lists the 468 intervals that pass the prescribed bounds at width factor three. `sign_changes.csv` summarizes the cases where the lower endpoint, center and upper endpoint all have the same strict sign and an interior point has the opposite sign. `torsion_detail.csv` gives the N–G01 brace example. A coefficient in MPa/(N m) is multiplied by one million for plotting in MPa/(MN m). Errors are fractions unless explicitly given in percent.
- **Threshold.** `decision_queries.csv` and `decisions.csv` cover eight representations of the 48 separate torsion queries. The signed error bounds for each representation use both spectra and the full prescribed interval. `CheckFull` counts queries that the bounds alone cannot classify at unit damage. The three-range point fits, 65 occupied bins and 67 retained ranges have different storage costs.
- **Interval classification.** `interval_decision_queries.csv` gives the two coefficients, the four damage values and the classification at each step. The values 0, 1 and 2 mean below one throughout, spanning the threshold and at least one throughout, respectively. A value of −1 in ScreenClass calls for the full spectrum. FinalClass includes those calculations. `interval_decisions.csv` reports counts by method and relative half-width for the same tower cases. Independent checks use the two critical coefficients and 50-digit arithmetic. The full-spectrum and fitted coefficients at unit damage provide a second classification of each pair of endpoints. The error bounds are checked independently by dividing the fitted damage by the extreme damage ratios.
- **Spectrum scale.** `scale_records.csv` has one row per record and reference range. `scale_summary.csv` gives the summaries over the 342 records at each position. The 95,418 evaluations include 10,602 already present in the original 25 intervals. Moving the reference range with fixed normalized coefficients changes which cycles cross the knee. The resulting differences describe the same simulated spectra at different positions along their response curves.
- **Contributions to the cubic error.** In the same two files, LowDeficit and CrossingDeficit are fractions of the cubic prediction at half the central coefficient. They come from ranges below the knee at the center and from ranges that change branch on the way to the lower endpoint. A cycle at the knee belongs to the high-stress branch at the center. TotalDeficit is the sum of the two contributions within each record. Dividing this sum by one minus the sum converts it to the relative error with respect to two-slope damage. CrossingLarger counts records for which the second contribution is larger. LowAboveHalf and TotalAboveHalf count strict exceedances of 0.5. The verification program recomputes these contributions by summing cycle damage directly at the center and at each of the 16 coefficient values up to and including the center.


### Interpreting the tail calculations

In `study/results/envelopes/tail_intervals.csv`, the columns `Lower` and `Upper` describe the prescribed interval. `ExactLower` and `ExactUpper` delimit the largest connected interval of equality containing that interval. A lower limit of zero denotes all positive coefficients up to the upper bound. `FirstHighKnee` and `IsolatedEquality` are defined when the upper tail has at least three ranges. Coefficients are in MPa/(N m). Signed errors are fractions. The suffixes 0, 2, 5 and 10 give relative half-widths in percent. `Accepted` refers to the prescribed interval and `Exact` to the interval derived from the changed weights. For an individual query, select its channel, `Method = Domain`, `Policy = direct` and the specified factor in `study/results/core/evaluations.csv`. The ratio of `Damage` to `ReferenceDamage` minus one gives the signed error without fallback. The main coverage and timing comparisons use the prescribed bounds.

For the 12 channel and width combinations, `study/code/tail_extension.m` locates isolated zeros by linear interpolation of the scaled high-tail damage difference between successive knee crossings. `study/code/validation/envelopes.py` reconstructs both spectra from the range and mean cells in 50-digit arithmetic, identifies the closest crossings with changed weights and finds each isolated zero by 144 bisection steps on the full damage difference.

### Timing measurements

The analysis aggregates two sessions of 21 paired repetitions each. The files `query_timings.csv` and `construction_timings.csv` in `study/results/efficiency` contain the first session. The corresponding files in its `repeat` subdirectory contain the second. Each session comprises 4,998 query timings and 294 construction timings with two MATLAB computational threads. Ratios are formed within repetitions before taking percentiles.

For each channel and in-range batch size, `first_batch_ratios.csv` gives the time for full summation divided by that for the full index, with one construction included on each side. The two costs were measured in separate blocks. Each estimate sums the per-call construction and evaluation times at the same repetition number. MinAlignedRatio and MaxAlignedRatio bound this ratio over all 21 × 21 combinations of the two blocks. Methods remain paired within each block. These extremes assess the effect of block alignment. The sample size for the quantiles remains 21.

To measure local execution times, use a separate copy of the generated analysis directory. The following command writes new measurements to that copy. Execution times depend on the hardware and software environment.

```matlab
trial = tempname;
copyfile(report.reproduction_directory, trial);
addpath(fullfile(trial, 'code', 'efficiency'));
run_efficiency('benchmark', trial);
```

## Drawings

The [panel map](artwork/Panel_sources.csv) gives the data and the plotting function for each panel of Figs. 1–12, Figs. S1–S9 and the graphical abstract. Follow the [drawing instructions](artwork/README.md) to generate editable PowerPoint, MATLAB and Illustrator files and vector exports. The drawing program accepts the distributed study tables or the directory returned by the analysis entry point. Figs. 1 and 12 and the graphical abstract use `spatial/results`. Fig. S9 uses `extension/results`. See the [Fig. S9 instructions](artwork/README_S09.md) for drawing from recomputed spatial tables.
