# Circumferential grids for fixed record identifiers

Use MATLAB R2024b and the Python environment for this package. The independent counts use MATLAB Signal Processing Toolbox. All commands below start in `extension`. The default input tables in `results` are `site_damage.csv`, `seven_sites.csv` and `seven_peaks.csv`. To work with newly computed inputs, put those three files in a common directory and pass it as `--sites-dir` to Python and as the third argument to `fixed_record_peaks` in MATLAB.

## Recompute the pointwise damage

In MATLAB, compute the six signed coefficients of the constant, cosine and sine terms around each member end in the revised models.

```matlab
addpath(fullfile(pwd,'scripts'))
dataRoot = fileparts(pwd);
outDir = fullfile(pwd,'rebuilt');
grid_models(dataRoot,outDir)
```

Run the grid search from the command line. Adjust the number of workers to available memory and CPU capacity.

```powershell
python scripts/fixed_record_grid.py --folder rebuilt --workers 4
```

In MATLAB, recalculate all 32 angles at the end controlling each grid and the candidate points selected under seven load directions at both stages.

```matlab
addpath(fullfile(pwd,'scripts'))
fixed_record_peaks(fileparts(pwd),fullfile(pwd,'rebuilt'))
```

## Model and record selection

Each consecutive block of 57 identifiers in the ordered sequence 1–342 contributes its middle record. The six identifiers are 29, 86, 143, 200, 257 and 314. The same records apply to all three models. The `fixed` comparison uses N–G04 and X3–G03. The separate `diagnostic` comparison uses N–G03, selected after inspecting the seven-direction results. N–G03 was the only design with a revised seven-direction deficit above 5% relative to the two-stage union.

The grid uses 32 evenly spaced angles starting at zero. The number of brace and crossbar ends is 1,040 for N–G04, 1,840 for X3–G03 and 1,104 for N–G03. Each fixed point uses the complete six-component history and a resistance factor of one. The program counts cycles at each point before taking the maximum. Every candidate and grid point uses the revised response, including candidates chosen on the reference model.

## Output tables

- `grid_models.csv` lists circumferential coefficients at each end. Its columns use Pa/N for forces and Pa/(N m) for moments. MATLAB regenerates this intermediate file.
- `fixed_record_grid.csv` gives the grid peak `Dgrid`, its location and the peaks of six finite candidate sets. Each column ending in `GapPct` is 100 times one minus the candidate peak divided by `Dgrid`. Gaps are signed. The grid may omit angles selected by the static load cases.
- `fixed_record_profiles.csv` gives damage at the grid-controlling end for all 32 angles. Columns D00 through D31 correspond to multiples of 11.25°.
- `fixed_record_locations.csv` gives the element, end, angle and static selection rule of the revised seven-direction candidate with the highest damage from the MATLAB counts.

| Candidate peak | Selection |
|---|---|
| First7 | Entries D05 to D18 in `site_damage.csv`, one revised end per member group and load direction |
| Peak18 | First7 plus the four archived sites |
| Augmented | Peak18 plus all revised ties under bending at 0° and torsion |
| PeakAll | Augmented plus all reference ties under bending at 0° and torsion |
| Revised7 | All revised ties under seven load directions in both member groups |
| Extended | PeakAll plus the seven-direction ties at both selection stages |

The `D` columns in `site_damage.csv` enumerate candidate entries. The `D` columns in `fixed_record_profiles.csv` enumerate circumferential angles at a single end.
