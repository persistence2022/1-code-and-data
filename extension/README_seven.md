# Spatial coverage under seven static load cases

These calculations examine how the choice of member ends affects the largest nominal fatigue damage in each revised design. Each calculation uses the full six-channel history for a single record at a resistance factor of one. For every candidate, cycle counting and damage accumulation precede maximization across sites. The damage values for different records carry no exposure multipliers.

## Computation

Use the [parent environment](../README.md) and start MATLAB and Python from `extension`. The commands use the published inputs in `results`. Choose an output directory separate from the published tables. The examples use `rebuilt`.

1. In MATLAB, recover the six signed stress coefficients on each revised design for all points selected at either design stage.

```matlab
addpath(fullfile(pwd,'scripts'))
seven_sites(fileparts(pwd),fullfile(pwd,'rebuilt'))
```

2. Run Python with assertions enabled. This step reads `rebuilt/seven_sites.csv`, extracts the 342 records from the raw archive and evaluates both the static selections and the circumferential grids. Adjust `--workers` to the available processors and memory.

```powershell
python scripts/seven_damage.py --folder rebuilt --workers 4
```

To use regenerated inputs, follow the [site analysis](README_sites.md), [selection procedure](README.md) and [two-load tie analysis](README_paired_sites.md). Collect `x3_end_coefficients.csv`, `grid_summary.csv`, `selection_pairs.csv` and `tie_peaks.csv` in the same directory and supply its path with `--inputs`. The MATLAB selection step uses the original `results/sites.csv` to check the representative end and angle under each load.

3. For the nine grid records, compare the Python rainflow sums at the static candidates with MATLAB `rainflow` from Signal Processing Toolbox. The Python step creates `seven_cycle_inputs.csv` in the output directory for this comparison. Its columns follow the row order of `seven_sites.csv`. The MATLAB function returns the number of entries and the largest absolute relative difference per record.

```matlab
gaps = seven_cycles(fileparts(pwd),fullfile(pwd,'rebuilt'))
```

## Static selections

`seven_sites.csv` lists each design (`Geometry`), load and group (`ID`, `rule`), selection stage, element, end, circumferential angle in radians and the six signed coefficients. Forces use Pa/N and moments use Pa/(N m). Stage 1 selects on the original geometry and stage 2 on the revised geometry. Stress recovery for both stages uses the revised member thicknesses at the selected element end and angle.

Within each group, the static cases are Fx, Fy, Fz, Mx, My, Mz and 45° bending in that order. Their IDs are 1–7 for braces and 8–14 for crossbars. The 45° case uses (My − Mx)/√2. Selection retains every element end whose peak absolute normal stress around its circumference is at least (1 − 10⁻⁹) times the group maximum for that load. The rule gives 646 entries at stage 1 and 642 at stage 2 across the 12 designs. Entries may coincide.

## Candidate peaks

`seven_peaks.csv` joins the 4,104 design–record pairs to the [two-load peaks](README_paired_sites.md). A union uses the largest damage over every member of the combined sets.

| Field | Candidate set |
| --- | --- |
| Archived | Four sites archived for the original design |
| FirstBase, FirstRevised | One end per group under My and Mz, selected at stages 1 and 2 respectively |
| TiesBase, TiesRevised | Every tied end under My and Mz at the corresponding stage |
| Peak18 | Archived and the first end per group and load under all seven revised static cases |
| Augmented | Peak18 and TiesRevised |
| PeakAll | Augmented and TiesBase |
| First7 | The first eligible stage 2 end per group and load, giving 14 representatives |
| Last7 | The last eligible stage 2 end per group and load, giving 14 representatives |
| Revised7 | All eligible stage 2 ends for the seven loads |
| Pool7 | PeakAll and Revised7 |
| Extended | Pool7 and all eligible stage 1 ends for the seven loads |
| AddFx, PoolFx | Augmented or PeakAll with the eligible stage 2 Fx ends for both groups |
| D18andFxBrace | Peak18 and the eligible stage 2 Fx brace ends for X3–G04 only |

Order the eligible ends within each group and load by ascending element number, then by ascending end number. First7 takes the first end and Last7 takes the last end in each list. Both use the same revised geometry and load histories. The columns beginning with `First7_`, `Last7_`, `Revised7_` and `Extended_` identify the static selection rule, stage, element, end and angle of a point attaining that peak. Among exactly equal computed damage values, the first entry in ascending order of ID, selection stage, element and end is reported. The label of the selecting load describes the origin of a point. All six loads enter its stress history.

## Ranked comparisons

`seven_summary.csv` contains rows for each selection, reference and candidate. A ranking chooses the 86 largest values per design before combining the designs. Ties in the ranking give precedence to the lower record identifier. D4 ranks by Archived, D18 by Peak18, Rate by Archived divided by record duration in seconds and Extended by the seven-load reference across both stages. The All selection includes every pair. In `seven_peaks.csv` the corresponding ranked selections are marked by `top_D4`, `top_Dexpanded`, `top_rate` and `top_Extended`.

Shortfall equals one minus the candidate peak divided by the reference peak. The fields `above2`, `above5` and `above10` count pairs strictly exceeding the stated percentage. The columns `distinct` and `distinctAbove5` count different record identifiers in the selection and among its exceedances above 5%. The same record can occur in several designs. The median and maximum gaps are percentages over the full selection. Comparisons only use candidates contained in the specified reference.

## Circumferential search in X3–G04

`seven_grid.csv` compares static selections with the largest damage over 32 equally spaced angles at each of the 1,728 brace and crossbar ends, starting at zero. The 55,296 fixed points are evaluated separately for each record. The table gives the winning element, end, angle in degrees and grid peak. Each `GapPct` field is 100 times one minus the indicated peak divided by the grid peak. Differences near zero may change sign under rounding.

The initial records are 194, 150 and 156. Removing these from the 86 records selected by D4 leaves 83. Positions 1, 21, 41, 61, 81 and 83 in ascending record identifier order give the additional records 73, 107, 128, 148, 259 and 275. For the Fx brace comparison, end 2 of element 964 already occurs in Peak18. The other eligible ends are end 2 of elements 968, 1012 and 1016.
