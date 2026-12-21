# Angular searches and fixed-site damage

The angular study uses the six synchronous load channels labeled 87.5 m, all 342 open records and the resistance factor of one. The calculations preserve the location of each stress history throughout counting and accumulation. The two separate 20-year marginal spectra enter only through the fitted weights used in one sensitivity analysis.

## Reproduction

Run the commands below from the repository root. Python 3.12 with the packages in `requirements.txt` suffices for the calculation from the distributed end coefficients. The complete analysis includes 8,643,024 stress histories. The compiled four-point method is substantially faster than the direct Python three-point method.

Use these commands in Windows PowerShell with the 64-bit .NET Framework C# compiler. The program builds the four-point counter in a temporary subdirectory of the output directory.

```powershell
$compiler = Join-Path $env:WINDIR 'Microsoft.NET\Framework64\v4.0.30319\csc.exe'
python spatial/spatial_analysis.py --workers 12 --csc $compiler
python spatial/check_controls.py --folder spatial/rebuilt
```

The pure Python alternative uses the three-point counter from `extension/scripts/site_damage.py`. Both methods use full cycles for closed excursions and half cycles along the final residue.

```bash
python spatial/spatial_analysis.py --workers 4
```

The calculation reads `spatial/results/end_coefficients.csv` by default. To regenerate the coefficients from the two sets of structural models in MATLAB R2024b, run the following from the repository root.

```matlab
addpath('spatial')
end_coefficients(pwd,fullfile(pwd,'spatial','rebuilt'))
```

Pass `--coefficients spatial/rebuilt/end_coefficients.csv` to both Python programs to use this file. The analysis writes CSV tables in `spatial/rebuilt` unless an alternative `--output` directory is supplied. Use `--folder` to specify the tables for the independent check. The check repeats the calculation with the three-point counter at all controlling angles for which the two-stage pool falls more than 5% below the expanded peak. This covers both the individual records and the three fixed-site accumulation rules on the 64-angle grid.

## Sites and load histories

The input tables `extension/results/seven_sites.csv` and `sites.csv` define the static selections. Combine both stages of the seven-load ties with the first four archived positions of each design. The first revised entry per load and group is already in the revised ties. The combined list has 1,336 entries, including duplicates, at 374 distinct combinations of design, element and end. The revised ties alone cover 354 such combinations. The 32- and 64-angle searches add equally spaced angles from zero up to but excluding 360 degrees at each retained end. Every comparison also retains the corresponding static angles.

`end_coefficients.csv` gives the response at each end for the original model (phase 1) and resized model (phase 2). The stress coefficient at angle θ for each force or moment component is a + b cos θ + c sin θ. Units are Pa/N for forces and Pa/(N m) for moments. The six load cases use 0.01 N or 1 N m and are normalized to unit load. Each candidate stress history uses phase 2 coefficients, including at locations originally selected using phase 1. The end coordinates are the coordinates of the structural node, in metres.

`calculate.py` reads the raw histories with the input routine in `extension/scripts/site_damage.py`. The four-point counter normalizes the stress by the knee stress of 45 × 0.2^(1/3) MPa. For each full cycle of normalized range x it adds x³ min(1, x²) / 10⁷. Both counters remove consecutive equal stresses before testing reversals.

## Tables in results

- `records_grid_32.csv` and `records_grid_64.csv` give 342 record peaks per design. Fields `top_pool` and `top_D4` identify the highest 86 records within each design ranked by the two-stage static pool and the four archived positions, respectively. Record numbers match `raw/original_file_manifest.csv`.
- `fixed_grid_32.csv` and `fixed_grid_64.csv` first sum weighted damage across all records at each fixed location, then select the largest sum. Equal uses one per record. Rate uses the inverse duration in seconds, yielding a sum of damage rates in s⁻¹. Transfer uses the stratum multipliers from `extension/results/exposure_weights.csv` and the assignments from `selection_pairs.csv`. These multipliers were fitted to the two marginal matrices using closed records labeled 80.5 m. Their use here on open six-channel records labeled 87.5 m is a sensitivity scenario. No rule divides the totals by the number of records.
- In both sets of tables, `pool` is the two-stage peak at the static angles and `union` includes the grid. Each gap equals one minus the candidate value divided by the relevant reference. The fields `gap_pool`, `gap_revised` and `gap_rev_grid` compare the two-stage static pool, revised ties at static angles and revised ties including their grid angles with the two-stage union. The fields ending in `_static` compare revised ties, first or last revised entries with the two-stage static pool. First and last follow ascending element and end numbers within each load and member group. `upper_excess` is the weighted sum of record peaks divided by the fixed-site peak, minus one, for the two-stage static pool. All ratios and gaps are fractions. Multiply by 100 for percent.
- Fields with the prefix `grid_` identify the maximum on the equally spaced angular grid alone. An original static angle can give a higher value. For the fixed-site totals, `grid_winner` is true when the grid maximum equals or exceeds the static maximum. Numerically tied locations can exchange order across implementations.
- `profiles.csv` gives the 64-angle profiles in X3–G02 for record 195 and the three fixed-site scenarios. Each profile traces one controlling end at all angles. The `pool` and `maximum` values are taken across the entire corresponding candidate set.
- `archive_counts.csv` and `site_archive.csv` give record-level retained sample counts and their totals for the four archived locations, the revised ties and the two-stage pool, all at their static angles. Each interval uses the componentwise bounds on the two influence vectors at the same end and angle. The half-width includes a rounding allowance of 64 machine epsilons times the larger absolute coefficient. Retain both endpoints and every internal sample unless the two adjacent increments have the same strict sign throughout each box. Pooled adds the 12 separate archive sizes and sample counts. Shared takes the union of retained times across all designs for each record. The rates measure rows of synchronous samples and exclude indexing overhead.
