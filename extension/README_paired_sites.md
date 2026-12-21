# Paired site selections and tied static peaks

## Table S22, panel A

Run the following command from `extension` with the supplied tables and Python assertions enabled.

```powershell
python paired_sites.py --data-root .. --sites results --selection results --output ../../checks/paired
```

To use regenerated tables, follow the [site calculations](README_sites.md) and [ranking procedure](README.md). Then run

```powershell
python paired_sites.py --data-root .. --sites rebuilt --selection ../../checks/selection --output ../../checks/paired
```

## Locations and damage

Each comparison uses the same revised design, complete six-channel record and resistance factor of one. For braces and crossbars separately, the two static selection loads are My and Mz. The original set retains the four locations archived for the baseline design in `paired_positions.csv`. The reselected set uses the revised design and the first element end within a relative tolerance of 10⁻⁹ of the peak for each group and load. Equal static peaks can give different damage under a combined history.

The script reads `sites.csv` and `site_damage.csv` from the directory given by `--sites`. It takes maxima after cycle counting at each fixed material location.

| Quantity | Entries in each design |
|---|---|
| Original peak D4 | D01–D04 |
| Reselected peak | D09, D10, D16, D17 |
| Union peak | Larger of the two four-site peaks |
| Reference peak D18 | Maximum across D01–D18 |

The column named `D18` in `site_damage.csv` holds the damage at entry 18. The reference peak is `Dexpanded` in `selection_pairs.csv`. Entries may coincide. For each set the shortfall is one minus its peak divided by the reference peak.

## Output tables

`paired_sites.csv` reports pooled and topology-specific results. The rankings select the 86 largest values per design by D4, D18 or D4 divided by record duration in seconds. The script checks membership against `selection_pairs.csv` in the directory given by `--selection`. Both four-site sets and their union use the same records within each ranking. The rows marked `All` in the ranking column include all 342 records per design. `paired_sites_by_design.csv` gives the results for the D4 ranking by design.

A count refers to design–record pairs unless the column ends in `RecordIDs`, which counts distinct records. `OriginalOnly` and `ReselectedOnly` count shortfalls strictly above 5% for just the indicated set. `Both` counts pairs above 5% for both sets and hence for their union. `Neither` counts the remaining pairs. Columns ending in `Pct` give shortfalls in percent across all pairs in the row. Each record can occur in multiple designs. Counts carry no exposure weights.

## Table S22, panel B

Use MATLAB from the `extension` directory to collect all element ends within the relative tolerance of 10⁻⁹ under My or Mz, separately for braces and crossbars. The two selection stages are the original design (1) and the revised design (2). At each stage the point on the circumference is the one maximizing the absolute nominal stress at that end. All six stress coefficients used for damage come from the revised model, including for points selected at stage 1.

```matlab
addpath(fullfile(pwd,'scripts'))
tied_sites(fileparts(pwd),fullfile(pwd,'rebuilt'))
```

From the same `extension` directory, run the following command with Python. It reads `rebuilt/tied_sites.csv`, the raw archive and the supplied site and ranking tables. The number of processes can be adjusted with `--workers`. To use regenerated tables, place `site_damage.csv`, `grid_summary.csv` and `selection_pairs.csv` together in a directory and add its path after `--inputs`.

```powershell
python scripts/tied_damage.py --folder rebuilt --workers 4
```

The MATLAB table contains 432 entries, with 12 per N design and 24 per X3 design at each stage. Each row has one selection rule, element number, end, angle in radians and six signed stress coefficients in Pa/N or Pa/(N m). Within each group and load the first eligible end is the one with the lowest element number and then the lowest end number.

- `tie_positions.csv` gives the number of eligible ends at each stage. The two indicators compare the first eligible stage 1 end with the archived end and the first eligible stage 2 end, respectively. The angular difference is defined only for a common end.
- `tie_peaks.csv` contains the maximum Miner damage for each subset after evaluating the complete history at each site. The rate is archived peak damage divided by record duration in seconds.
- `tie_summary.csv` groups results by ranking, topology and reference. The ranking selects 86 records within each design before pooling. The All ranking includes every record. Entries ending in Above5 count pairs with a shortfall strictly greater than 5% relative to the indicated reference. BaseOnly and RevisedOnly compare the two first-end selections. MaxAugmentedPct is the largest percentage shortfall of the augmented set.

| Column | Sites contributing to the peak |
|---|---|
| Archived | Four archived locations |
| FirstBase, FirstRevised | First eligible end per member group and load at stages 1 and 2, respectively |
| TiesBase, TiesRevised | Every eligible end at stages 1 and 2, respectively |
| ArchivedUnion | Archived and FirstRevised |
| FirstUnion, TiesUnion | Both first-end sets or both complete sets of ties |
| Peak18 | Four archived sites and 14 revised selections |
| Peak22 | Peak18 and FirstBase |
| Augmented | Peak18 and TiesRevised |
| PeakAll | Peak18 and all eligible My and Mz ends from both stages |

Panel B uses PeakAll as the denominator. Its columns correspond to All, Archived, Peak18 and Rate in the Order field with Topology set to All. The 22-entry comparison uses Peak22. All sets are finite and may contain repeated points. The independent grid calculation in Table S23 supplies the reference for `tie_grid.csv`. Each percentage gap is 100 times one minus the ratio of the indicated candidate peak to the maximum over the 32-angle grid.

For Table S22, panel C and the nine X3–G04 records in Table S23, continue with the [seven static loads](README_seven.md). For the other three designs in Table S23, use the [fixed record identifiers](README_fixed_record_grid.md).
