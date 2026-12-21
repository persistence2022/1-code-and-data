# Site selection and angular resolution

These post hoc calculations examine how a reported peak changes when other member locations are considered. All projections use the complete synchronous histories, without sample or spectrum compression. They extend the revised-design calculation at a resistance factor of one. The original four locations remain fixed for comparisons with the other designs.

## Reproduce the tables

The scripts use MATLAB R2024b and Python 3.12 with NumPy and pandas from the parent package. The independent rainflow check requires MATLAB Signal Processing Toolbox. Use the distributed directory structure with `extension` inside `Data and Code`. The parent reproduction entry point and this additional analysis run separately. The latter reads the parent package's inputs and published comparison tables. No separate simulation is needed.

1. In MATLAB, change the working directory to `extension/scripts` and run `build_sites`.
2. In a shell in the same directory, run `python site_damage.py --workers 4` with Python assertions enabled. Use `--workers 1` to reduce memory use.
3. In MATLAB in the same directory, run `check_cycles`.

All three commands write to `extension/rebuilt`. The reference tables are in `extension/results`. For Fig. S9, also run `selection.py` as described in the [additional analyses](README.md) to obtain `top_by_design.csv`. To use other paths, supply the same two directories to each command, as `build_sites(dataRoot,outDir)`, `python site_damage.py --data DATA_ROOT --folder OUTPUT_DIR` and `check_cycles(dataRoot,outDir)`. Here DATA_ROOT is the directory containing `study`, `raw` and `projection`. Choose a separate output directory. If MATLAB has another copy of the analysis functions in its working directory, start a fresh session from the scripts directory.

## Selection and projection

For each of 12 revised designs the original four material locations come from `projection/results/paired_positions.csv`. Each identifies an element, an end and a circumferential angle in radians. The six normal-stress coefficients are recalculated for the revised thicknesses. An additional selection uses two groups (braces and crossbars) and seven load directions (three forces, three moments and bending at 45 degrees). The last direction applies moments of −1/√2 and 1/√2 N m about x and y. The coefficients of the three forces use applied loads of 0.01 N divided by 0.01 N.

Within each group and direction, the absolute nominal normal stress is maximized analytically over the circumference at each finite-element end. Among ends within a relative tolerance of 10⁻⁹ of the largest value, selection proceeds in increasing element number and then end number. The first qualifying end contributes its maximizing angle. Retaining all rules gives 18 entries per design, with possible repetitions. Equal single-action responses need not imply equal responses to a combined history.

Each record supplies Mx, My, Mz, Fx, Fy and Fz in columns 50–55, which carry the station label 87.5 m. The script verifies the record hash, channel labels and units. It places forces before moments and evaluates each stress history in MPa by multiplying the six-component dot product by 10⁻⁶. Rainflow counting treats each record as an open history. Residual half cycles carry weight 0.5. For a full stress range divided by 45(0.2)^(1/3) MPa, denoted z, the damage per cycle is min(z³,z⁵)/10⁷.

## Tables and checks

- `sites.csv` lists the 18 entries for each design. ID 1–4 follows the four original selections. ID 5–11 and 12–18 follow the brace and crossbar rules, respectively. The six coefficients have units Pa/N or Pa/(N m).
- `structural_checks.csv` gives the relative static residual, the maximum original coefficient difference scaled by the largest absolute coefficient at each location, and the error of the 45-degree superposition scaled by the larger absolute bending coefficient.
- `site_damage.csv` contains D01–D18 for every design–record pair. `expanded.csv` reports the maxima D4 and Dexpanded over the first four and all 18 entries. The shortfall is 1 − D4/Dexpanded. The first entry attaining the expanded maximum gives winnerID. The field maxGapAll48 compares all 48 original locations for that record with the direct damage in `projection/results/rank_points.csv`. The script requires agreement within 10⁻⁷ relative error.
- `site_summary.csv` summarizes all 342 records per design and two subsets. The largest 86 values of D4 or Dexpanded define top4 and topExpanded, with file order breaking ties. The column inBothTopSets gives the overlap. The threshold over05 tests a strict shortfall above 0.05. The pooled count N includes repeated use of the same histories in different designs. The columns histories and historiesOver05 count distinct records. No exposure weights are used.
- `x3_end_coefficients.csv` gives the six coefficients for each term in a + b cos(θ) + c sin(θ) at all 1,216 brace and 512 crossbar ends of X3_G04. Coordinates are in metres. Each row represents one element end, even when several ends meet at a node.
- `grid_damage_194.csv`, `grid_damage_150.csv` and `grid_damage_156.csv` contain the damage at each end for 32 equally spaced angles. Column Djj uses θ = 2π jj/32, starting at zero. The nested 8- and 16-angle grids use every fourth and every second column respectively. Each material point has its own stress history and rainflow count. Maxima are taken after calculating damage.
- `grid_summary.csv` gives each grid maximum Dgrid and its location. The gaps are 1 − D4/Dgrid and 1 − Dexpanded/Dgrid. Off-grid angles may occur among the 18 entries. The refinement column gives 1 − Dcoarse/Dfine for consecutive grids and is empty for the coarsest grid.
- `cycle_checks.csv` compares the Python calculations with MATLAB rainflow on all 216 candidate entries per selected record and all 32 angles at the winning element end. Each gap is the maximum absolute relative difference. A tolerance of 10⁻⁸ applies to these checks.

Record 194 (DLC 2.4B) gave the largest four-entry shortfall in top4. Records 150 and 156 (DLC 1.2) are high-damage operating cases in the same design with different yaw angles. These three examples were chosen after inspecting the results. The grids test angular resolution for those records only. Coincident maxima on successive grids do not establish a continuous circumferential maximum. The finite-element calculations cover brace and crossbar ends and exclude local weld stresses, legs and fatigue mechanisms outside the nominal range law.

For Table S22, panel C and the nine X3–G04 records in Table S23, continue with the [seven static loads](README_seven.md). For the other three designs in Table S23, use the [fixed record identifiers](README_fixed_record_grid.md).
