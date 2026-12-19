# Approximations and source matrix resolution

Run from the folder containing `benchmark.py` with Python 3.12 and the parent package requirements. Choose an empty destination outside the distributed data.

```powershell
python benchmark.py --data-root ".." --output "E:\IJF_tests\bench"
```

Inputs relative to the data root are `study/inputs/core/markov_normalized_long.csv` and `study/results/core/{queries,domains}.csv`. The latter two can be taken from the distributed study or from a fresh run with the same folder structure. No MATLAB process is needed once the coefficient intervals and tower queries are available.

The six output tables use fractions for all errors, MN m for ranges, MPa/(MN m) for coefficients and dimensionless damage.

- `budget_summary.csv` gives error envelopes, tower errors, numerical payloads and changes in point classification at unit damage. Each guarded spectrum stores its bounds. The interpolation tables contain their own bounds as the first and last knots. A budget divisor of 2 or 4 indicates one half or one quarter of the space required by interval compression. The equal-width representation may leave bins empty. The table in the main text comparing unguarded alternatives omits its optional guard.
- `budget_queries.csv` lists the 76 bending and 48 torsion requests within the prescribed intervals for each method and budget.
- `budget_nodes.csv` contains ranges and counts for spectra or coefficients and damage for interpolation tables. Bounds for the guarded spectra come from the corresponding factor-three domain.
- `budget_extrema.csv` lists the candidates used to obtain continuous extrema. A separate check evaluates 20,001 logarithmically spaced points. Floating-point errors can make the sampled maximum slightly larger near roundoff. The program rejects a discrepancy above 5 × 10⁻¹³.
- `resolution_queries.csv` and `resolution_summary.csv` cover all 144 requests. The sensitivity calculation assumes the quoted ranges are centers with equally spaced edges. It assigns the given count to the lower edge, the center or the upper edge, or distributes it uniformly across the bin using exact integration of the two powers. No within-bin observations or probabilistic weights are inferred.

Dynamic programming uses the individual contributions to damage at the geometric center as weights in a within-bin squared log-range objective. The representative of a selected bin is the arithmetic mean range weighted by cycle counts. The interpolation table uses greedy insertion at the largest absolute relative error over the interval. No tower query enters either construction. Both approximations use the same source information as interval compression.

The optional independent checks use a three-point Gaussian rule on each part of a bin separated by the knee and a ternary search over each smooth segment of the log interpolant relative to the full damage. Run the check on the new output directory.

```powershell
python verify_benchmark.py --data-root ".." --results "E:\IJF_tests\bench"
```
