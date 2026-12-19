"""Independent checks of the optional interpolation and resolution results.

Run after benchmark.py with --data-root and --results. No files are written.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def check_spread(e, r, n, knee):
    # Split the bin at the knee, then integrate each branch with a Gauss rule
    # exact on polynomials through degree five.
    x, w = np.polynomial.legendre.leggauss(3)
    errors = []
    for q in e.itertuples():
        lo = r - q.HalfWidth
        hi = r + q.HalfWidth
        k = np.clip(knee/q.A, lo, hi)

        def integrate(a, b, order):
            ordinate = (a[:, None]+b[:, None]+(b-a)[:, None]*x)/2
            return ((b-a)/(4*q.HalfWidth))*(((q.A*ordinate/knee)**order) @ w)

        estimate = ((integrate(lo, k, 5)+integrate(k, hi, 3)) @ n)/1e7
        errors.append(abs(estimate/q.UniformWithinBin-1))
    return max(errors)


def check_table(seg, r, n, knee):
    a = seg.RangeOrA.to_numpy()
    v = seg.CountOrDamage.to_numpy()
    bounds = np.unique(np.clip(np.r_[a, knee/r], a.min(), a.max()))

    def relative(t):
        z = t[:, None]*r/knee
        ref = np.where(z < 1, z**5, z**3) @ n/1e7
        j = np.clip(np.searchsorted(a, t)-1, 0, len(a)-2)
        slope = np.log(v[j+1]/v[j])/np.log(a[j+1]/a[j])
        model = v[j]*(t/a[j])**slope
        return model/ref-1

    # On each piece the log ratio is concave in log coefficient.
    # Ternary search recovers the maximum. Minima occur at endpoints.
    lo, hi = bounds[:-1].copy(), bounds[1:].copy()
    for _ in range(50):
        left = lo+(hi-lo)/3
        right = hi-(hi-lo)/3
        keep = relative(left) > relative(right)
        hi[keep] = right[keep]
        lo[~keep] = left[~keep]
    return max(abs(relative(np.r_[bounds, lo, hi])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    args = parser.parse_args()
    cells = read(args.data_root/"study/inputs/core/markov_normalized_long.csv")
    e = read(args.results/"resolution_queries.csv")
    b = read(args.results/"budget_summary.csv")
    nodes = read(args.results/"budget_nodes.csv")
    knee = 45*0.2**(1/3)
    for channel in ("My", "Mz"):
        c = cells[(cells.Channel == channel) & (cells.Cycles > 0)]
        s = c.groupby("Range_Nm").Cycles.sum()
        r, n = s.index.to_numpy()/1e6, s.to_numpy()
        discrepancy = check_spread(e[e.Channel == channel], r, n, knee)
        print(channel, "within-bin relative discrepancy", discrepancy)
        if not discrepancy < 1e-12:
            raise ValueError("Uniform spread check failed")
        tables = b[(b.Channel == channel) & (b.Method == "Log_table")]
        if sorted(tables.BudgetDivisor.tolist()) != [1, 2, 4]:
            raise ValueError("Missing table")
        for t in tables.itertuples():
            seg = nodes[(nodes.Channel == channel) & (nodes.Method == t.Method)
                        & (nodes.BudgetDivisor == t.BudgetDivisor)]
            difference = abs(check_table(seg, r, n, knee) - t.PeakError)
            print(channel, "budget divisor", t.BudgetDivisor, "peak discrepancy", difference)
            if not difference < 1e-12:
                raise ValueError("Interpolation check failed")


if __name__ == "__main__":
    main()
