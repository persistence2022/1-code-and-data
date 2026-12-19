"""Budget-matched approximations and range-resolution sensitivity.

Run with Python 3.12 and the parent package requirements. Output paths must
be empty and external to the distributed data. Ratios are fractions. Here
ranges are in MN m, coefficients in MPa/(MN m) and stresses in MPa.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

KNEE = 45.0 * 0.2**(1.0/3.0)
NK = 1e7


def load(root, name):
    return pd.read_csv(root / "study" / (name + ".csv"), float_precision="round_trip")


def damage(a, r, n):
    z = np.atleast_1d(a)[:, None] * r / KNEE
    return np.sum(n * np.minimum(z**5, z**3), axis=1) / NK


def exact_spectrum(r, n, lo, hi):
    low, high = r <= KNEE / hi, r >= KNEE / lo
    interior = ~(low | high)
    x, y = list(r[interior]), list(n[interior])
    for sel, power in ((low, 5), (high, 3)):
        R, N = r[sel], n[sel]
        if len(R) <= 2:
            x.extend(R)
            y.extend(N)
            continue
        u = (R / R[-1])**power
        theta = (np.average(u, weights=N) - u[0]) / (1.0 - u[0])
        x.extend([R[0], R[-1]])
        y.extend([N.sum() * (1-theta), N.sum() * theta])
    order = np.argsort(x)
    return np.array(x)[order], np.array(y)[order]


def equal_width(r, n, k):
    edges = np.linspace(r.min(), r.max(), k + 1)
    idx = np.searchsorted(edges[1:-1], r, side="right")
    weights = np.bincount(idx, weights=n)
    totals = np.bincount(idx, weights=r*n)
    nonempty = weights > 0
    return totals[nonempty] / weights[nonempty], weights[nonempty]


def adaptive_bins(r, n, center, k):
    """Minimize the within-group squared log-range error at fixed k.

    The objective weights a point by its contribution to center damage.
    The returned bin uses the *cycle*-weighted arithmetic mean, the same
    representative as equal-width binning. No query data enter the fit.
    """
    z = center*r/KNEE
    weight = n * np.minimum(z**5, z**3)
    lr = np.log(r)
    m = len(r)
    cost = np.full((m+1, m+1), np.inf)
    for i in range(m):
        for j in range(i+1, m+1):
            a, w = lr[i:j], weight[i:j]
            mean = (w*a).sum()/w.sum()
            cost[i, j] = (w*(a-mean)**2).sum()
    dp = np.full((k+1, m+1), np.inf)
    cut = np.zeros((k+1, m+1), dtype=int)
    dp[0, 0] = 0.0
    for b in range(1, k+1):
        for j in range(b, m+1):
            v = dp[b-1, :j] + cost[:j, j]
            cut[b, j] = i = np.argmin(v)
            dp[b, j] = v[i]
    groups = []
    j = m
    for b in range(k, 0, -1):
        i = cut[b, j]
        groups.append((np.average(r[i:j], weights=n[i:j]), n[i:j].sum()))
        j = i
    return np.asarray(groups[::-1]).T


def log_candidates(r, n, x, y):
    """All possible extrema for linear interpolation of log D in log a.

    Each smooth piece of the reference is H*a^3+L*a^5. On a table
    segment with log slope s, equality of log slopes has at most one
    isolated solution a^2=(s-3)*H/((5-s)*L). Constant-ratio segments
    need only their endpoints.
    """
    knees = KNEE / r
    events = np.unique(np.r_[x, knees[(knees > x[0]) & (knees < x[-1])]])
    left, right = events[:-1], events[1:]
    mid = np.sqrt(left*right)
    slope = np.diff(np.log(y)) / np.diff(np.log(x))
    s = slope[np.searchsorted(x[1:-1], mid)]
    low = mid[:, None] < knees
    H = np.sum((~low) * n * (r/KNEE)**3, axis=1)
    L = np.sum(low * n * (r/KNEE)**5, axis=1)
    good = (s > 3) & (s < 5) & (H > 0) & (L > 0)
    a = np.zeros(len(mid))
    a[good] = np.sqrt(((s-3)*H)[good] / ((5-s)*L)[good])
    return np.unique(np.r_[events, a[(a > left) & (a < right)]])


def table_damage(a, x, y):
    return np.exp(np.interp(np.log(a), np.log(x), np.log(y)))


def greedy_table(r, n, lo, hi, k):
    """Insert a global absolute relative-error maximizer at each step."""
    x = np.array([lo, hi])
    while len(x) < k:
        y = damage(x, r, n)
        a = log_candidates(r, n, x, y)
        err = np.abs(table_damage(a, x, y)/damage(a, r, n) - 1)
        point = a[np.argmax(err)]
        if point in x:
            raise ArithmeticError("No distinct interpolation knot found")
        x = np.sort(np.r_[x, point])
    return x, damage(x, r, n)


def spread_uniformly(a, r, n, h):
    """Conditional mean damage when each bin is uniformly populated."""
    ll = a[:, None]*(r-h)/KNEE
    uu = a[:, None]*(r+h)/KNEE

    def integral(z):
        return np.minimum(z, 1)**6/6 + (np.maximum(z, 1)**4-1)/4

    return np.sum(n*(integral(uu)-integral(ll))/(uu-ll), axis=1)/NK


def study(root):
    cells = load(root, "inputs/core/markov_normalized_long")
    queries = load(root, "results/core/queries")
    domains = load(root, "results/core/domains")
    metrics, detail, payload, curves, bins, shifts = [], [], [], [], [], []
    for channel in ("My", "Mz"):
        c = cells[cells.Channel == channel]
        q = queries[queries.Channel == channel]
        s = c[c.Cycles > 0].groupby("Range_Nm", sort=True).Cycles.sum()
        r = s.index.to_numpy()/1e6
        n = s.to_numpy()
        d = domains[domains.RepID == channel+"_Domain3"].iloc[0]
        lo, hi = 1e6*d.ALower, 1e6*d.AUpper
        a = q.EffectiveA.to_numpy()*1e6
        eligible = (lo <= a) & (a <= hi)
        aq = a[eligible]
        ref = damage(aq, r, n)
        grid = np.geomspace(lo, hi, 20001)
        reference_grid = damage(grid, r, n)
        exact = exact_spectrum(r, n, lo, hi)
        cap = len(exact[0])
        if cap != d.CoreNodes or 16*(cap+1) != d.CoreBytes:
            raise ValueError("Unexpected byte budget")
        methods = [("Interval", 1, exact), ("Equal_width", 1, equal_width(r, n, cap))]
        for denominator in (1, 2, 4):
            pairs = (cap+1)//denominator
            methods.extend([
                ("Adaptive_bins", denominator, adaptive_bins(r, n, np.sqrt(lo*hi), pairs-1)),
                ("Log_table", denominator, greedy_table(r, n, lo, hi, pairs))])
        for method, div, (x, y) in methods:
            istable = method == "Log_table"
            # All guarded spectra pay explicitly for two interval bounds.
            # The first and last table abscissae already encode them.
            size = 16*(len(x)+int(not istable))
            if size*div > 16*(cap+1) or np.any(y <= 0) or np.any(np.diff(x) <= 0):
                raise ValueError("Invalid payload")
            if not istable and abs(y.sum()/n.sum()-1) > 1e-12:
                raise ValueError("Lost cycles")
            evaluate = table_damage if istable else damage
            if istable:
                candidates = log_candidates(r, n, x, y)
            else:
                knees = KNEE/np.r_[x, r]
                candidates = np.unique(np.r_[lo, hi, knees[(knees > lo) & (knees < hi)]])
            hat = evaluate(aq, x, y)
            err = hat/ref-1
            envelope = evaluate(candidates, x, y)/damage(candidates, r, n)-1
            worst = np.argmax(abs(envelope))
            peak = abs(envelope[worst])
            grid_peak = np.max(abs(evaluate(grid, x, y)/reference_grid-1))
            if max(np.max(abs(err)), grid_peak) > peak + 5e-13:
                raise ValueError("Extremum check failed")
            if method == "Interval" and peak > 1e-12:
                raise ValueError("Unexpected interval-compression error")
            common = dict(Channel=channel, Method=method, BudgetDivisor=div)
            metrics.append(dict(**common, Bytes=size, Nodes=len(x), Queries=len(aq),
                                MaxQueryError=np.max(abs(err)), MedianQueryError=np.median(abs(err)),
                                MinSigned=envelope.min(), MaxSigned=envelope.max(),
                                WorstA=candidates[worst], PeakError=peak, GridPeak=grid_peak,
                                ChangedUnitClass=int(np.sum((hat >= 1) != (ref >= 1)))))
            for name, u, v, w in zip(q.QueryID[eligible], aq, ref, hat):
                detail.append(dict(**common, QueryID=name, A=u, Reference=v, Estimate=w,
                                   SignedError=w/v-1))
            for u, v in zip(x, y):
                payload.append(dict(**common, RangeOrA=u, CountOrDamage=v))
            for u, e in zip(candidates, envelope):
                curves.append(dict(**common, A=u, SignedError=e))

        centers = np.sort(c.Range_Nm.unique())/1e6
        h = centers[0]
        if not np.allclose(centers, h*np.arange(1, 2*len(centers), 2), rtol=2e-14):
            raise ValueError("Unexpected bin spacing")
        nominal = damage(a, r, n)
        lower = damage(a, r-h, n)
        upper = damage(a, r+h, n)
        spread = spread_uniformly(a, r, n, h)
        if np.any(lower > np.minimum(nominal, spread)) or np.any(upper < np.maximum(nominal, spread)):
            raise ValueError("Bin endpoints did not enclose the damage")
        for name, u, v, w, p, z in zip(q.QueryID, a, lower, nominal, upper, spread):
            bins.append(dict(Channel=channel, QueryID=name, A=u, HalfWidth=h, Lower=v,
                             Center=w, Upper=p, UniformWithinBin=z, LowerError=v/w-1,
                             UpperError=p/w-1, UniformError=z/w-1, Ambiguous=int(v < 1 <= p)))
        shifts.append(dict(Channel=channel, Queries=len(a), HalfWidth=h,
                           MinLowerError=min(lower/nominal-1), MaxUpperError=max(upper/nominal-1),
                           MinUniformError=min(spread/nominal-1), MaxUniformError=max(spread/nominal-1),
                           AboveLower=sum(lower >= 1), AboveCenter=sum(nominal >= 1),
                           AboveUpper=sum(upper >= 1), AboveUniform=sum(spread >= 1),
                           Ambiguous=sum((lower < 1) & (upper >= 1))))
    return dict(budget_summary=metrics, budget_queries=detail, budget_nodes=payload,
                budget_extrema=curves, resolution_queries=bins, resolution_summary=shifts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    if out.is_relative_to(args.data_root.resolve()) or (out.exists() and any(out.iterdir())):
        parser.error("Choose an empty output directory outside the data root.")
    results = study(args.data_root)
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in results.items():
        df = pd.DataFrame(rows)
        df.to_csv(out/(name+".csv"), index=False, float_format="%.17g")
        if name.endswith("_summary"):
            print(df.to_string(index=False))


if __name__ == "__main__":
    main()
