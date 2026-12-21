
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
KNEE_CUBED = F(45**3, 5)
LAYOUTS = (("Crossings", 0), ("Linear", 9), ("Log", 9), ("Crossings", 9))


def read_torsion(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return [r for r in csv.DictReader(f) if r["Channel"] == "Mz"]


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def det(x, y):
    return x**3 * y**5 - y**3 * x**5


def candidates(v, n, band, tail):
    count, third, fifth = [
        sum(n[i] * v[i]**m for i in band) for m in (0, 3, 5)
    ]
    x, y, z = [v[i] for i in tail]
    cofactor = (det(y, z), det(z, x), det(x, y))
    adjust = [d / sum(cofactor) for d in cofactor]
    for i, j in combinations(band, 2):
        x, y = v[i], v[j]
        p = (third * y**5 - fifth * y**3) / det(x, y)
        q = (fifth * x**3 - third * x**5) / det(x, y)
        if min(p, q) < 0:
            continue
        f = n.copy()
        for k in band:
            f[k] = F(0)
        f[i], f[j] = p, q
        for k, scale in zip(tail, adjust):
            f[k] += (count - p - q) * scale
        if min(f) < 0:
            raise ValueError("Count compensation failed for a feasible vertex")
        for m in (0, 3, 5):
            if sum((f[k] - n[k]) * v[k]**m for k in band + tail) != 0:
                raise ArithmeticError("Count or moment mismatch")
        yield f


def envelope(v, n, design, added, points):
    meta = dict(design=design, added=added)
    crossings = [KNEE_CUBED / r**3 for r in v]
    targets = [a**3 for a in points]
    tail = [v.index(F(r)) for r in ("0.09", "1.89", "7.29")]
    if (sorted(set(targets)) != targets or set(crossings) & set(targets)
            or min(crossings[i] for i in tail) <= targets[-1]):
        raise ValueError("Unexpected calibration points or tail ranges")

    detail = []
    best_error = F(0)
    best_weights = n
    free = vertex_count = 0
    for number, (low, high) in enumerate(zip(targets, targets[1:]), 1):
        band = [i for i, c in enumerate(crossings) if low < c < high]
        free += max(0, len(band) - 2)
        alternatives = [n]
        if len(band) > 2:
            vertices = list(candidates(v, n, band, tail))
            if not vertices:
                raise ValueError("No feasible band vertices")
            vertex_count += len(vertices)
            alternatives.extend(vertices)

        for i in reversed(band):
            factors = [min((r / v[i])**3, (r / v[i])**5) for r in v]
            base = sum(w * b for w, b in zip(n, factors))
            errors = []
            for f in alternatives:
                err = sum((f[k] - n[k]) * factors[k] for k in band + tail) / base
                errors.append(err)
                if abs(err) > abs(best_error):
                    best_error = err
                    best_weights = f
            detail.append(dict(
                **meta, band=number, band_size=len(band), range_MNm=float(v[i]),
                coefficient_MPa_per_MNm=float(crossings[i]) ** (1 / 3),
                min_error_pct=float(100 * min(errors)),
                max_error_pct=float(100 * max(errors))
            ))

    if len(detail) != 19:
        raise ValueError("Unexpected number of interior crossings")
    summary = dict(
        **meta, calibrations=len(points), interior_ranges=len(detail),
        interior_freedoms=free, vertices_in_bands_of_three_or_more=vertex_count,
        max_abs_error_pct=float(100 * abs(best_error)),
        max_abs_error_floor20_pct=float(80 * abs(best_error))
    )
    weights = [
        dict(**meta, range_MNm=float(r), original_count=float(w),
             extremal_count=float(f))
        for r, w, f in zip(v, n, best_weights)
    ]
    return summary, detail, weights


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=HERE.parent)
    cli.add_argument("--output", type=Path, default=HERE / "rebuilt")
    args = cli.parse_args()
    source = args.data / "study/results"
    spectrum = read_torsion(source / "core/spectra.csv")
    placements = read_torsion(source / "envelopes/placements.csv")
    v = [F(r["Range"]) / 1_000_000 for r in spectrum]
    n = [F(r["Count"]) for r in spectrum]
    if v != sorted(set(v)) or min(n) <= 0 or len(v) != 80:
        raise ValueError("Expected the 80 positive torsion bins in ascending order")
    summaries, events, spectra = [], [], []
    for name, num in LAYOUTS:
        points = [
            F(p["Coefficient"]) * 1_000_000 for p in placements
            if p["Design"] == name and int(p["Added"]) == num
        ]
        if len(points) != 2 + num:
            raise ValueError("Incomplete calibration layout")
        summary, detail, weights = envelope(v, n, name, num, points)
        summaries.append(summary)
        events.extend(detail)
        spectra.extend(weights)

    args.output.mkdir(exist_ok=True, parents=True)
    save(args.output / "calibration_summary.csv", summaries)
    save(args.output / "calibration_crossings.csv", events)
    save(args.output / "calibration_weights.csv", spectra)


if __name__ == "__main__":
    main()

