
from __future__ import annotations

import argparse
import hashlib
import io
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
KNEE_MPA = 45 * (2e6 / 1e7) ** (1 / 3)
N_KNEE = 10_000_000


def damage(spectrum, a):
    def term(r, n):
        ratio = a * r / KNEE_MPA
        return n * min(ratio**3, ratio**5)

    return math.fsum(term(r, n) for r, n in spectrum.items()) / N_KNEE


def equivalent(spectrum):
    return (math.fsum(n * r**4 for r, n in spectrum.items()) / N_KNEE)**0.25 / 1000


def recover(data, support):
    read = support.read_csv
    matrix = read(data / "study/inputs/core/markov_normalized_long.csv")
    spectra = defaultdict(Counter)
    grids = {}
    for channel in support.CHANNELS:
        rows = [r for r in matrix if r["Channel"] == channel]
        left, width, bins, deviation = support.grid(rows, "Range")
        if left != 0 or deviation != 0:
            raise ValueError(f"Unexpected range grid for {channel}")
        grids[channel] = (width, bins)
        for r in rows:
            count = float(r["Cycles"])
            if count > 0:
                spectra["Supplied", channel][float(r["Range_Nm"])] += count

    strata = read(data / "extension/results/exposure_weights.csv")
    weights = {int(s["stratum_id"]): float(s["multiplier"]) for s in strata}
    runs = read(data / "study/inputs/archive/archive_manifest.csv")
    frequencies = Counter(int(r["stratum_id"]) for r in runs)
    if len(runs) != 342 or frequencies != {
        int(s["stratum_id"]): int(s["records"]) for s in strata
    }:
        raise ValueError("The fitted strata do not correspond to the records")

    for r in runs:
        archive, name = r["path"].rsplit("/", 1)
        weight = weights[int(r["stratum_id"])]
        if name != r["file"] or not (0 <= weight < math.inf):
            raise ValueError(f"Inconsistent record {name}")
        with ZipFile(data / "raw" / archive) as z:
            raw = z.read(name)
        if hashlib.sha256(raw).hexdigest() != r["sha256"]:
            raise ValueError(f"Unexpected record content for {name}")
        channels = support.read_channels(io.BytesIO(raw), int(r["data_rows"]))
        for key, history in channels.items():
            width, bins = grids[key[1]]
            for full_range, _, multiplicity in support.cycles(history, "closed"):
                if full_range <= 0:
                    continue
                j = math.floor(full_range / width)
                if not 0 <= j < bins:
                    raise ValueError(f"Range outside the supplied grid for {name}")
                centre = (j + 0.5) * width
                spectra[key][centre] += weight * multiplicity
    return spectra


def tabulate(data, spectra, support):
    queries = support.read_csv(data / "study/results/core/queries.csv")
    summary, comparison, ranges = [], [], []
    for channel in support.CHANNELS:
        selection = [r for r in queries if r["Channel"] == channel]
        source = spectra["Supplied", channel]
        for label in ["Supplied", *support.STATIONS]:
            counts = spectra[label, channel]
            ranges.extend(
                dict(channel=channel, source=label, range_Nm=r, count=n)
                for r, n in sorted(counts.items())
            )
            errors, hits, changes = [], 0, 0
            for q in selection:
                a = float(q["EffectiveA"])
                ref = damage(source, a)
                value = damage(counts, a)
                delta = 100 * (value / ref - 1)
                change = int((value >= 1) != (ref >= 1))
                changes += change
                hits += int(value >= 1)
                errors.append(delta)
                comparison.append(dict(
                    channel=channel, source=label, query_id=q["QueryID"],
                    geometry=q["Geometry"], group=q["Group"], case=q["Case"],
                    gamma_M=q["GammaM"], effective_a_MPa_per_Nm=a,
                    supplied_damage=ref, damage=value, change_pct=delta,
                    reached_one=int(value >= 1), classification_changed=change
                ))
            summary.append(dict(
                channel=channel, source=label, occupied_ranges=len(counts),
                equivalent_range_4_kNm=equivalent(counts),
                min_change_pct=min(errors), max_change_pct=max(errors),
                queries=len(selection), reached_one=hits, classifications_changed=changes
            ))
    return summary, comparison, ranges


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=HERE.parent)
    cli.add_argument("--output", type=Path, default=HERE / "rebuilt")
    args = cli.parse_args()
    sys.path.insert(0, str(args.data / "extension"))
    import check_moment_support as support

    spectra = recover(args.data, support)
    summary, comparison, ranges = tabulate(args.data, spectra, support)
    args.output.mkdir(parents=True, exist_ok=True)
    support.write_csv(args.output / "channel_summary.csv", summary)
    support.write_csv(args.output / "channel_queries.csv", comparison)
    support.write_csv(args.output / "channel_spectra.csv", ranges)


if __name__ == "__main__":
    main()

