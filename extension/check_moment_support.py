from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
from zipfile import ZipFile

STATIONS = ("80.5", "87.5")
CHANNELS = ("My", "Mz")
MODES = ("open", "closed")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_channels(stream, expected_count):
    stream.readline()
    numbers = stream.readline().decode("ascii").strip().split()
    labels = stream.readline().decode("ascii").strip().replace("'", "").split("\t")
    units = stream.readline().decode("ascii").strip().split("\t")
    if len(labels) != 55 or numbers != [str(i + 1) for i in range(55)]:
        raise ValueError("Unexpected source columns")
    columns = {}
    records = {}
    for height in STATIONS:
        for channel in CHANNELS:
            label = f"Tower {channel}, Tower station height= {height}m"
            index = labels.index(label)
            if labels.count(label) != 1 or units[index] != "Nm":
                raise ValueError(f"Unexpected labels or units for {label}")
            records[height, channel] = []
            columns[index] = records[height, channel]
    count = 0
    for count, line in enumerate(stream, 1):
        fields = line.split()
        if len(fields) != len(labels):
            raise ValueError(f"Incorrect number of fields on sample {count}")
        for index, target in columns.items():
            value = float(fields[index])
            if not math.isfinite(value):
                raise ValueError(f"Non-finite moment on sample {count}")
            target.append(value)
    if count != expected_count or not count:
        raise ValueError(f"Expected {expected_count} samples, found {count}")
    return records


def reversals(samples):
    points = [samples[0]]
    for value in samples[1:]:
        if value == points[-1]:
            continue
        if len(points) >= 2 and (points[-1] - points[-2]) * (value - points[-1]) > 0:
            points[-1] = value
        else:
            points.append(value)
    return points


def cycles(samples, mode):
    if mode == "closed":
        k = samples.index(max(samples))
        samples = samples[k:] + samples[:k + 1]
    stack = []
    for value in reversals(samples):
        stack.append(value)
        while len(stack) >= 3:
            a, b, c = stack[-3:]
            if abs(a - b) > abs(b - c):
                break
            if len(stack) == 3:
                yield abs(a - b), (a + b) / 2, 0.5
                del stack[0]
            else:
                yield abs(a - b), (a + b) / 2, 1.0
                del stack[-3:-1]
    for a, b in zip(stack, stack[1:]):
        yield abs(a - b), (a + b) / 2, 0.5


def grid(rows, field):
    centres = sorted({float(row[field + "_Nm"]) for row in rows})
    step = (centres[-1] - centres[0]) / (len(centres) - 1)
    deviation = max(abs(v - (centres[0] + i * step)) for i, v in enumerate(centres))
    if deviation > 1.0:
        raise ValueError(f"More than 1 N m deviation from grid along {field}")
    if any(centres[int(row[field + "Bin"]) - 1] != float(row[field + "_Nm"])
           for row in rows):
        raise ValueError(f"Inconsistent bin indices along {field}")
    return centres[0] - step / 2, step, len(centres), deviation


def main():
    parser = argparse.ArgumentParser(description=(
        'Compare occupied rainflow cells with those of the two supplied matrices.\n'
        '\n'
        'From the extension directory, run\n'
        '    python check_moment_support.py --data-root ".." --output "../../checks/occupancy"\n'
        '\n'
        "The input path points to Data and Code. Only Python's standard library is\n"
        'needed. No lifetime frequency, extrapolation or occurrence weight is inferred.\n'
        '\n'
        'Each record is processed in isolation. "open" retains its original endpoints.\n'
        '"closed" rotates the samples to the first global maximum of the moment channel\n'
        'and appends that maximum. The three-point rainflow rule collapses plateaus,\n'
        'keeps reversals and endpoints, and closes the older of the last two ranges\n'
        'when it does not exceed the newer one. Boundary and residual half cycles and\n'
        'interior full cycles all contribute to occupancy. Each cell is either present\n'
        'or absent, regardless of multiplicity. The assumed uniform grid on each axis is\n'
        'defined by the first and last supplied centres and the number of bins. The\n'
        'maximum deviation from this grid is reported (1 N m for the My mean axis).\n'
        'Intervals are left-closed and right-open.\n'
    ))
    parser.add_argument("--data-root", type=Path, default=Path(__file__).resolve().parents[1],
                        help="Path to the Data and Code directory")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results",
                        help="Destination for the two CSV files")
    args = parser.parse_args()
    raw = args.data_root / "raw"
    manifest = read_csv(raw / "load_analysis_manifest.csv")
    matrices = read_csv(args.data_root / "study/inputs/core/markov_normalized_long.csv")
    reference, grids = {}, {}
    for channel in CHANNELS:
        rows = [r for r in matrices if r["Channel"] == channel]
        reference[channel] = {(int(r["MeanBin"]), int(r["RangeBin"])) for r in rows
                              if float(r["Cycles"]) > 0}
        grids[channel] = grid(rows, "Mean"), grid(rows, "Range")
    observed = defaultdict(set)
    with ExitStack() as stack:
        archives = {}
        for entry in manifest:
            archive, member = entry["path"].rsplit("/", 1)
            if member != entry["file"]:
                raise ValueError(f"Manifest file mismatch for {member}")
            if archive not in archives:
                archives[archive] = stack.enter_context(ZipFile(raw / archive))
            with archives[archive].open(member) as stream:
                channels = read_channels(stream, int(entry["data_rows"]))
            for (station, channel), values in channels.items():
                (m0, dm, _, _), (r0, dr, _, _) = grids[channel]
                for mode in MODES:
                    occupied = observed[station, channel, mode]
                    for span, mean, _ in cycles(values, mode):
                        if span > 0:
                            i = math.floor((mean - m0) / dm) + 1
                            j = math.floor((span - r0) / dr) + 1
                            occupied.add((i, j))
    summary, detail = [], []
    for channel in CHANNELS:
        target = reference[channel]
        (m0, dm, nm, md), (r0, dr, nr, rd) = grids[channel]
        for station in STATIONS:
            for mode in MODES:
                candidate = observed[station, channel, mode]
                union = target | candidate
                outside = sum(not (1 <= i <= nm and 1 <= j <= nr) for i, j in candidate)
                summary.append(dict(channel=channel, station_m=station, closure=mode,
                                    records=len(manifest), first_mean_edge_Nm=m0, mean_step_Nm=dm,
                                    first_range_edge_Nm=r0, range_step_Nm=dr,
                                    max_mean_deviation_Nm=md, max_range_deviation_Nm=rd,
                                    supplied_cells=len(target), counted_cells=len(candidate),
                                    overlap_cells=len(target & candidate), supplied_only=len(target - candidate),
                                    counted_only=len(candidate - target), outside_grid=outside,
                                    identical_support=int(candidate == target)))
                for i, j in sorted(union):
                    detail.append(dict(channel=channel, station_m=station, closure=mode,
                                       mean_bin=i, range_bin=j, supplied=int((i, j) in target),
                                       counted=int((i, j) in candidate)))
    args.output.mkdir(exist_ok=True, parents=True)
    write_csv(args.output / "moment_support.csv", detail)
    write_csv(args.output / "moment_support_summary.csv", summary)
    print(f"Checked {len(manifest)} records in {len(archives)} archives.")


if __name__ == "__main__":
    main()

