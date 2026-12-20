from __future__ import annotations

import argparse
import csv
import math
from contextlib import ExitStack
from pathlib import Path
from zipfile import ZipFile

STATIONS = ("80.5", "87.5")
CHANNELS = ("My", "Mz")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_spans(stream, expected_count):
    stream.readline()  
    numbers = stream.readline().decode("ascii").strip().split()
    labels = stream.readline().decode("ascii").strip().replace("'", "").split("\t")
    units = stream.readline().decode("ascii").strip().split("\t")
    if len(labels) != 55 or numbers != [str(i + 1) for i in range(55)]:
        raise ValueError("Unexpected source columns")
    indices = []
    for station in STATIONS:
        for channel in CHANNELS:
            label = f"Tower {channel}, Tower station height= {station}m"
            index = labels.index(label)
            if labels.count(label) != 1 or units[index] != "Nm":
                raise ValueError(f"Unexpected labels or units for {label}")
            indices.append(index)
    low = [math.inf] * len(indices)
    high = [-math.inf] * len(indices)
    count = 0
    for count, line in enumerate(stream, 1):
        values = line.split()
        if len(values) != len(labels):
            raise ValueError(f"Incorrect number of fields on sample {count}")
        for j, index in enumerate(indices):
            value = float(values[index])
            if not math.isfinite(value):
                raise ValueError(f"Non-finite moment on sample {count}")
            if value < low[j]:
                low[j] = value
            if value > high[j]:
                high[j] = value
    if count != expected_count or count == 0:
        raise ValueError(f"Expected {expected_count} samples, found {count}")
    return [(i + 1, lo, hi) for i, lo, hi in zip(indices, low, high)]


def main():
    parser = argparse.ArgumentParser(description=(
        'Compare per-record moment spans with the highest occupied range bins.\n'
        '\n'
        'From the extension directory, run\n'
        '    python check_moment_spans.py --data-root ".." --output "../../checks/spans"\n'
        '\n'
        'The input path must point to the distributed Data and Code directory. No\n'
        'third-party packages are required. Each span uses samples from one file.\n'
        'The lower-edge comparison assumes that the range values are bin centres.\n'
    ))
    parser.add_argument("--data-root", type=Path, default=Path(__file__).resolve().parents[1],
                        help="Path to the Data and Code directory")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results",
                        help="Destination for the two CSV files")
    args = parser.parse_args()
    raw = args.data_root / "raw"
    manifest = read_csv(raw / "load_analysis_manifest.csv")
    matrices = read_csv(args.data_root / "study/inputs/core/markov_normalized_long.csv")
    detail = []
    with ExitStack() as stack:
        archives = {}
        for run_id, entry in enumerate(manifest, 1):
            archive, member = entry["path"].rsplit("/", 1)
            if member != entry["file"]:
                raise ValueError(f"Manifest file mismatch for record {run_id}")
            if archive not in archives:
                archives[archive] = stack.enter_context(ZipFile(raw / archive))
            with archives[archive].open(member) as stream:
                values = read_spans(stream, int(entry["data_rows"]))
            for j, (column, lo, hi) in enumerate(values):
                detail.append(dict(run_id=run_id, file=member, dlc=entry["dlc"],
                                   station_m=STATIONS[j // 2], channel=CHANNELS[j % 2],
                                   column_one_based=column, samples=int(entry["data_rows"]),
                                   minimum_Nm=lo, maximum_Nm=hi,
                                   span_MNm=(hi - lo) / 1e6))
    summary = []
    for channel in CHANNELS:
        cells = [r for r in matrices if r["Channel"] == channel]
        ranges = sorted({float(r["Range_Nm"]) for r in cells})
        spacings = {v - u for u, v in zip(ranges, ranges[1:])}
        if len(spacings) != 1:
            raise ValueError(f"Range grid for {channel} is not uniform")
        step = spacings.pop() / 1e6
        centre = max(float(r["Range_Nm"]) for r in cells if float(r["Cycles"]) > 0) / 1e6
        left = centre - step / 2
        for station in STATIONS:
            group = [r for r in detail if r["station_m"] == station and r["channel"] == channel]
            record = max(group, key=lambda r: r["span_MNm"])
            summary.append(dict(channel=channel, station_m=station, records=len(group),
                                total_samples=sum(r["samples"] for r in group),
                                run_id=record["run_id"], file=record["file"],
                                max_within_record_span_MNm=record["span_MNm"],
                                highest_occupied_range_MNm=centre, bin_spacing_MNm=step,
                                assumed_lower_edge_MNm=round(left, 10),
                                records_reaching_lower_edge=sum(r["span_MNm"] >= left for r in group)))
    args.output.mkdir(exist_ok=True, parents=True)
    write_csv(args.output / "moment_spans.csv", detail)
    write_csv(args.output / "moment_span_summary.csv", summary)
    print(f"Checked {len(manifest)} records in {len(archives)} archives.")


if __name__ == "__main__":
    main()

