"""Check reproduced numerical values and the raw CPU timing evidence."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median


def read_rows(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    result = {row["instance"]: row for row in rows}
    if not rows or len(result) != len(rows):
        raise ValueError(f"{path}: missing or duplicate instances")
    return result


def check(actual, reference):
    actual_rows = read_rows(actual)
    reference_rows = read_rows(reference)
    if actual_rows.keys() != reference_rows.keys():
        raise ValueError("The reproduced and reference instances differ")
    metadata = json.loads(Path(actual).with_suffix(".metadata.json").read_text(encoding="utf-8"))
    timing = metadata["cpu_timing"]
    batches = {item["instance"]: item for item in timing["batches"]}
    if batches.keys() != actual_rows.keys() or len(batches) != len(timing["batches"]):
        raise ValueError("The timing metadata has missing or duplicate instances")
    target_ns = math.ceil(timing["minimum_batch_cpu_seconds"] * 1e9)
    if target_ns <= 0 or timing["repeats"] < 1:
        raise ValueError("The timing metadata has invalid batch settings")
    exact_columns = {"instance", "n", "anchor", "union_boxes",
                     "integrated_boxes_after_anchor_subtraction"}
    for name, row in actual_rows.items():
        for column, expected in reference_rows[name].items():
            if column.startswith("cpu_"):
                continue  # CPU times and calibrated batch sizes depend on the machine.
            value = row[column]
            if column in exact_columns:
                equal = value == expected
            else:
                equal = math.isfinite(float(value)) and math.isclose(
                    float(value), float(expected), rel_tol=1e-10, abs_tol=1e-12)
            if not equal:
                raise ValueError(f"{name}: {column} differs from the reference")
        evidence = batches[name]
        calls = int(row["cpu_timing_calls_per_batch"])
        durations = evidence["batch_cpu_nanoseconds"]
        repeats = int(row["cpu_timing_repeats"])
        if (calls < 1 or calls != evidence["calls_per_batch"]
                or repeats != timing["repeats"] or len(durations) != repeats
                or any(not isinstance(ns, int) or ns < target_ns for ns in durations)):
            raise ValueError(f"{name}: invalid or under-resolved CPU batches")
        seconds = [ns / (1e9 * calls) for ns in durations]
        if seconds != evidence["seconds_per_call"] or median(seconds) != evidence["median_seconds_per_call"]:
            raise ValueError(f"{name}: inconsistent raw timing metadata")
        for suffix, value in [("", median(seconds)), ("_min", min(seconds)), ("_max", max(seconds))]:
            recorded = float(row["cpu_seconds_perspective_r2" + suffix])
            if not math.isfinite(recorded) or recorded <= 0 or not math.isclose(recorded, value, rel_tol=1e-9):
                raise ValueError(f"{name}: CPU statistic {suffix or 'median'} disagrees with raw batches")
    return len(actual_rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--actual", default="reproduced.csv")
    parser.add_argument("--reference", default="verification_results.csv")
    args = parser.parse_args()
    try:
        count = check(args.actual, args.reference)
    except (ValueError, KeyError, OSError) as exc:
        parser.exit(1, f"Verification failed: {exc}\n")
    print(f"Verified {count} instances. Numerical values match and CPU statistics agree with the recorded batches.")
