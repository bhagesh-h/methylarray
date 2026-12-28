#!/usr/bin/env python3
"""Compare the results of two pipeline runs, for example of two container engines.

Every table (.tsv, .tsv.gz, .csv, .csv.gz) of the first output folder is compared
with the same file of the second one: the same rows and columns in the same order,
the same text, and numbers that agree within a relative tolerance. The logs and
reports of the run (pipeline_info, multiqc, report) are left out, and so are the
SummarizedExperiment folders, whose values the tables come from.

Usage: python3 dev/compare_runs.py <results A> <results B> [--tolerance 1e-8]
Exit code 1 when a table is missing or differs.
"""

import argparse
import gzip
import hashlib
import math
import sys
from itertools import zip_longest
from pathlib import Path

SKIP = {"pipeline_info", "multiqc", "report"}
KINDS = (".tsv", ".csv", ".tsv.gz", ".csv.gz")


def tables(folder: Path) -> dict[str, Path]:
    found = {path.relative_to(folder): path for path in folder.rglob("*") if path.is_file() and path.name.endswith(KINDS)}
    return {name.as_posix(): path for name, path in found.items() if not SKIP & set(name.parts)}


def content(path: Path) -> bytes:
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" else data


def number(text: str) -> float | None:
    try:
        return float(text)
    except ValueError:
        return None


def compare(a: Path, b: Path, tolerance: float) -> str:
    """Empty when the tables agree, otherwise the first difference beyond the tolerance."""
    left, right = content(a), content(b)
    if hashlib.sha256(left).digest() == hashlib.sha256(right).digest():
        return ""
    separator = "," if ".csv" in a.name else "\t"
    largest = 0.0
    for line, (x, y) in enumerate(zip_longest(left.decode().splitlines(), right.decode().splitlines()), start=1):
        if x is None or y is None:
            return "different number of rows"
        if x == y:
            continue
        cells_x, cells_y = x.split(separator), y.split(separator)
        if len(cells_x) != len(cells_y):
            return f"line {line}: different number of columns"
        for column, (u, v) in enumerate(zip(cells_x, cells_y), start=1):
            if u == v:
                continue
            p, q = number(u), number(v)
            if p is None or q is None or math.isnan(p) or math.isnan(q):
                return f"line {line}, column {column}: '{u}' and '{v}'"
            difference = abs(p - q) / max(abs(p), abs(q))
            largest = max(largest, difference)
            if difference > tolerance:
                return f"line {line}, column {column}: {u} and {v}"
    return f"within the tolerance: largest relative difference {largest:.1e}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("a", type=Path)
    parser.add_argument("b", type=Path)
    parser.add_argument("--tolerance", type=float, default=1e-8)
    options = parser.parse_args()
    left, right = tables(options.a), tables(options.b)
    if not left:
        sys.exit(f"No tables in {options.a}")
    identical = close = failed = 0
    for name in sorted(left.keys() | right.keys()):
        if name not in left or name not in right:
            print(f"MISSING  {name} (only in {options.a if name in left else options.b})")
            failed += 1
            continue
        result = compare(left[name], right[name], options.tolerance)
        if not result:
            identical += 1
        elif result.startswith("within"):
            close += 1
            print(f"close    {name}: {result}")
        else:
            failed += 1
            print(f"DIFFERS  {name}: {result}")
    print(f"{identical} tables identical, {close} within the tolerance, {failed} different or missing")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
