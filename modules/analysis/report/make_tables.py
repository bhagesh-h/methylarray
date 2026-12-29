#!/usr/bin/env python3
"""Writes samples.tsv in this folder: the arrays of pipeline/samplesheet_test_full.csv
with the fields that the pipeline adds to each array (Sentrix ID and position from the
name of the IDAT file).

    python3 make_tables.py <samplesheet_test_full.csv> <this folder>
"""
import csv
import re
import sys

sheet, folder = sys.argv[1:3]
columns = ["id", "sentrix_id", "sentrix_position", "sentrix_row", "sentrix_col", "batch", "reported_sex", "reported_age", "replicate_group"]
with open(sheet) as handle, open(f"{folder}/samples.tsv", "w") as out:
    print(*columns, sep="\t", file=out)
    for row in csv.DictReader(handle):
        sentrix_id, position = re.search(r"_(\d+)_(R\d\dC\d\d)_Red\.idat", row["idat_red"]).groups()
        print(row["sample"], sentrix_id, position, position[:3], position[3:], row["batch"], row["reported_sex"],
              row["reported_age"], row["replicate_group"], sep="\t", file=out)
