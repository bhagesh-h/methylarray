#!/usr/bin/env python3
"""Builds the simulated test fixture in this folder: a small file in the format of a GEO series matrix with beta values
of two samples each of B cells, monocytes and neutrophils and one mixture. All values are made up.

Sample GSM5 has its characteristics one row lower than the others, as happens in GEO when a sample has one more.
  python3 make_fixture.py
"""
import gzip
import random

random.seed(3)
types = ["Bcell", "Mono", "Neu", "MIX", "Bcell", "Mono", "Neu"]
samples = [f"GSM{i}" for i in range(1, 8)]
quoted = lambda values: "\t".join(f'"{v}"' for v in values)
lines = ['!Series_title\t"Made-up sorted cells"', "!Sample_geo_accession\t" + quoted(samples)]
lines.append("!Sample_characteristics_ch1\t" + quoted("plate: 1" for _ in samples))
lines.append("!Sample_characteristics_ch1\t" + quoted("plate: 2" if i == 4 else f"cell type: {t}" for i, t in enumerate(types)))
lines.append("!Sample_characteristics_ch1\t" + quoted(f"cell type: {t}" if i == 4 else "Sex: M" for i, t in enumerate(types)))
lines += ["!series_matrix_table_begin", '"ID_REF"\t' + quoted(samples)]
means = {"Bcell": 0.8, "Mono": 0.2, "Neu": 0.1, "MIX": 0.99}
for i in range(1, 41):
    # CpG 1 to 20 differ between the types, the others do not; CpG 40 has no value in monocytes
    values = [f"{(means[t] if i <= 20 else 0.5) + random.uniform(-0.01, 0.01):.4f}" for t in types]
    if i == 40:
        values = ["" if t == "Mono" else v for v, t in zip(values, types)]
    lines.append(f'"cg{i:08d}"\t' + "\t".join(values))
lines += ['"rs1000"\t' + "\t".join("0.5" for _ in types), "!series_matrix_table_end"]
with gzip.GzipFile("series_matrix.txt.gz", "wb", mtime=0) as out:
    out.write(("\n".join(lines) + "\n").encode())
with open("table.csv", "w") as out:
    out.write("cpg,Bcell,CD4 T\ncg00000001_TC11,0.8,0.2\ncg00000001_BC21,0.6,0.4\ncg00000002_TC11,0.5,0.5\n")
