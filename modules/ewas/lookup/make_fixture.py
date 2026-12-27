#!/usr/bin/env python3
"""Builds the simulated test fixture in this folder. All values are random; they do not describe any study.

2,000 CpGs, of which CpGs 1-20 follow the trait: 1-12 with higher and 13-20 with lower methylation.
  python3 make_fixture.py
"""
import gzip
import math
import random

random.seed(7)
N = 2000
names = [f"cg{i:08d}" for i in range(1, N + 1)]
hits = names[:20]


def write(path, header, rows):
    opener = (lambda p: gzip.GzipFile(p, "wb", mtime=0)) if path.endswith(".gz") else (lambda p: open(p, "wb"))
    with opener(path) as out:
        for row in [header, *rows]:
            out.write(("\t".join(str(x) for x in row) + "\n").encode())


def two_sided(z):
    return math.erfc(abs(z) / math.sqrt(2))


z = [random.gauss(0, 1) for _ in names]
z = [(1 if i < 12 else -1) * random.uniform(7, 9) if i < 20 else max(-3, min(3, value)) for i, value in enumerate(z)]
order = sorted(range(N), key=lambda i: two_sided(z[i]))
fdr = [1.0] * N
smallest = 1.0
for rank in range(N, 0, -1):
    i = order[rank - 1]
    smallest = min(smallest, two_sided(z[i]) * N / rank)
    fdr[i] = smallest
rows = []
for i in order:
    p = f"{two_sided(z[i]):.4g}"
    rows.append([names[i], "chr1", 1000 * (i + 1), f"GENE{i % 300:03d}", "", "", "score", f"{z[i] * 0.07:.5f}", 0.07, f"{z[i] * 0.01:.5f}", f"{z[i]:.4f}",
                 p, f"{fdr[i]:.4g}", p, f"{fdr[i]:.4g}", 0.25 if i % 2 else 0.5, 40])
write("ewas_score_stats.tsv.gz", ["cpg_id", "chr", "pos", "gene", "gene_group", "cgi_relation", "contrast", "logfc_m", "se_m", "delta_beta", "t",
                                  "p_value", "fdr", "p_bacon", "fdr_bacon", "mean_beta", "n"], rows)

# CpG 5 has another name on the 450K array
legacy = {"cg00000005": "cg09999999"}
write("annotation.tsv.gz", ["probe_id", "cpg_id", "epicv1_id", "hm450_id"], [[f"{n}_BC21", n, "" if n in legacy else n, legacy.get(n, n)] for n in names])

# 8 of the 10 CpGs of the smoking score are hits; the clock has none
write("clocks_weights.tsv", ["clock", "cpg", "weight"], [["ClockA", n, 1] for n in names[100:160]])
write("dnam_scores_weights.tsv", ["score", "cpg", "weight"], [["smoking", n, 1] for n in names[:8] + names[200:202]])
with open("cpg_sets.gmt", "w") as out:
    out.write("\t".join(["lower set", "made up"] + names[12:18] + names[300:310]) + "\n")
    out.write("\t".join(["not on the array", "made up", "cg99999998", "cg99999999"]) + "\n")
write("cpg_sets.tsv", ["set", "cpg"], [["lower set", n] for n in names[12:18] + names[300:310]])

# External study: 15 hits of the model, 14 with the same direction, five hits of its own that the model does not have,
# and 480 CpGs without an association. CpG 5 has its 450K name.
rows = []
for i, n in enumerate(names[:15]):
    sign = (1 if z[i] > 0 else -1) * (-1 if i == 14 else 1)
    rows.append([legacy.get(n, n), f"{sign * 0.03:.3f}", "1e-10", "discovery"])
for i in range(400, 405):
    rows.append([names[i], f"{(-1 if z[i] > 0 else 1) * 0.03:.3f}", "1e-9", "discovery"])
for i in range(500, 980):
    value = random.gauss(0, 1)
    rows.append([names[i], f"{value * 0.005:.5f}", f"{two_sided(value):.4g}", "discovery"])
rows += [["cg99999999", "0.05", "1e-12", "discovery"]]
write("external.tsv", ["CpG", "effect", "P", "label"], rows)

# Expression pairs: 10 hits (one with two genes), 8 of the 11 pairs negative; 100 other CpGs, half negative; one pair above the P threshold
rows = [[n, f"EXPR{i:02d}", "-0.5" if i < 7 else "0.4", "1e-8"] for i, n in enumerate(names[:10])] + [[names[0], "EXPR99", "-0.2", "1e-7"]]
rows += [[n, f"OTHER{i:02d}", "-0.3" if i % 2 else "0.3", "1e-8"] for i, n in enumerate(names[600:700])] + [[names[10], "WEAK", "0.1", "0.01"]]
write("eqtm.tsv", ["cpg", "gene", "effect", "p"], rows)

# Purified cell types: 9 of the 12 hits with higher and 1 of the 8 with lower methylation differ between the types (B cells apart),
# and 200 of the other CpGs. CpG 5 has its 450K name; the last 100 CpGs are not in the reference.
rows = []
for i, n in enumerate(names[:1900]):
    differs = i < 9 or i == 12 or 100 <= i < 300
    rows.append([legacy.get(n, n), 0.9 if differs else 0.5, 0.45 if differs else 0.52, 0.5])
write("celltypes.tsv.gz", ["cpg", "Bcell", "Mono", "Neu"], rows)
