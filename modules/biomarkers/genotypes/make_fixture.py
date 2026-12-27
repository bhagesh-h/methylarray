"""Simulated measures, genotypes and ancestry components for BIOMARKERS_GENOTYPES: python3 make_fixture.py <this folder>

rs1 raises clock A by 0.6 SD per allele. rs2 and clock B follow the first ancestry component, not each other.
rs3 has five carriers. rs4 to rs8 have no effect.
"""

import random
import sys
from pathlib import Path

out = Path(sys.argv[1])
random.seed(3)
n = 200
values = ["sample\tage\tmen\tmeasure:A acceleration\tmeasure:B acceleration\tcell:Gran"]
genotypes = ["sample\t" + "\t".join(f"rs{i}" for i in range(1, 9))]
pcs = ["sample\tancestry_pc1\tancestry_pc2"]
for i in range(n):
    sample = f"S{i + 1:03d}"
    group = i % 2
    pc1 = (1 if group else -1) + random.gauss(0, 0.05)
    draw = lambda f: sum(random.random() < f for _ in range(2))
    calls = [draw(0.4), draw(0.8 if group else 0.2), int(i < 5)] + [draw(f) for f in (0.1, 0.3, 0.5, 0.7, 0.9)]
    a = 0.6 * calls[0] + random.gauss(0, 1) * 0.9
    b = 0.8 * pc1 + random.gauss(0, 1)
    values.append(f"{sample}\t{random.uniform(30, 80):.1f}\t{random.randint(0, 1)}\t{a:.4f}\t{b:.4f}\t{random.uniform(0.4, 0.7):.4f}")
    genotypes.append(f"{sample}\t" + "\t".join("" if random.random() < 0.01 else str(c) for c in calls))
    pcs.append(f"{sample}\t{pc1:.4f}\t{random.gauss(0, 1):.4f}")
(out / "values.tsv").write_text("\n".join(values) + "\n")
(out / "genotypes.tsv").write_text("\n".join(genotypes) + "\n")
(out / "ancestry_pcs.tsv").write_text("\n".join(pcs) + "\n")
