# Simulated fixtures of the outcome and mediation tests: 240 arrays, clock A goes
# with every phenotype (log ratios per SD in 'effects'), clock B with none; the
# phenotype 'crp' lies between the exposure 'smoker' and the clock A.
#   python3 make_fixture.py
import math, random
random.seed(21)
n = 240
effects = dict(cigarettes=0.5, stage=0.8, present=0.7, amount=0.3, event=0.6, frail=0.8)
def poisson(mean):
    limit, k, p = math.exp(-mean), 0, random.random()
    while p > limit: k += 1; p *= random.random()
    return k
def logistic(eta): return random.random() < 1 / (1 + math.exp(-eta))
values, phenotypes = [], []
for i in range(n):
    s = "S%03d" % (i + 1)
    men = i % 2; age = random.uniform(50, 80); smoker = random.random() < 0.5
    crp = 0.9 * smoker + random.gauss(0, 1)
    a = 0.6 * crp + 0.1 * smoker + 0.2 * men + random.gauss(0, 0.8); b = random.gauss(0, 1)
    z = a / 1.1
    cigarettes = poisson(random.gammavariate(2, 0.5) * math.exp(1 + effects["cigarettes"] * z))
    u = random.random(); latent = effects["stage"] * z + math.log(u / (1 - u))
    stage = 1 + (latent > -1) + (latent > 0.5) + (latent > 2)
    plaque = math.exp(effects["amount"] * z + random.gauss(0, 0.5)) if logistic(effects["present"] * z) else 0
    time = random.expovariate(0.12 * math.exp(effects["event"] * z)); end = random.uniform(3, 6)
    values.append([s, "%.1f" % age, men, "%.4f" % a, "%.4f" % b, "%.4f" % random.gauss(0.6, 0.05), "M" if men else "F"])
    phenotypes.append([s, "yes" if smoker else "no", "%.3f" % crp, cigarettes, stage, "%.3f" % plaque, "%.3f" % min(time, end), int(time < end), "yes" if logistic(effects["frail"] * z) else "no"])
def write(name, header, rows):
    with open(name, "w") as out:
        for row in [header] + rows: out.write("\t".join(str(v) for v in row) + "\n")
write("values.tsv", ["sample", "age", "men", "measure:A acceleration", "measure:B acceleration", "cell:Gran", "covariate:reported_sex"], values)
write("phenotypes_typed.tsv", ["sample", "smoker", "crp", "cigarettes", "stage", "plaque", "followup", "event", "frail"], phenotypes)
