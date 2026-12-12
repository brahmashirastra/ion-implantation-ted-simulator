"""Score each TED parameter set x heat-up scenario from base_ted_bench.py CSV outputs.

usage: python3 scripts/research/base_ted_score.py <dir with r1_low.csv r1_high.csv r2_ramp_*.csv>
Metrics (smaller is better unless noted):
  B1e14 TED  rms x_j deviation (%) of Hofker 70 keV 1e14 rows at 700-900 C (6 rows)
  B1e14 hot  rms x_j deviation (%) at 1000-1100 C (TED-free; tests D_B and heat-up only)
  P Giles    geometric-mean shift ratio model/measured (1 is right; <1 under-shifts)
  C&D 2e14   mean tail error (um) over the three Intel 2e14 800 C 1 h profiles (isothermal only)
  Hofker noise floor: Figs 6.1 and 6.4 repeat 900 C 1e14 35 min; measured x_j differ by about 4 %.
"""

import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

d = Path(sys.argv[1])
scen = {
    "isothermal": "r1_low.csv",
    "100 C/min from 600": "r2_ramp_100_600.csv",
    "50 C/min from 600": "r2_ramp_50_600.csv",
    "10 C/min from 750": "r2_ramp_10_750.csv",
}
def num(s):
    return float(re.search(r"[-+]?\d+\.?\d*(e[-+]?\d+)?", s).group(0))


out = []


def rms(v):
    return math.sqrt(sum(x * x for x in v) / len(v)) if v else float("nan")


for sc, fn in scen.items():
    if not (d / fn).exists():
        continue
    rows = list(csv.reader(open(d / fn)))
    acc = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r[0] == "hofker":
            T = int(r[1].split("|")[1])
            key = "ted" if T <= 900 else "hot"
            acc[r[2]][key].append(num(r[3]))
        elif r[0] == "giles":
            acc[r[2]]["giles"].append(math.log(num(r[4])))
    if sc == "isothermal" and (d / "r1_high.csv").exists():
        for r in csv.reader(open(d / "r1_high.csv")):
            if r[0] == "cd" and "2e+14" in r[1] and "Intel" in r[1]:
                acc[r[2]]["cd"].append(num(r[4]))
    for st, a in acc.items():
        g = math.exp(sum(a["giles"]) / len(a["giles"])) if a["giles"] else float("nan")
        cdm = sum(a["cd"]) / len(a["cd"]) if a["cd"] else float("nan")
        out.append((sc, st, rms(a["ted"]), len(a["ted"]), rms(a["hot"]), len(a["hot"]), g, cdm))
print(
    "| scenario | set | B 1e14 700-900 C rms % | B 1e14 1000-1100 C rms % | P Giles shift ratio "
    "| C&D 2e14 mean tail err um |"
)
print("|---|---|---|---|---|---|")
for sc, st, t, nt, h, nh, g, c in out:
    print(f"| {sc} | {st} | {t:.1f} (n={nt}) | {h:.1f} (n={nh}) | {g:.2f} | {'' if c != c else f'{c:+.3f}'} |")
