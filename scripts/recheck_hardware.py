"""A second, separate check of test M. It uses no code of the project and only the Python standard library.

Run: python scripts/recheck_hardware.py path/to/archive.zip   (the archive is named in get_hardware_data.py)
Its reports start at slightly other rounds than in exp_hardware.py, so its rates are close but not equal.
"""
import math
import re
import sys
import zipfile
from pathlib import Path
from statistics import NormalDist, fmean

INSIDE = "detecting-and-tracking-drift-in-quantum-information-processors/ramsey/experiment/results/data/dataset.txt"
CDF, SLOWEST = NormalDist().cdf, 4 * math.sqrt(2 / 1000) / 1000


def root(f, lo, hi):
    """Where the falling function f crosses zero."""
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return lo


def bound(y):
    best = SLOWEST
    for b in (100, 200, 300, 500, 1000):
        m = [fmean(y[i:i + b]) for i in range(0, len(y) - b + 1, b)]
        best = max([best] + [abs(p - q) / b for p, q in zip(m, m[1:]) if abs(p - q) > 4 * math.sqrt(2 / b)])
    return best


text = zipfile.ZipFile(sys.argv[1]).read(INSIDE).decode()
names, rows = re.findall(r"^(Gx\S+)$", text, re.M), re.findall(r"^outcomes: (.*)$", text, re.M)
data = {int(m.group(1)) if (m := re.search(r"\^(\d+)", n)) else 1: [2 * int(x) - 1 for x in r.split()] for n, r in zip(names, rows)}
lines = (Path(__file__).parents[1] / "data/ramsey-outcomes.txt").read_text().splitlines()
print("file in data/ equals the archive:", {int(s.split()[0]): [2 * int(x) - 1 for x in s.split()[1]] for s in lines if s[0] != "#"} == data)
plan_ok = usual_ok = reports = 0
for length, y in sorted(data.items()):
    rho = bound(y[:3000])
    if rho == SLOWEST:
        continue
    height = root(lambda h: 1.72**2 - sum((h - rho * a) ** 2 for a in range(int(h / rho) + 1)), 0, 3)
    w = [height - rho * a for a in range(int(height / rho) + 1)]
    w = [x / sum(w) for x in w]
    sd = math.sqrt(sum(x * x for x in w) + 1 / 50)
    bias = sum(x * rho * a for a, x in enumerate(w)) + rho * 51 / 2
    allowed = root(lambda h: 1 - CDF((h - bias) / sd) + CDF((-h - bias) / sd) - 0.05, 0, bias + 10 * sd)
    good = usual = n = 0
    for t in range(3000 + len(w), 5951, 25):
        ahead, everything = fmean(y[t:t + 50]), fmean(y[:t])
        good += abs(sum(x * y[t - 1 - a] for a, x in enumerate(w)) - ahead) <= allowed
        usual += abs(everything - ahead) <= 1.96 * math.sqrt((1 - everything**2) * (1 / t + 1 / 50))
        n += 1
    print(f"length {length:5}: bound {rho:.5f}, plan {good / n:.1%}, averaging {usual / n:.1%} of {n}")
    plan_ok, usual_ok, reports = plan_ok + good, usual_ok + usual, reports + n
print(f"together: plan {plan_ok / reports:.1%}, averaging {usual_ok / reports:.1%} of {reports} reports")
