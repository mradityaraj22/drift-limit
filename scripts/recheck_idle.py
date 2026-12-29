"""A second, separate check of tests S, T and U. It uses no code of the project and only the standard library.

Run: python scripts/recheck_idle.py path/to/archive.zip   (the archive is named in get_hardware_data.py)
The signs of the circuits come from the state of the qubit here, not from rotation matrices.
It should print the same rates and errors as results/idle.json.
"""
import cmath
import math
import re
import sys
import zipfile
from pathlib import Path
from statistics import NormalDist, fmean

INSIDE = "detecting-and-tracking-drift-in-quantum-information-processors/gst/experiment/data/{}/data/dataset.txt"
CDF, B, R = NormalDist().cdf, 150, math.sqrt(0.5)
GATE = {"Gx": ((R, -1j * R), (-1j * R, R)), "Gy": ((R, -R), (R, R))}


def z_average(before, after, phase):
    up, down = 1, 0
    for g in re.findall("G[xy]", before) + ["idle"] + re.findall("G[xy]", after):
        if g == "idle":
            down *= cmath.exp(1j * phase)
        else:
            (a, b), (c, d) = GATE[g]
            up, down = a * up + b * down, c * up + d * down
    return abs(up) ** 2 - abs(down) ** 2


def root(f, lo, hi):
    """Where the falling function f crosses zero."""
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return lo


ENDS = ("Gx", "Gy", "GxGxGx", "GyGyGy")
SIGN = {(p, q): s for p in ENDS for q in ENDS if (s := round(z_average(p, q, math.pi / 2) - z_average(p, q, 0)))
        and abs(z_average(p, q, 0)) < 1e-9}
archive = zipfile.ZipFile(sys.argv[1])
for run in (1, 2):
    circuits, name = {}, None
    for line in archive.read(INSIDE.format(run)).decode().splitlines():
        if line.startswith(("times:", "outcomes:")):
            circuits[name][line.split(":")[0]] = line.split(":")[1].split()
        elif line and line[0] not in "#r":
            name = line.strip()
            circuits[name] = {}
    data = {}
    for n in (2**j for j in range(20)):
        names = {f"{p}(Gi){'' if n == 1 else f'^{n}'}{q}": s for (p, q), s in SIGN.items()}
        if all(m in circuits for m in names):
            shots = [(float(t), i, s * (2 * int(x) - 1)) for i, (m, s) in enumerate(names.items())
                     for t, x in zip(circuits[m]["times"], circuits[m]["outcomes"])]
            data[n] = [x for _, _, x in sorted(shots, key=lambda r: r[0])]
    lines = (Path(__file__).parents[1] / f"data/idle-run-{run}.txt").read_text().splitlines()
    kept = {int(r.split()[0]): [2 * int(x) - 1 for x in r.split()[1]] for r in lines if r[0] != "#"}
    print(f"run {run}: {len(SIGN)} circuits per length, file in data/ equals the archive: {kept == data}")
    plan_ok = same_ok = reports = 0
    for n, y in data.items():
        half = len(y) // 2
        m = [fmean(y[i:i + B]) for i in range(0, half - B + 1, B)]
        rho = (max(abs(p - q) for p, q in zip(m, m[1:])) + 2 * math.sqrt(math.log(100) / B)) / B
        height = root(lambda h: 1.72**2 - sum((h - rho * a) ** 2 for a in range(int(h / rho) + 1)), 0, 3)
        w = [height - rho * a for a in range(int(height / rho) + 1)]
        w = [x / sum(w) for x in w]
        sd = math.sqrt(sum(x * x for x in w) + 1 / 50)
        bias = sum(x * rho * a for a, x in enumerate(w)) + rho * 51 / 2
        allowed = root(lambda h: 1 - CDF((h - bias) / sd) + CDF((-h - bias) / sd) - 0.05, 0, bias + 10 * sd)
        e_plan, e_all = [], []
        for t in range(half + len(w), len(y) - 49, 25):
            ahead = fmean(y[t:t + 50])
            e_plan.append(sum(x * y[t - 1 - a] for a, x in enumerate(w)) - ahead)
            e_all.append(fmean(y[:t]) - ahead)
        plan_ok += sum(abs(e) <= allowed for e in e_plan)
        same_ok += sum(abs(e) <= allowed for e in e_all)
        reports += len(e_plan)
        if n == 2048:
            print("  2,048 idle steps: error of averaging everything {:.3f}, of the plan {:.3f}".format(
                *(math.sqrt(fmean(e * e for e in x)) for x in (e_all, e_plan))))
    print(f"  plan agrees {plan_ok / reports:.1%}, averaging with the same allowance {same_ok / reports:.1%}, of {reports} reports")
