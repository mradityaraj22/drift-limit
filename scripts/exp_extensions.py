"""Tests P, Q and R: drift bounds from calibration, lost time at each change of setting, a handful of shots.

Run: python scripts/exp_extensions.py calibration|dead_time|small      (add "dry" to use other random numbers)
"""
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from common import coverage_ok, random_problem, save

from driftlimit import add_dead_time, best_weights, drift_bound, floor, mixed_order, plan, small_plan
from driftlimit.core import z_hoeffding

DRY = 5000 if "dry" in sys.argv else 0
Z = z_hoeffding(0.05)
GAMMA, DELTA = 0.01, 0.04                                 # calibration may fail 1%, the plan 4%: together 95%


def path(rho, blocks, block, kind):
    """Mean of one setting during calibration, shot by shot. It ends at its present value."""
    n = blocks * block
    if kind == "steady stretch":                          # top speed in two neighbouring blocks, still otherwise
        step = np.zeros(n)
        step[block:3 * block] = rho
    else:                                                 # "hidden": turns round ten times inside every block
        step = rho * np.where(np.arange(n) // max(1, block // 20) % 2 == 0, 1, -1)
    m = np.cumsum(step)
    return m - m.mean()


def one_calibration(job):
    c, rho, block, kind, seed = job
    rng, k, blocks = np.random.default_rng(seed), len(c), 5
    held = covered = 0
    price = []
    known = plan(c, rho, 200_000, DELTA + GAMMA).half_width
    for _ in range(50):
        r = np.array([drift_bound(np.where(rng.random(blocks * b) < (1 + path(x, blocks, b, kind)) / 2, 1, -1), b, GAMMA / k)
                      for x, b in zip(rho, block)])
        p = plan(c, r, 200_000, DELTA)
        n = len(p.weight)
        age = np.arange(n)[::-1]
        mean = np.sign(c)[p.setting] * (0.2 - rho[p.setting] * age)   # afterwards: steady drift in the worst direction
        x = np.where(rng.random(n) < (1 + np.clip(mean, -1, 1)) / 2, 1, -1)
        held += (r >= rho).all()
        covered += abs(p.weight @ x - 0.2 * np.abs(c).sum()) <= p.half_width
        price.append(p.half_width / known - 1)
    return held, covered, price


def calibration():
    rng, out = np.random.default_rng(601 + DRY), {}
    problems = []
    for _ in range(4):
        c, rho = random_problem(rng, int(rng.integers(1, 5)), 3e-5, 1e-3, 0.3)
        problems.append((c, rho, np.ceil(3 * rho ** (-2 / 3)).astype(int)))
    for kind in ("steady stretch", "hidden"):
        jobs = [(*p, kind, [602 + DRY, i, j, kind == "hidden"]) for i, p in enumerate(problems) for j in range(10)]
        with ProcessPoolExecutor(6) as pool:
            rows = list(pool.map(one_calibration, jobs))
        n = 50 * len(rows)
        out[kind] = {"repeats": n, "all_bounds_large_enough": sum(r[0] for r in rows) / n, "coverage": sum(r[1] for r in rows) / n,
                     "median_extra_width": np.median([r[2] for r in rows])}
    s = out["steady stretch"]
    out["problems"] = [{"c": c, "rho": rho, "block": b} for c, rho, b in problems]
    out["pass"] = bool(coverage_ok(s["all_bounds_large_enough"], s["repeats"], 0.99) and coverage_ok(s["coverage"], s["repeats"])
                       and s["median_extra_width"] <= 0.5)
    save("calibration", out)


def one_dead_time(job):
    c, rho, gap = job
    k, shots = len(c), 400_000
    blocks = add_dead_time(plan(c, rho, shots).setting, gap)[::-1]      # by age
    ours, low = best_weights(blocks, c, rho, Z)[1], floor(c, rho, shots)
    allowed = low + (k - 1) * (1 + gap) * np.sum(np.abs(c) * rho)
    share = np.abs(c) * np.cbrt(rho)
    share, taking_turns = share / share.sum(), np.inf
    for cycle in np.unique(np.geomspace(4 * k, 200_000, 45).astype(int)):  # settings in turn, the best length of a turn
        lengths = np.maximum(1, np.round(share * cycle)).astype(int)
        one = add_dead_time(np.concatenate([np.repeat(np.argsort(rho), lengths[np.argsort(rho)]), [k]]), gap)[:-1]
        s = np.resize(one[::-1], shots)
        taking_turns = min(taking_turns, best_weights(s, c, rho, Z)[1])
    return {"k": k, "gap": gap, "blocks": ours, "floor": low, "allowed": allowed, "taking_turns": taking_turns}


def dead_time():
    rng = np.random.default_rng(603 + DRY)
    problems = [random_problem(rng, int(rng.integers(2, 7)), 1e-7, 1e-5) for _ in range(40)]
    gaps = (0, 100, 1000, 5000)
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(one_dead_time, [(*p, g) for g in gaps for p in problems], chunksize=4))
    gain = {g: float(np.median([1 - r["blocks"] / r["taking_turns"] for r in rows if r["gap"] == g])) for g in gaps}
    loss = {g: float(np.median([r["blocks"] / r["floor"] - 1 for r in rows if r["gap"] == g])) for g in gaps}
    inside = all(r["blocks"] <= r["allowed"] * (1 + 1e-9) for r in rows)
    save("dead_time", {"problems": 40, "gaps": gaps, "median_gain_over_taking_turns": gain, "median_loss_to_dead_time": loss,
                       "all_inside_the_bound": inside, "pass": bool(inside and gain[1000] > gain[0]), "rows": rows})


def one_small(seed):
    rng = np.random.default_rng([604 + DRY, seed])
    k = int(rng.integers(2, 4))
    n = int(rng.integers(6, 11)) if k == 2 else int(rng.integers(6, 8))
    c, rho = rng.uniform(0.2, 1, k), rng.uniform(0, 0.5, k)
    best = min(best_weights(np.array(s), c, rho, Z)[1] for s in itertools.product(range(k), repeat=n))
    return {"k": k, "shots": n, "best": best, "small_plan": small_plan(c, rho, n).half_width, "plan": plan(c, rho, n).half_width}


def small():
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(one_small, range(60)))
    worst = {m: max(r[m] / r["best"] - 1 for r in rows) for m in ("small_plan", "plan")}
    save("small_plans", {"problems": len(rows), "largest_excess": worst, "pass": worst["small_plan"] <= 0.01, "rows": rows})


if __name__ == "__main__":
    {"calibration": calibration, "dead_time": dead_time, "small": small}[sys.argv[1]]()
