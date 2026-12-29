"""Tests D and E, more shots under drift, and drift outside the bounds."""
import sys

import numpy as np
from scipy.optimize import brentq
from common import coverage_ok, estimates, random_problem, save

from scipy.stats import norm

from driftlimit import floor, limit, mixed_order, plan
from driftlimit.core import _groups, _solve_levels

KINDS = ["none", "worst direction", "opposite direction", "wave", "random walk"]


def path(kind, rho, sign, n, rng, factor=1.0):
    """Mean of one setting at each shot; the last entry is the present. Moves at most factor*rho per shot."""
    r = rho * factor
    age = np.arange(n)[::-1]
    if kind == "none":
        m = np.full(n, 0.3 * sign)
    elif kind == "worst direction":                         # old shots all pull the estimate the same way
        m = np.clip(sign * r * age, -1, 1)
    elif kind == "opposite direction":
        m = np.clip(-sign * r * age, -1, 1)
    elif kind == "wave":
        amp = min(0.8, r * n / 6)
        m = amp * np.sin(r / amp * age + rng.uniform(0, 2 * np.pi))
    elif kind == "random walk":
        m = np.cumsum(rng.choice([-r, r], n))
        m = 1 - np.abs((m + 1) % 4 - 2)                     # reflected at -1 and 1, same step size
    return m


def run(rng, c, rho, p, kind, repeats, factor=1.0, jump=0.0):
    n, k = len(p.weight), len(c)
    hits = errs = 0
    rounds = 40 if (kind in ("wave", "random walk") or jump) else 1
    for _ in range(rounds):
        paths = np.array([path(kind, rho[i], np.sign(c[i]), n, rng, factor) for i in range(k)])
        assert (np.abs(np.diff(paths, axis=1)) <= rho[:, None] * factor * (1 + 1e-9)).all()
        if jump:
            at = rng.integers(1, n)
            paths[:, at:] -= (np.sign(c) * jump)[:, None]
        now = c @ paths[:, -1]
        est = estimates(rng, paths[p.setting, np.arange(n)], p.weight, repeats // rounds)
        hits += np.count_nonzero(np.abs(est - now) <= p.half_width)
        errs += np.sum((est - now) ** 2)
    total = rounds * (repeats // rounds)
    return hits / total, float(np.sqrt(errs / total)), total


def coverage(kind_of_plan="safe", seed=201, low=2e-5, high=5e-4):
    rng, rows = np.random.default_rng(seed), []
    for prob in range(6):
        c, rho = random_problem(rng, prob + 2 if prob < 5 else 4, low, high)
        p = plan(c, rho, 200_000, kind=kind_of_plan)
        for kind in KINDS:
            rate, rmse, n = run(rng, c, rho, p, kind, 4000)
            rows.append({"problem": prob, "k": len(c), "drift": kind, "shots": len(p.weight), "coverage": rate,
                         "half_width": p.half_width, "rmse": rmse, "repeats": n, "pass": coverage_ok(rate, n)})
    return {"rows": rows, "lowest_coverage": min(r["coverage"] for r in rows), "pass": all(r["pass"] for r in rows)}


def coverage_sharp():
    return coverage("sharp", 205, 2e-6, 5e-5)


def outside():
    rng, rows = np.random.default_rng(202), []
    c, rho = np.array([1.0, 0.6, 0.3]), np.array([5e-5, 2e-5, 1e-4])
    p = plan(c, rho, 200_000)
    for factor in (1, 2, 5, 10):
        rate, _, n = run(rng, c, rho, p, "worst direction", 4000, factor=factor)
        rows.append({"what": f"steady drift, {factor} times the bound", "coverage": rate, "repeats": n})
    for jump in (0.05, 0.1, 0.2):
        rate, _, n = run(rng, c, rho, p, "none", 4000, jump=jump)
        rows.append({"what": f"one sudden jump of {jump}", "coverage": rate, "repeats": n})
    when, n = [], len(p.weight)
    for share in (0.02, 0.1, 0.25, 0.5):                    # the jump came before the newest `share` of the plan
        means = np.tile((0.3 * np.sign(c))[:, None], (1, n))
        means[:, n - int(share * n):] -= (np.sign(c) * 0.2)[:, None]
        est = estimates(rng, means[p.setting, np.arange(n)], p.weight, 4000)
        when.append({"newest_share_after_jump": share, "coverage": np.mean(np.abs(est - c @ means[:, -1]) <= p.half_width)})
    return {"half_width": p.half_width, "shots": n, "rows": rows, "jump_of_0.2_by_time": when}


def heights(lam, r):
    """Mean of the more telling machine at each age: the highest line."""
    n = int(np.ceil((lam / r).max())) + 1
    return np.maximum((lam[:, None] - r[:, None] * np.arange(n)).max(0), 0)


def simulated_error(rng, e, repeats=200_000):
    llr = np.log((1 + e) / (1 - e))                         # each +1 speaks for machine "+"
    score = estimates(rng, e, llr, repeats, chunk=20_000_000)
    return float(np.mean(score < 0) + 0.5 * np.mean(score == 0)), len(e)


def best_test_strong():
    """The stronger limit: just below it the best test must err over 5%, just above it under 5%."""
    rng, rows, delta = np.random.default_rng(206), [], 0.05
    for _ in range(5):
        c, rho = random_problem(rng, int(rng.integers(2, 6)), 1e-5, 1e-4)
        lim = limit(c, rho, delta=delta)
        cg, r, _ = _groups(c, rho)
        lam = _solve_levels(cg, r, 2**53, norm.isf(delta))
        lam = lam * lim / (cg @ lam)
        below, n = simulated_error(rng, heights(0.97 * lam, r))
        above, _ = simulated_error(rng, heights(1.03 * lam, r))
        rows.append({"k": len(c), "limit": lim, "shots": n, "error_at_97_percent": below, "error_at_103_percent": above})
    return {"rows": rows, "smallest_error_below": min(r["error_at_97_percent"] for r in rows),
            "largest_error_above": max(r["error_at_103_percent"] for r in rows),
            "pass": all(r["error_at_97_percent"] > delta > r["error_at_103_percent"] for r in rows)}


def best_test():
    """Two devices at the limit: can even the best test tell them apart 95% of the time?"""
    rng, rows, delta = np.random.default_rng(203), [], 0.05
    for _ in range(5):
        c, rho = random_problem(rng, int(rng.integers(2, 6)), 1e-4, 2e-3)
        cg, r, _ = _groups(c, rho)
        budget = np.log(1 / (4 * delta * (1 - delta)))
        lam = _solve_levels(cg, r, 2**53, np.sqrt(budget))
        spent = lambda s: -np.log1p(-heights(s * lam, r) ** 2).sum() - budget
        lam = lam * brentq(spent, 0.5, 1)                   # the simpler limit, by Cauchy-Schwarz
        err, n = simulated_error(rng, heights(lam, r))
        rows.append({"k": len(c), "limit": cg @ lam, "shots": n, "error_of_best_test": err})
    return {"rows": rows, "smallest_error": min(r["error_of_best_test"] for r in rows),
            "pass": all(r["error_of_best_test"] > delta for r in rows)}


def more_shots():
    """One target, steady drift: ordinary averaging of everything against the plan."""
    rng, rows = np.random.default_rng(204), []
    c, rho = np.array([1.0, 0.6]), np.array([1e-6, 3e-7])
    for n in (1000, 3000, 10_000, 30_000, 100_000, 300_000, 1_000_000):
        reps = 2000 if n <= 100_000 else 400
        order = mixed_order(np.abs(c), n)
        means = np.array([path("worst direction", rho[i], 1, n, rng) for i in range(2)])
        w = (c / np.bincount(order))[order]
        cnt = np.bincount(order)
        est = estimates(rng, means[order, np.arange(n)], w, reps, chunk=8_000_000)
        now = c @ means[:, -1]
        usual = 1.96 * np.sqrt(np.sum(c**2 / cnt))           # largest usual 95% half-width
        p = plan(c, rho, n)
        m = len(p.weight)
        est2 = estimates(rng, means[:, n - m:][p.setting, np.arange(m)], p.weight, reps, chunk=8_000_000)
        q = plan(c, rho, n, kind="sharp")
        k = len(q.weight)
        est3 = estimates(rng, means[:, n - k:][q.setting, np.arange(k)], q.weight, reps, chunk=8_000_000)
        rows.append({"shots": n, "repeats": reps, "usual_half_width": usual,
                     "usual_coverage": np.mean(np.abs(est - now) <= usual), "usual_rmse": np.sqrt(np.mean((est - now) ** 2)),
                     "plan_shots_used": m, "plan_half_width": p.half_width,
                     "plan_coverage": np.mean(np.abs(est2 - now) <= p.half_width),
                     "plan_rmse": np.sqrt(np.mean((est2 - now) ** 2)), "limit": limit(c, rho, n),
                     "sharp_half_width": q.half_width, "sharp_shots_used": k,
                     "sharp_coverage": np.mean(np.abs(est3 - now) <= q.half_width)})
    return {"c": c, "rho": rho, "floor_any_shots": floor(c, rho), "limit_any_shots": limit(c, rho), "rows": rows}


if __name__ == "__main__":
    part = sys.argv[1]
    save(part, {"coverage": coverage, "coverage_sharp": coverage_sharp, "best_test_strong": best_test_strong, "outside": outside, "best_test": best_test, "more_shots": more_shots}[part]())
