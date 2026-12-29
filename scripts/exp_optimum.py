"""Tests A, B, C, F and H: is the calculated optimum right, and how much does the order matter?"""
import itertools
from concurrent.futures import ProcessPoolExecutor

import cvxpy as cp
import numpy as np
from common import random_problem, save

from driftlimit import best_weights, fixed_plan, floor, limit, mixed_floor, mixed_order, plan
from driftlimit.core import half_width, z_hoeffding

z = z_hoeffding(0.05)


def every_order():
    rng, rows = np.random.default_rng(101), []
    for _ in range(40):
        k = int(rng.integers(2, 4))
        n = int(rng.integers(6, 9)) if k == 2 else 6
        c, rho = rng.uniform(0.2, 1, k), rng.uniform(0, 0.5, k)
        best = min(best_weights(np.array(s), c, rho, z)[1] for s in itertools.product(range(k), repeat=n))
        rows.append({"k": k, "shots": n, "best_of_all_orders": best, "floor": floor(c, rho, n),
                     "plan": plan(c, rho, n).half_width})
    beaten = max(r["floor"] - r["best_of_all_orders"] for r in rows)
    return {"problems": len(rows), "largest_floor_minus_best": beaten, "pass": beaten <= 1e-6, "rows": rows}


def other_solver():
    rng, worst = np.random.default_rng(102), 0.0
    for _ in range(40):
        k, n = int(rng.integers(2, 7)), int(rng.integers(200, 2001))
        c, rho = random_problem(rng, k, 1e-5, 1e-2)
        lam, t = cp.Variable(k), cp.Variable(n)
        rules = [t >= 0, cp.norm(t) <= z] + [t >= lam[i] - rho[i] * np.arange(n) for i in range(k)]
        other = cp.Problem(cp.Maximize(np.abs(c) @ lam), rules).solve(solver=cp.CLARABEL)
        worst = max(worst, abs(floor(c, rho, n) / other - 1))
    return {"problems": 40, "worst_relative_difference": worst, "pass": worst <= 1e-4}


def window_plan(order, c, rho):
    """Common practice made valid: plain averages over the best recent window, drift added."""
    best = np.inf
    s = order[::-1]
    for w in np.unique(np.geomspace(4 * len(c), len(s), 60).astype(int)):
        n = np.bincount(s[:w], minlength=len(c))
        if n.min() == 0:
            continue
        best = min(best, half_width(s[:w], (c / n)[s[:w]], rho, z))
    return best


def one_problem(problem):
    c, rho = problem
    k, shots = len(c), 400_000
    p = plan(c, rho, shots)
    mixed = fixed_plan(mixed_order(np.abs(c) * np.cbrt(rho), shots), c, rho).half_width
    sharp = plan(c, rho, shots, kind="sharp")
    return {"k": k, "plan": p.half_width, "floor": p.floor, "limit": limit(c, rho, shots),
            "sharp": sharp.half_width, "sharp_shots_used": len(sharp.weight),
            "mixed": mixed, "mixed_formula": mixed_floor(c, rho),
            "window_equal": window_plan(mixed_order(np.ones(k), shots), c, rho),
            "min_shots": int(np.bincount(p.setting, minlength=k).min()),
            "shots_used": len(p.weight), "switches": p.switches}


def many_problems(spread, count, seed):
    rng = np.random.default_rng(seed)
    problems = [random_problem(rng, int(rng.integers(2, 9)), 1e-5 / spread, 1e-5) for _ in range(count)]
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(one_problem, problems, chunksize=5))
    a = {key: np.array([r[key] for r in rows]) for key in rows[0]}
    big = a["min_shots"] >= 100
    spare = a["sharp_shots_used"] < 400_000
    gain, gain_w = 1 - a["plan"] / a["mixed"], 1 - a["plan"] / a["window_equal"]
    q = lambda x: dict(zip(("p10", "median", "p90"), np.quantile(x, [0.1, 0.5, 0.9])))
    return {"spread": spread, "problems": count,
            "largest_gap": (a["plan"] / a["floor"] - 1)[big].max(), "problems_with_100_shots_per_setting": int(big.sum()),
            "largest_plan_over_limit": (a["plan"] / a["limit"]).max(),
            "problems_with_unused_shots": int(spare.sum()),
            "largest_sharp_over_limit": (a["sharp"] / a["limit"])[spare].max(),
            "largest_sharp_over_limit_all": (a["sharp"] / a["limit"]).max(),
            "share_gaining_under_10_percent": np.mean(gain < 0.1),
            "gain_over_mixed_median_two_settings": np.median(gain[a["k"] == 2]),
            "gain_over_mixed": q(gain), "gain_over_equal_window": q(gain_w),
            "smallest_gain_over_mixed": gain.min(), "largest_gain_over_mixed": gain.max(),
            "slower_drift_mixed_would_need_median": np.median(1 - (a["plan"] / a["mixed"]) ** 3),
            "largest_error_of_mixed_formula": np.abs(a["mixed"] / a["mixed_formula"] - 1).max(),
            "largest_mixed_over_plan_vs_cube_root_k": (a["mixed"] / a["floor"] / np.cbrt(a["k"])).max(),
            "rows": rows}


if __name__ == "__main__":
    import sys
    part = sys.argv[1]
    if part == "small":
        save("optimum_small", {"A_every_order": every_order(), "B_other_solver": other_solver()})
    else:
        spread = int(part)
        save(f"optimum_spread_{spread}", many_problems(spread, 400 if spread == 100 else 200, 103 + spread))
