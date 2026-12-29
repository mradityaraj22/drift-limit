"""Tests M, N and O: does the method hold on a real, drifting trapped-ion processor?

Data: Proctor and others (2020), 14 Ramsey circuits, each run once per round for 6,000 rounds.
Every circuit has an outcome in every round, so any measurement order can be replayed honestly:
the plan names one circuit per round and only that outcome is used. One round is one shot of time.

First half of the run: find the drift bounds. Second half: test. The true value is never known on
real hardware, so an estimate is compared with the average of the next 50 rounds.

Run: python scripts/exp_hardware.py dry     (invented drift, to try the procedure)
     python scripts/exp_hardware.py real    (the real outcomes in data/)
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from common import ROOT, save

from driftlimit import fixed_plan, limit, mixed_order, plan
from driftlimit.core import sharp_half_width

BLOCKS = (100, 200, 300, 500, 1000)     # block lengths at which drift is looked for
CLEAR = 4                               # a change counts if it is this many standard errors
AHEAD, STEP = 50, 25                    # rounds to compare with, rounds between reports


def changes(y):
    """(size of change, its standard error at most, block length) for neighbouring blocks."""
    out = []
    for b in BLOCKS:
        m = y[: len(y) // b * b].reshape(-1, b).mean(1)
        out += [(d, np.sqrt(2 / b), b) for d in np.abs(np.diff(m))]
    return out


SLOWEST = CLEAR * np.sqrt(2 / BLOCKS[-1]) / BLOCKS[-1]     # the slowest drift this look could show


def drift_bound(y):
    """The fastest change that is clearly visible, or the slowest that could have been seen."""
    return max([SLOWEST] + [d / b for d, se, b in changes(y) if d > CLEAR * se])


def replay(y, c, rho):
    """Reports in the second half: errors of each method against the next rounds."""
    half, total = y.shape[1] // 2, y.shape[1]
    k = len(c)
    sharp, safe = plan(c, rho, half, kind="sharp"), plan(c, rho, half)
    mixed = fixed_plan(mixed_order(np.abs(c) * np.cbrt(rho), half), c, rho)
    longest = max(len(sharp.weight), len(safe.weight), np.count_nonzero(np.cumsum(mixed.weight != 0)))
    longest = min(longest, half - AHEAD - 1)
    times = np.arange(half + longest, total - AHEAD + 1, STEP)       # T rounds have been taken
    ahead = np.array([c @ y[:, t:t + AHEAD].mean(1) for t in times])

    def errors(p):
        n = min(len(p.weight), longest)
        s, w = p.setting[-n:], p.weight[-n:]
        return np.array([w @ y[s, np.arange(t - n, t)] for t in times]) - ahead

    turn = np.arange(total) % k                                       # one circuit after another, all rounds
    taken = [[y[i, :t][turn[:t] == i] for i in range(k)] for t in times]
    everything = np.array([sum(ci * x.mean() for ci, x in zip(c, xs)) for xs in taken]) - ahead
    usual = np.array([1.96 * np.sqrt(sum(ci**2 * (x.var() / len(x) + 1 / AHEAD) for ci, x in zip(c, xs))) for xs in taken])
    sd = np.sqrt(np.sum(sharp.weight**2) + np.sum(c**2) / AHEAD)
    age = np.arange(len(sharp.weight))[::-1]
    bias = np.sum(np.abs(sharp.weight) * rho[sharp.setting] * age) + np.sum(np.abs(c) * rho) * (AHEAD + 1) / 2
    e = {"sharp plan": errors(sharp), "safe plan": errors(safe), "best mixed": errors(mixed), "average everything": everything}
    return {"times": times, "errors": e, "allowed": sharp_half_width(sd, bias, 0.05), "usual_allowed": usual, "rounds_used": len(sharp.weight),
            "half_width": {"sharp plan": sharp.half_width, "safe plan": safe.half_width, "best mixed": mixed.half_width,
                           "limit": limit(c, rho, half)}}


def bootstrap_low(diff, times, rng, block=500, repeats=4000):
    """2.5% point of the mean of diff, resampling whole blocks of time."""
    n, size = len(diff), max(1, block // STEP)
    starts = rng.integers(0, max(1, n - size + 1), (repeats, int(np.ceil(n / size))))
    picks = (starts[:, :, None] + np.arange(size)).reshape(repeats, -1)[:, :n] % n
    return float(np.quantile(diff[picks].mean(1), 0.025))


def analyse(y, rng):
    first, second = y[:, : y.shape[1] // 2], y[:, y.shape[1] // 2:]
    rho = np.array([drift_bound(row) for row in first])
    drifts = rho > SLOWEST
    rms = lambda x: float(np.sqrt(np.mean(np.square(x))))
    single, held, usual_held, count = [], 0, 0, 0
    for i in range(len(y)):
        r = replay(y[i:i + 1], np.ones(1), rho[i:i + 1])
        ok = np.abs(r["errors"]["sharp plan"]) <= r["allowed"]
        usual_ok = np.abs(r["errors"]["average everything"]) <= r["usual_allowed"]
        single.append({"circuit": i, "rho": rho[i], "clear_drift": bool(drifts[i]), "coverage": ok.mean(), "usual_coverage": usual_ok.mean(), "reports": len(ok),
                       # added after the test: averaging everything, but with the plan's wider allowance
                       "usual_coverage_same_allowance": np.mean(np.abs(r["errors"]["average everything"]) <= r["allowed"]),
                       "allowed": r["allowed"], "rounds_used": r["rounds_used"], "half_width": r["half_width"]["sharp plan"],
                       **{f"rms {m}": rms(e) for m, e in r["errors"].items()}})
        if drifts[i]:
            held, usual_held, count = held + ok.sum(), usual_held + usual_ok.sum(), count + len(ok)
    out = {"rho": rho, "slowest_visible": SLOWEST, "circuits_with_clear_drift": int(drifts.sum()), "single": single}
    if drifts.any():
        out["M"] = {"coverage": held / count, "usual_coverage": usual_held / count, "reports": count, "pass": bool(held / count >= 0.9)}
    for name, pick in (("all", np.ones(len(y), bool)), ("drifting", drifts)):
        if pick.sum() < 2:
            continue
        c = np.full(pick.sum(), 1 / pick.sum())
        r = replay(y[pick], c, rho[pick])
        e = r["errors"]
        low = bootstrap_low(e["average everything"] ** 2 - e["sharp plan"] ** 2, r["times"], rng)
        noise = np.sqrt(np.sum(c**2 * (1 - np.mean(second[pick], 1) ** 2)) / AHEAD)
        out[f"sum_{name}"] = {"first_report": int(r["times"][0]), "circuits": int(pick.sum()), "reports": len(r["times"]), "rounds_used": r["rounds_used"],
                              "half_width": r["half_width"], "allowed": r["allowed"], "noise_of_comparison": noise,
                              "coverage": np.mean(np.abs(e["sharp plan"]) <= r["allowed"]),
                              "usual_coverage": np.mean(np.abs(e["average everything"]) <= r["usual_allowed"]), "rms": {m: rms(x) for m, x in e.items()},
                              "extra_squared_error_of_averaging_low": low}
    if "sum_drifting" in out:
        out["N"] = {"pass": bool(out["sum_drifting"]["extra_squared_error_of_averaging_low"] > 0)}
    broken = [{"circuit": i, "speed": max((d - CLEAR * se) / b for d, se, b in changes(second[i])), "bound": rho[i]} for i in range(len(y))]
    broken = [b for b in broken if b["speed"] > b["bound"]]
    out["O"] = {"bounds_broken": broken, "pass": not broken}
    return out


def windows(y, times):
    """Drawn after the test, for the figure: error of plain averages over the last n rounds, one circuit per round."""
    k, turn, rows = len(y), np.arange(y.shape[1]) % len(y), []
    ahead = np.array([y[:, t:t + AHEAD].mean() for t in times])
    for n in (12, 24, 48, 96, 192, 384, 768, 1536, 3072, None):
        est = [np.mean([y[i, (0 if n is None else t - n):t][turn[(0 if n is None else t - n):t] == i].mean() for i in range(k)]) for t in times]
        rows.append({"rounds": n or float(np.mean(times)), "everything": n is None, "rms": float(np.sqrt(np.mean((np.array(est) - ahead) ** 2)))})
    return rows


def shuffled_control(y, times, rng):
    """The same outcomes in random time order: with the drift destroyed, averaging everything should be fine again."""
    mixed = np.array([rng.permutation(row) for row in y])
    return windows(mixed, times)[-1]["rms"]


def invented(rng, rounds=6000):
    """Ramsey-like circuits whose frequency wanders slowly, with known truth."""
    t = np.arange(rounds) / rounds
    k = np.arange(1, 16)
    wander = (rng.normal(size=15) / k) @ np.cos(np.pi * k[:, None] * t)
    wander *= rng.uniform(0.5, 3) / np.abs(wander).max()              # phase swing of the longest circuit
    length = 2.0 ** np.arange(14)
    mean = np.exp(-length / rng.uniform(5000, 20000))[:, None] * np.sin(rng.uniform(-0.3, 0.3) + length[:, None] / length[-1] * wander)
    return np.where(rng.random(mean.shape) < (1 + mean) / 2, 1, -1)


def one_dry(seed):
    rng = np.random.default_rng([401, seed])
    r = analyse(invented(rng), rng)
    return {"drifting": r["circuits_with_clear_drift"], "coverage": r.get("M", {}).get("coverage"), "usual_coverage": r.get("M", {}).get("usual_coverage"),
            "M": r.get("M", {}).get("pass"), "N": r.get("N", {}).get("pass"), "O": r["O"]["pass"],
            "rms_plan": r.get("sum_drifting", {}).get("rms", {}).get("sharp plan"),
            "rms_all": r.get("sum_drifting", {}).get("rms", {}).get("average everything")}


def load():
    rows = [line.split()[1] for line in (ROOT / "data/ramsey-outcomes.txt").read_text().splitlines() if not line.startswith("#")]
    return np.array([[1 if x == "1" else -1 for x in r] for r in rows])


if __name__ == "__main__":
    if sys.argv[1] == "dry":
        with ProcessPoolExecutor(6) as pool:
            rows = list(pool.map(one_dry, range(60)))
        share = lambda k: {str(v): sum(r[k] is v for r in rows) for v in (True, False, None)}
        save("hardware_dry", {"runs": len(rows), "M": share("M"), "N": share("N"), "O": share("O"), "rows": rows})
    else:
        y = load()
        result = analyse(y, np.random.default_rng(402))
        save("hardware", result)
        pick = result["rho"] > SLOWEST
        times = np.arange(result["sum_drifting"]["first_report"], y.shape[1] - AHEAD + 1, STEP)
        save("hardware_windows", {"rows": windows(y[pick], times), "shuffled_everything": shuffled_control(y[pick], times, np.random.default_rng(403)),
                                  "seconds_per_round": 4.88, "blocks": {str(2**i): y[i].reshape(-1, 100).mean(1) for i in (4, 10, 13)}})
