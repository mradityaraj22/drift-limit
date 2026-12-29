"""Tests S, T and U: two more runs of a real qubit, bounds with a stated confidence, and stronger rivals.

The bounds come from the first half of each run by Proposition 9. The second half is the test, as in
exp_hardware.py: every report is compared with the average of the next 50 outcomes of each circuit.
All methods get the same budget, one outcome per slot. The rivals may tune themselves on the first half
and may use every earlier slot.

Run: python scripts/exp_idle.py dry|real|blocks     (blocks: how much the result depends on choices made
                                                     before the test; done after it, so not a test)
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from common import ROOT, save
from exp_hardware import AHEAD, SLOWEST, STEP, bootstrap_low, invented, load
from exp_hardware import drift_bound as visible_drift
from scipy.stats import norm

from driftlimit import drift_bound, plan
from driftlimit.core import sharp_half_width

BLOCK, GAMMA = 150, 0.01
SAME = 11                                                 # 2,048 idle steps: the longest circuit that both runs have
WINDOWS = (32, 64, 128, 256, 512, 1024, 2048)


def certified(y, block=BLOCK):
    """Proposition 9 on the first half, one setting per row, together at confidence 99%."""
    half = y.shape[1] // 2
    return np.array([drift_bound(row[:half], block, GAMMA / len(y)) for row in y])


def plan_errors(y, c, rho, times, ahead):
    p = plan(c, rho, times[0] - y.shape[1] // 2, kind="sharp")
    n = len(p.weight)
    est = np.array([p.weight @ y[p.setting, np.arange(t - n, t)] for t in times])
    age = np.arange(n)[::-1]
    sd = np.sqrt(np.sum(p.weight**2) + np.sum(c**2) / AHEAD)
    bias = np.sum(np.abs(p.weight) * rho[p.setting] * age) + np.sum(np.abs(c) * rho) * (AHEAD + 1) / 2
    return est - ahead, sharp_half_width(sd, bias, 0.05), n


# ---- rivals: each gives, for one circuit's own outcomes x taken at slots s, its estimate for slot t ----
def window(x, s, t, w):
    use = s >= t - w
    return x[use].mean() if use.any() else x[-1]


def forgetting(x, s, t, w):
    v = np.exp(-(t - s) / w)
    return v @ x / v.sum()


def trend(x, s, t, w):
    """Straight line through the last w slots, read off at the present."""
    use = s >= t - w
    if use.sum() < 4:
        return x[-min(len(x), 4):].mean()
    a, b = np.polyfit(s[use] - t, x[use], 1)
    return float(np.clip(b, -1, 1))


def adaptive(x, s, t, w=None):
    """No tuning: the longest window that agrees with every shorter one (three standard errors)."""
    n, means, best = 8, [], x[-min(8, len(x)):].mean()
    total = np.cumsum(x[::-1])
    while n <= len(x):
        m = total[n - 1] / n
        if any(abs(m - q) > 3 * np.sqrt(1 / k - 1 / n) for k, q in means):
            break
        means.append((n, m))
        best, n = m, 2 * n
    return best


def kalman(x, s, step):
    """Random-walk model with a given variance per slot: mean and variance after each outcome, and the fit."""
    m, v, last, fit = 0.0, 1.0, s[0], 0.0
    out = np.empty((len(x), 2))
    for i, (xi, si) in enumerate(zip(x, s)):
        v += step * (si - last)
        last = si
        noise = max(1 - m * m, 0.05)
        fit += -0.5 * (np.log(v + noise) + (xi - m) ** 2 / (v + noise))
        k = v / (v + noise)
        m, v = m + k * (xi - m), v * (1 - k)
        out[i] = m, v
    return out, fit


def rivals(y, c, times, ahead, windows=WINDOWS):
    k, total = y.shape
    half = total // 2
    slot = [np.arange(i, total, k) for i in range(k)]
    own = [y[i, s] for i, s in enumerate(slot)]
    early = np.arange(half // 2, half - AHEAD + 1, STEP)
    early_ahead = [[y[i, t:t + AHEAD].mean() for t in early] for i in range(k)]
    out = {}

    def run(f, i, ts, w):
        return np.array([f(own[i][: np.searchsorted(slot[i], t)], slot[i][: np.searchsorted(slot[i], t)], t, w) for t in ts])

    for name, f in (("tuned window", window), ("tuned forgetting", forgetting), ("tuned trend", trend)):
        est = 0
        for i in range(k):                                # every circuit gets its own best length from the first half
            loss = [np.mean((run(f, i, early, w * k) - early_ahead[i]) ** 2) for w in windows if w * k <= half] or [0]
            est = est + c[i] * run(f, i, times, windows[int(np.argmin(loss))] * k)
        out[name] = est - ahead
    out["adaptive window"] = sum(c[i] * run(adaptive, i, times, None) for i in range(k)) - ahead
    out["average everything"] = sum(c[i] * run(window, i, times, 10**9) for i in range(k)) - ahead
    est, var = 0, 0
    for i in range(k):
        n = np.searchsorted(slot[i], half)
        steps = 10.0 ** np.arange(-9, -1.5, 0.5)
        step = steps[np.argmax([kalman(own[i][:n], slot[i][:n], q)[1] for q in steps])]
        track, _ = kalman(own[i], slot[i], step)
        last = np.searchsorted(slot[i], times) - 1
        est = est + c[i] * track[last, 0]
        var = var + c[i] ** 2 * (track[last, 1] + step * (times - slot[i][last] + AHEAD / 3) + (1 - track[last, 0] ** 2) / AHEAD)
    out["Kalman filter"] = est - ahead
    return out, norm.isf(0.025) * np.sqrt(var)


def analyse(y, rng, block=BLOCK, windows=WINDOWS):
    k, total = y.shape
    half, rho = total // 2, certified(y, block)
    alone = np.array([certified(y[i:i + 1], block)[0] for i in range(k)])
    seen = np.array([visible_drift(row[:half]) for row in y])
    drifts = seen > SLOWEST
    single = []
    for i in range(k):
        n = len(plan(np.ones(1), alone[i:i + 1], half - AHEAD - STEP, kind="sharp").weight)
        times = np.arange(half + n, total - AHEAD + 1, STEP)
        ahead = np.array([y[i, t:t + AHEAD].mean() for t in times])
        e, allowed, n = plan_errors(y[i:i + 1], np.ones(1), alone[i:i + 1], times, ahead)
        everything = np.array([y[i, :t].mean() for t in times])
        low = bootstrap_low((everything - ahead) ** 2 - e**2, times, rng)
        single.append({"rho": alone[i], "clear_drift": bool(drifts[i]), "reports": len(times), "slots_used": n, "allowed": allowed,
                       "separate_windows": (times[-1] - times[0] + STEP) / (n + AHEAD), "agree": int(np.sum(np.abs(e) <= allowed)),
                       "averaging_agrees_same_allowance": int(np.sum(np.abs(everything - ahead) <= allowed)),
                       "rms_plan": float(np.sqrt(np.mean(e**2))), "rms_everything": float(np.sqrt(np.mean((everything - ahead) ** 2))),
                       "extra_squared_error_of_averaging_low": low})
    pick = drifts if drifts.sum() >= 2 else np.ones(k, bool)
    c = np.full(pick.sum(), 1 / pick.sum())
    n = len(plan(c, rho[pick], half - AHEAD - STEP, kind="sharp").weight)
    times = np.arange(half + n, total - AHEAD + 1, STEP)
    ahead = np.array([c @ y[pick, t:t + AHEAD].mean(1) for t in times])
    e, allowed, n = plan_errors(y[pick], c, rho[pick], times, ahead)
    others, kalman_allowed = rivals(y[pick], c, times, ahead, windows)
    noise = np.sqrt(np.sum(c**2 * (1 - y[pick, half:].mean(1) ** 2)) / AHEAD)
    rms = {"plan": float(np.sqrt(np.mean(e**2))), **{m: float(np.sqrt(np.mean(x**2))) for m, x in others.items()}}
    return {"slots": total, "circuits": k, "circuits_with_clear_drift": int(drifts.sum()), "single": single,
            "agree": sum(r["agree"] for r in single) / sum(r["reports"] for r in single),
            "averaging_agrees_same_allowance": sum(r["averaging_agrees_same_allowance"] for r in single) / sum(r["reports"] for r in single),
            "reports": sum(r["reports"] for r in single), "separate_windows": sum(r["separate_windows"] for r in single),
            "rivals": {"circuits": int(pick.sum()), "reports": len(times), "slots_used": n, "allowed": allowed, "noise_of_comparison": noise,
                       "rms": rms, "plan_agrees": float(np.mean(np.abs(e) <= allowed)),
                       "Kalman_agrees": float(np.mean(np.abs(others["Kalman filter"]) <= kalman_allowed)),
                       "Kalman_allowed": float(np.mean(kalman_allowed))}}


def one_dry(seed):
    rng = np.random.default_rng([605, seed])
    return analyse(invented(rng, 2400)[:12], rng)


def steps(run):
    return [int(r.split()[0]) for r in (ROOT / f"data/idle-run-{run}.txt").read_text().splitlines() if not r.startswith("#")]


def read(run):
    rows = [r.split()[1] for r in (ROOT / f"data/idle-run-{run}.txt").read_text().splitlines() if not r.startswith("#")]
    return np.array([[1 if x == "1" else -1 for x in r] for r in rows])


def other_choices(job):
    """The same analysis with another block length, and with shorter windows for the rivals as well."""
    name, block = job
    y = load() if name == "ramsey" else read(1 if name == "run_1" else 2)
    r = analyse(y, np.random.default_rng(607), block, (4, 8, 16, *WINDOWS))
    single, together = r["single"], r["rivals"]
    return {"block": block, "agree": r["agree"], "allowed_single": [f(x["allowed"] for x in single) for f in (min, max)],
            **{key: together[key] for key in ("plan_agrees", "allowed", "slots_used", "reports", "rms")},
            "steps_2048": {key: single[SAME][key] for key in ("rms_plan", "rms_everything", "extra_squared_error_of_averaging_low")}}


if __name__ == "__main__":
    if sys.argv[1] == "dry":
        with ProcessPoolExecutor(6) as pool:
            rows = list(pool.map(one_dry, range(12)))
        names = rows[0]["rivals"]["rms"]
        save("idle_dry", {"runs": len(rows), "agree": [r["agree"] for r in rows], "plan_agrees": [r["rivals"]["plan_agrees"] for r in rows],
                          "Kalman_agrees": [r["rivals"]["Kalman_agrees"] for r in rows],
                          "averaging_agrees_same_allowance": [r["averaging_agrees_same_allowance"] for r in rows],
                          "median_rms": {m: np.median([r["rivals"]["rms"][m] for r in rows]) for m in names},
                          "longest_circuit_averaging_worse": sum(r["single"][-1]["extra_squared_error_of_averaging_low"] > 0 for r in rows)})
    elif sys.argv[1] == "blocks":
        jobs = [(name, block) for name in ("ramsey", "run_1", "run_2_stabilised") for block in (100, 150, 250, 400, 600)]
        out = {name: [] for name, _ in jobs}
        with ProcessPoolExecutor(6) as pool:
            for (name, _), row in zip(jobs, pool.map(other_choices, jobs)):
                out[name].append(row)
        # the bound that Proposition 9 gives when nothing drifts at all, for the length of run 1
        noise = np.random.default_rng(608).choice([-1.0, 1.0], (20_000, read(1).shape[1] // 2))
        out["bound_without_drift"] = list(np.quantile([drift_bound(x, BLOCK, GAMMA) for x in noise], [0.05, 0.95]))
        save("idle_blocks", out)
    else:
        rng = np.random.default_rng(606)
        assert steps(1)[-1] == steps(2)[SAME] == 2048
        one, two = analyse(read(1), rng), analyse(read(2), rng)
        out = {"run_1": one, "run_2_stabilised": two, "ramsey": analyse(load(), rng),
               "S": {"agree": [one["agree"], two["agree"]], "pass": bool(min(one["agree"], two["agree"]) >= 0.9)},
               "T": {"low": one["single"][-1]["extra_squared_error_of_averaging_low"]},
               "U": {"low": two["single"][SAME]["extra_squared_error_of_averaging_low"]}}
        out["T"]["pass"], out["U"]["pass"] = bool(out["T"]["low"] > 0), bool(out["U"]["low"] <= 0)
        save("idle", out)
