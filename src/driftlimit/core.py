"""Best measurement order under bounded drift, its interval, and the limit no method can beat.

Notation: setting i has coefficient c[i] and may drift by at most rho[i] per shot.
Age a = 0 is the last shot, a = 1 the one before it, and so on. The target is
sum_i c[i] * mean_i(age 0). Outcomes lie in [-1, 1].

A plan gives each shot a setting and a weight. Its half-width is
    z * sqrt(sum v^2) + sum |v| * rho * age,     z = sqrt(2 log(2/delta)),
the first part for chance (Hoeffding-Azuma) and the second for drift.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, minimize


def z_hoeffding(delta):
    return float(np.sqrt(2 * np.log(2 / delta)))


def _check(c, rho):
    c, rho = np.atleast_1d(np.asarray(c, float)), np.atleast_1d(np.asarray(rho, float))
    if c.shape != rho.shape or c.ndim != 1:
        raise ValueError("c and rho must be lists of the same length")
    if not (np.isfinite(c).all() and np.isfinite(rho).all()) or (c == 0).any() or (rho < 0).any():
        raise ValueError("need finite, non-zero c and finite rho >= 0")
    return c, rho


def _runs(lam, rho, shots):
    """Upper envelope of max_i (lam_i - rho_i a)+ on whole ages 0..shots-1, as (setting, first, stop)."""
    a, runs = 0, []
    while a < shots:
        val = lam - rho * a
        top = val.max()
        if top <= 0:
            break
        tie = np.flatnonzero(val >= top - 1e-15 * abs(top))
        i = int(tie[np.argmin(rho[tie])])                  # flattest line stays on top longest
        stop = shots if rho[i] == 0 else min(shots, int(np.ceil(lam[i] / rho[i])))
        flatter = rho < rho[i]
        if flatter.any():
            cross = (lam[i] - lam[flatter]) / (rho[i] - rho[flatter])
            stop = min(stop, int(np.floor(cross.min())) + 1)
        stop = max(stop, a + 1)
        runs.append((i, a, stop))
        a = stop
    return runs


def _sums(lam_i, rho_i, first, stop):
    """Sum of f and of f^2 for f = lam_i - rho_i a over ages first..stop-1 (f >= 0 there)."""
    n = stop - first
    mid = (first + stop - 1) / 2
    f = lam_i - rho_i * mid
    return n * f, n * f * f + rho_i**2 * n * (n * n - 1) / 12


def _energy(lam, rho, shots):
    """g = sum over ages of the squared envelope, and its gradient."""
    g, grad = 0.0, np.zeros(len(lam))
    for i, first, stop in _runs(lam, rho, shots):
        s1, s2 = _sums(lam[i], rho[i], first, stop)
        g += s2
        grad[i] += 2 * s1
    return g, grad


def _horizon(shots):
    return 2**53 if shots is None else int(shots)


def _groups(c, rho):
    """Settings with the same drift bound share one line of the envelope."""
    r, inv = np.unique(rho, return_inverse=True)
    return np.bincount(inv, np.abs(c)), r, inv


def _merge_close(rho, tol):
    """Treat bounds within a factor 1 + tol of each other as equal (the larger one is used)."""
    order = np.argsort(rho)[::-1]
    out, top = rho.copy(), None
    for i in order:
        if top is None or rho[i] * (1 + tol) < top:
            top = rho[i]
        out[i] = top
    return out


def _solve_levels(cg, r, shots, z):
    """max cg.lam subject to sum of squared envelope <= z^2. Returns a feasible lam (rescaled).

    Any feasible lam gives a true lower bound on every plan, so an imperfect search can only
    make the reported gap look larger, never smaller.
    """
    if shots == 2**53 and (r == 0).any():
        raise ValueError("a setting that never drifts needs a finite number of shots")
    scale = max((3 * r.max() * z * z) ** (1 / 3), z / np.sqrt(shots))
    start = scale * (0.5 + 0.5 * np.arange(len(r), 0, -1)[::-1] / len(r))

    def feasible(lam):
        lam = np.maximum(lam, 0)
        f = lambda s: _energy(s * lam, r, shots)[0] - z * z
        hi = 1.0
        while f(hi) < 0:
            hi *= 2
        return lam * brentq(f, 0, hi, xtol=1e-14, rtol=1e-13)

    starts = [feasible(start), feasible(np.full(len(r), scale))]
    if r.max() > 0:
        starts.append(feasible(scale * (r + r.max()) / (2 * r.max())))
    for tol in (1e-6, 1e-3):                                # nearly equal lines: start from the merged problem
        near = _merge_close(r, tol)
        if len(np.unique(near)) < len(np.unique(r)):
            cm, rm, inv = _groups(cg, near)
            starts.append(feasible(_solve_levels(cm, rm, shots, z)[inv]))
    best = max(starts, key=lambda lam: cg @ lam)
    for first in starts:
        u = np.max(first)
        res = minimize(lambda x: -(cg @ x), first / u, jac=lambda x: -cg, method="SLSQP",
                       constraints={"type": "ineq",
                                    "fun": lambda x: 1 - _energy(np.maximum(x, 0) * u, r, shots)[0] / z**2,
                                    "jac": lambda x: -_energy(np.maximum(x, 0) * u, r, shots)[1] * u / z**2},
                       bounds=[(0, None)] * len(r), options={"maxiter": 500, "ftol": 1e-14})
        if np.isfinite(res.x).all() and (res.x > 0).any():
            cand = feasible(res.x * u)
            if cg @ cand > cg @ best:
                best = cand
    return best


def floor(c, rho, shots=None, delta=0.05):
    """The smallest half-width any plan of this kind can have (time may be shared within a shot)."""
    c, rho = _check(c, rho)
    cg, r, _ = _groups(c, rho)
    return float(cg @ _solve_levels(cg, r, _horizon(shots), z_hoeffding(delta)))


def mixed_floor(c, rho, delta=0.05):
    """Best half-width when settings are mixed evenly through time, slow drift, unlimited shots.

    The best shares are proportional to |c| rho^(1/3), and the result is the sum of the
    half-widths each setting would have if it had the machine to itself (Proposition 2).
    """
    c, rho = _check(c, rho)
    return float(np.sum(np.abs(c) * np.cbrt(3 * z_hoeffding(delta) ** 2 * rho)))


def limit(c, rho, shots=None, delta=0.05):
    """A half-width that NO method can promise to beat, adaptive or not (Theorem 2).

    Two devices are built that both obey the drift bounds, differ by twice this value in the
    target, and cannot be told apart well enough by any choice of settings.
    """
    c, rho = _check(c, rho)
    cg, r, _ = _groups(c, rho)
    n = _horizon(shots)
    budget = float(np.log(1 / (4 * delta * (1 - delta))))
    lam = _solve_levels(cg, r, n, np.sqrt(budget))

    def spent(s):
        # -log(1 - e^2) summed over ages; series of closed forms is avoided, ages are summed directly
        total = 0.0
        for i, first, stop in _runs(s * lam, r, n):
            if stop - first > 5_000_000:                    # smooth: midpoint sums over equal chunks
                edges = np.linspace(first, stop, 2_000_001)
                e = s * lam[i] - r[i] * ((edges[1:] + edges[:-1] - 1) / 2)
                w = np.diff(edges)
            else:
                e, w = s * lam[i] - r[i] * np.arange(first, stop), 1.0
            if e.max() >= 1:
                return np.inf
            total += float(np.sum(-np.log1p(-e * e) * w))
        return total

    lo, hi = 0.0, 1.0
    for _ in range(80):                                     # keep the feasible end
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if spent(mid) <= budget else (lo, mid)
    return float(cg @ (lo * lam))


def best_weights(setting_by_age, c, rho, z):
    """Best weights for a given order. Returns (weights by age, half-width)."""
    c, rho = _check(c, rho)
    s = np.asarray(setting_by_age)
    ages = [np.flatnonzero(s == i) for i in range(len(c))]
    if any(len(a) == 0 for a in ages):
        return None, np.inf
    pre = []
    for i, a in enumerate(ages):
        b = rho[i] * a
        cum = np.cumsum(b)
        pre.append((b, cum, np.arange(1, len(b) + 1) * b - cum))

    def solve(m):
        lam = np.empty(len(c))
        sq = 0.0
        for i, (b, cum, need_at) in enumerate(pre):
            need = abs(c[i]) * m
            n = int(np.searchsorted(need_at, need, side="left"))
            n = max(n, 1)
            lam[i] = (need + cum[n - 1]) / n
            sq += float(np.sum((lam[i] - b[:n]) ** 2))
        return lam, sq

    hi = 1.0
    while solve(hi)[1] < z * z:
        hi *= 2
    m = brentq(lambda m: solve(m)[1] - z * z, 0, hi, xtol=1e-15 * hi, rtol=1e-13)
    lam, _ = solve(m)
    v = np.zeros(len(s))
    for i, a in enumerate(ages):
        w = np.maximum(lam[i] - pre[i][0], 0)
        v[a] = c[i] * w / w.sum()
    return v, half_width(s, v, rho, z)


def half_width(setting_by_age, v, rho, z):
    age = np.arange(len(v))
    return float(z * np.sqrt(np.sum(v * v)) + np.sum(np.abs(v) * np.asarray(rho)[setting_by_age] * age))


@dataclass(frozen=True)
class Plan:
    """Settings and weights in time order: entry 0 is measured first, the last entry last."""
    setting: np.ndarray
    weight: np.ndarray
    rho: np.ndarray
    delta: float
    half_width: float
    floor: float

    @property
    def gap(self):
        """How far this whole-shot plan can be from the best one. A certificate, not an estimate."""
        return self.half_width / self.floor - 1

    @property
    def switches(self):
        return int(np.count_nonzero(np.diff(self.setting)))

    def interval(self, outcomes):
        x = np.asarray(outcomes, float)
        if x.shape != self.weight.shape:
            raise ValueError("need one outcome per shot of the plan")
        if (np.abs(x) > 1).any():
            raise ValueError("outcomes must lie in [-1, 1]")
        mid = float(self.weight @ x)
        return mid - self.half_width, mid + self.half_width

    def half_width_if(self, factor):
        """Half-width if every drift bound were multiplied by factor, with the same data."""
        z = z_hoeffding(self.delta)
        return half_width(self.setting[::-1], self.weight[::-1], factor * self.rho, z)


def _share(settings, weights, n):
    """Spread n shots over tied settings in proportion to weights, as evenly as possible."""
    w = np.asarray(weights) / np.sum(weights)
    if len(settings) == 1:
        return np.full(n, settings[0])
    marks = [(np.arange(1, int(np.ceil(n * wi)) + 2) - 0.5) / wi for wi in w]
    pos = np.concatenate(marks)
    who = np.concatenate([np.full(len(m), s) for m, s in zip(marks, settings)])
    return who[np.argsort(pos, kind="stable")][:n]


def plan(c, rho, shots, delta=0.05):
    """The near-best plan for at most `shots` shots: slowest drift first, fastest drift last."""
    c, rho = _check(c, rho)
    shots = int(shots)
    if shots < len(c):
        raise ValueError("need at least one shot per setting")
    z = z_hoeffding(delta)
    cg, r, _ = _groups(c, rho)
    low = float(cg @ _solve_levels(cg, r, shots, z))
    best = (np.inf, None, None)
    for tol in (0, 1e-6, 1e-4, 1e-2):                       # merging nearly equal bounds changes only the order
        s = _order(c, _merge_close(rho, tol), shots, z)
        v, h = best_weights(s, c, rho, z)                   # weights and half-width use the true bounds
        if h < best[0]:
            best = (h, s, v)
        if best[0] <= low * (1 + 1e-4):
            break
    h, s, v = best
    used = np.flatnonzero(v)[-1] + 1
    s, v = s[:used], v[:used]
    return Plan(s[::-1].copy(), v[::-1].copy(), rho, delta, h, low)


def _order(c, rho, shots, z):
    """Setting at each age, read off the envelope."""
    cg, r, inv = _groups(c, rho)
    lam = _solve_levels(cg, r, shots, z)
    s = np.empty(0, int)
    for g, first, stop in _runs(lam, r, shots):
        members = np.flatnonzero(inv == g)
        s = np.concatenate([s, _share(members, np.abs(c[members]), stop - first)])
    if len(s) < shots:                                      # older shots than these have no use
        s = np.concatenate([s, np.full(min(shots - len(s), len(c)), s[-1])])
    missing = [i for i in range(len(c)) if i not in s]      # only for very small plans
    for k, i in enumerate(missing):
        s[len(s) - 1 - k] = i
    return s


def mixed_order(shares, shots):
    """Settings mixed through time as evenly as possible, in the given shares."""
    return _share(np.arange(len(shares)), shares, int(shots))


def fixed_plan(setting_in_time, c, rho, delta=0.05):
    """Best weights and a valid interval for an order chosen by someone else."""
    c, rho = _check(c, rho)
    s = np.asarray(setting_in_time)
    v, h = best_weights(s[::-1], c, rho, z_hoeffding(delta))
    return Plan(s.copy(), v[::-1].copy(), rho, delta, h, floor(c, rho, len(s), delta))
