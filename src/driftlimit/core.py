"""Best measurement order under bounded drift, its interval, and the limit no method can beat.

Notation: setting i has coefficient c[i] and may drift by at most rho[i] per shot.
Age a = 0 is the last shot, a = 1 the one before it, and so on. The target is
sum_i c[i] * mean_i(age 0). Outcomes lie in [-1, 1].

A plan gives each shot a setting and a weight. Its half-width is
    z * sqrt(sum v^2) + sum |v| * rho * age,     z = sqrt(2 log(2/delta)),
the first part for chance (Hoeffding-Azuma) and the second for drift. This "safe" interval holds
for any number of shots. The "sharp" interval replaces Hoeffding by the normal distribution. It
needs independent shots and many of them, and it is the shorter one.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import norm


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
    half-widths each setting would have if it had the machine to itself (Proposition 5).
    """
    c, rho = _check(c, rho)
    return float(np.sum(np.abs(c) * np.cbrt(3 * z_hoeffding(delta) ** 2 * rho)))


def limit(c, rho, shots=None, delta=0.05):
    """No method, adaptive or not, can guarantee a half-width below this one (Theorem 6).

    Two machines are built that both obey the drift bounds and differ by twice this value in the
    target. The value is the largest found for which even the best test between them errs more
    than delta. With few shots the error is bounded by Cauchy-Schwarz; with many it is computed.
    """
    c, rho = _check(c, rho)
    if not 0 < delta < 0.5:
        raise ValueError("delta must lie between 0 and 1/2")
    cg, r, _ = _groups(c, rho)
    n = _horizon(shots)
    budget = float(np.log(1 / (4 * delta * (1 - delta))))

    def largest(lam, spare):
        """Largest multiple of lam that leaves something to spare: spare(s * lam) > 0."""
        f = lambda s: spare(s * lam) if (s * lam).max() < 1 else -1.0
        if f(1.0) > 0:
            return float(cg @ lam)
        s = brentq(f, 1e-3, 1.0, xtol=1e-10)
        while f(s) <= 0:                                    # end on the allowed side
            s -= 1e-9
        return float(cg @ (s * lam))

    def simple(lam):
        e, count = _heights(lam, r, n)
        return budget - float(np.sum(-np.log1p(-e * e) * count))

    def computed(lam):
        return error_of_best_test(*_heights(lam, r, n)) - delta

    best = largest(_solve_levels(cg, r, n, np.sqrt(budget)), simple)
    z = norm.ppf(1 - delta)
    lam = 1.2 * _solve_levels(cg, r, n, z)
    e, count = _heights(lam, r, n)
    if e.max() <= 0.2 and count.sum() >= 200:               # smooth enough for the numerical integral
        best = max(best, largest(lam, computed))
    return best


def _heights(lam, r, shots, nodes=500):
    """Height of the envelope at each age, with neighbouring ages grouped when there are many."""
    e, count = [], []
    for i, first, stop in _runs(lam, r, shots):
        edges = np.unique(np.linspace(first, stop, min(stop - first, nodes) + 1).astype(np.int64))
        e.append(lam[i] - r[i] * ((edges[1:] + edges[:-1] - 1) / 2))
        count.append(np.diff(edges))
    return (np.concatenate(e), np.concatenate(count)) if e else (np.zeros(1), np.ones(1))


_T, _W = np.polynomial.legendre.leggauss(80)


def error_of_best_test(e, count):
    """Error of the likelihood-ratio test between shots with means +e and -e.

    P(S < 0) + P(S = 0) / 2 for S = sum of +-1 outcomes times log((1+e)/(1-e)), by the
    Gil-Pelaez inversion of the characteristic function. Good for many shots with small e.
    """
    w = np.log1p(e) - np.log1p(-e)
    top = 8.5 / np.sqrt(np.sum(count * w * w * (1 - e * e)))
    t = top * (_T + 1) / 2
    tw = t[:, None] * w
    phi = np.exp((np.log(np.cos(tw) + 1j * e * np.sin(tw)) * count).sum(1))
    return float(0.5 - np.sum(_W * phi.imag / t) * top / 2 / np.pi)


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


def _parts(setting_by_age, v, rho):
    """Largest standard deviation and largest drift error of the estimate."""
    return float(np.sqrt(np.sum(v * v))), half_width(setting_by_age, v, rho, 0.0)


def sharp_half_width(sd, bias, delta):
    """H with P(|bias + sd N| > H) = delta for a standard normal N."""
    b = bias / sd
    miss = lambda h: norm.sf(h - b) + norm.sf(h + b) - delta
    return sd * brentq(miss, 0, b + norm.isf(delta / 2) + 1, xtol=1e-12)


@dataclass(frozen=True)
class Plan:
    """Settings and weights in time order: entry 0 is measured first, the last entry last.

    floor is the shortest half-width of any safe plan. It is nan for a sharp plan.
    """
    setting: np.ndarray
    weight: np.ndarray
    rho: np.ndarray
    delta: float
    half_width: float
    floor: float
    kind: str = "safe"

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
        s, v = self.setting[::-1], self.weight[::-1]
        if self.kind == "sharp":
            return sharp_half_width(*_parts(s, v, factor * self.rho), self.delta)
        return half_width(s, v, factor * self.rho, z_hoeffding(self.delta))


def _share(settings, weights, n):
    """Spread n shots over tied settings in proportion to weights, as evenly as possible."""
    w = np.asarray(weights) / np.sum(weights)
    if len(settings) == 1:
        return np.full(n, settings[0])
    marks = [(np.arange(1, int(np.ceil(n * wi)) + 2) - 0.5) / wi for wi in w]
    pos = np.concatenate(marks)
    who = np.concatenate([np.full(len(m), s) for m, s in zip(marks, settings)])
    return who[np.argsort(pos, kind="stable")][:n]


def plan(c, rho, shots, delta=0.05, kind="safe"):
    """The near-best plan for at most `shots` shots: slowest drift first, fastest drift last."""
    c, rho = _check(c, rho)
    shots = int(shots)
    if shots < len(c):
        raise ValueError("need at least one shot per setting")
    if kind == "safe":
        s, v, h, low = _plan_for(c, rho, shots, z_hoeffding(delta))
    elif kind == "sharp":                                   # z sets the balance of chance and drift
        if not 0 < delta < 0.5:
            raise ValueError("a sharp plan needs delta between 0 and 1/2")
        cg, r, _ = _groups(c, rho)

        def size(z):                                        # sd and drift error of the shared-shot optimum
            lam = _solve_levels(cg, r, shots, z)
            total = sum(_sums(lam[i], r[i], first, stop)[0] for i, first, stop in _runs(lam, r, shots))
            sd = z * cg.sum() / total
            return sharp_half_width(sd, cg @ lam - z * sd, delta)

        # The minimum is flat, so two decimals cost about two millionths and give the same plan on every computer.
        z = round(minimize_scalar(size, bounds=(0.3, max(4, 2 * norm.isf(delta))), method="bounded", options={"xatol": 1e-3}).x, 2)
        s, v, _, _ = _plan_for(c, rho, shots, z)
        h, low = sharp_half_width(*_parts(s, v, rho), delta), np.nan
    else:
        raise ValueError("kind must be 'safe' or 'sharp'")
    used = np.flatnonzero(v)[-1] + 1
    s, v = s[:used], v[:used]
    return Plan(s[::-1].copy(), v[::-1].copy(), rho, delta, h, low, kind)


def _plan_for(c, rho, shots, z):
    """Order and weights that make z * sd + bias small, that value, and a lower bound on it."""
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
    return s, v, h, low


def _order(c, rho, shots, z):
    """Setting at each age, read off the envelope."""
    cg, r, inv = _groups(c, rho)
    lam = _solve_levels(cg, r, shots, z)
    s = np.empty(0, int)
    for g, first, stop in _runs(lam, r, shots):
        members = np.flatnonzero(inv == g)                  # tied settings: one block each, cut by weight
        height = np.cumsum(lam[g] - r[g] * np.arange(first, stop))
        cuts = np.cumsum(np.abs(c[members])) / np.abs(c[members]).sum() * height[-1]
        block = np.minimum(np.searchsorted(cuts, height - 1e-12 * height[-1]), len(members) - 1)
        s = np.concatenate([s, members[block]])
    if len(s) < shots:                                      # older shots than these have no use
        s = np.concatenate([s, np.full(min(shots - len(s), len(c)), s[-1])])
    for i in np.setdiff1d(np.arange(len(c)), s):            # only for very small plans: take the oldest shot
        s[np.flatnonzero(np.bincount(s)[s] > 1)[-1]] = i    # of a setting that has another one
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


def drift_bound(outcomes, block, gamma=0.01, spacing=1):
    """A drift bound from calibration data of one setting, in time order (Proposition 9).

    With probability at least 1 - gamma it is no smaller than the fastest mean change between
    neighbouring blocks. So it covers a drift that shows its top speed for two neighbouring blocks.
    It cannot see a faster change inside a block, or one that starts after the calibration.
    For K settings together, call it for each one with gamma / K.
    spacing is the time between two of these outcomes, counted in shots.
    """
    x = np.asarray(outcomes, float)
    m = x[: len(x) // block * block].reshape(-1, block).mean(1)
    if len(m) < 2 or not 0 < gamma < 1:
        raise ValueError("need at least two blocks and gamma between 0 and 1")
    return float((np.abs(np.diff(m)).max() + 2 * np.sqrt(np.log(1 / gamma) / block)) / (block * spacing))


def add_dead_time(setting_in_time, gap):
    """The same order with `gap` lost shots (-1) at each change of setting."""
    s = np.asarray(setting_in_time)
    cuts = np.flatnonzero(np.diff(s)) + 1
    return np.insert(s, np.repeat(cuts, gap), -1)


def small_plan(c, rho, shots, delta=0.05):
    """A better order for a handful of shots, where rounding matters: start from plan() and try
    every change of one shot and every swap of two, until nothing helps. Meant for up to about 30 shots."""
    c, rho = _check(c, rho)
    z, k, shots = z_hoeffding(delta), len(c), int(shots)
    first = plan(c, rho, shots, delta).setting[::-1]
    slow = np.argsort(rho)[::-1]
    starts = [np.concatenate([first, np.full(shots - len(first), slow[-1])]),
              np.resize(slow, shots)]                       # by age: fastest first, then in turn
    best_s, best_h = None, np.inf
    for s in starts:
        h, better = best_weights(s, c, rho, z)[1], True
        while better:
            better, tries = False, []
            for a in range(shots):
                tries += [(a, a, i, i) for i in range(k) if i != s[a]]
                tries += [(a, b, s[b], s[a]) for b in range(a + 1, shots) if s[a] != s[b]]
            for a, b, x, y in tries:
                new = s.copy()
                new[a], new[b] = x, y
                hn = best_weights(new, c, rho, z)[1]
                if hn < h * (1 - 1e-12):
                    s, h, better = new, hn, True
        if h < best_h:
            best_s, best_h = s, h
    return fixed_plan(best_s[::-1], c, rho, delta)
