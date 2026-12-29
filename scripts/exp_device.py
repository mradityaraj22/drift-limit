"""Test G: a simulated 4-qubit device whose noise drifts while an energy is measured.

Each shot draws a bit string from the exact quantum state, then flips bits: dephasing flips
X and Y results, readout error flips every result. A density-matrix calculation checks this.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from common import coverage_ok, save

from driftlimit import limit, mixed_order, fixed_plan, plan

N, ANISO, FIELD = 4, 0.6, 0.4
SPEED_PHASE, SPEED_READ = 2e-6, 2e-7
P = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}
TO_Z = {"X": np.array([[1, 1], [1, -1]]) / np.sqrt(2), "Y": np.array([[1, -1j], [1, 1j]]) / np.sqrt(2), "Z": np.eye(2)}


def kron(ms):
    out = np.eye(1)
    for m in ms:
        out = np.kron(out, m)
    return out


def terms():
    """basis -> list of (coefficient, qubits)"""
    t = {b: [((ANISO if b == "Z" else 1.0), (q, q + 1)) for q in range(N - 1)] for b in "XYZ"}
    t["Z"] += [(FIELD, (q,)) for q in range(N)]
    return t


def hamiltonian():
    return sum(h * kron([P[b] if q in qs else P["I"] for q in range(N)]) for b, ts in terms().items() for h, qs in ts)


BITS = (np.arange(2**N)[:, None] >> np.arange(N)[::-1]) & 1
STATE = np.linalg.eigh(hamiltonian())[1][:, 0]


def ideal(b):
    return np.abs(kron([TO_Z[b]] * N) @ STATE) ** 2


def noise_path(kind, n, rng):
    """Dephasing and readout error of each qubit at each shot (time order)."""
    t = np.arange(n)
    f0, e0 = rng.uniform(0.02, 0.08, N) if kind != "wave" else rng.uniform(0.05, 0.15, N), rng.uniform(0.01, 0.03, N)
    if kind == "steady":
        f, e = f0[:, None] + SPEED_PHASE * t, e0[:, None] + SPEED_READ * t
    elif kind == "recovering":
        f, e = f0[:, None] + SPEED_PHASE * t[::-1], e0[:, None] + SPEED_READ * t[::-1]
    else:                                                   # each qubit waves with its own phase
        ph = rng.uniform(0, 2 * np.pi, (N, 1))
        f = f0[:, None] + 0.03 * np.sin(SPEED_PHASE / 0.03 * t + ph)
        e = e0[:, None] + 0.005 * np.sin(SPEED_READ / 0.005 * t + ph)
    assert f.min() >= 0 and f.max() <= 0.5 and e.min() >= 0 and e.max() <= 0.5
    return f, e


def flip(b, f, e):
    return e if b == "Z" else f * (1 - e) + e * (1 - f)


def setup():
    """Coefficients c (largest outcome per basis) and rigorous drift bounds."""
    c, rho = [], []
    for b, ts in terms().items():
        size = sum(abs(h) for h, _ in ts)
        speed = SPEED_READ if b == "Z" else SPEED_PHASE + SPEED_READ
        pr = ideal(b)
        slope = sum(abs(h * (pr @ np.prod(1 - 2 * BITS[:, qs], axis=1))) * 2 * len(qs) * speed for h, qs in ts)
        c.append(size)
        rho.append(slope / size)
    return np.array(c), np.array(rho)


def exact_means(f, e):
    """Mean outcome of each basis for noise values f, e with shape (N, times)."""
    out = []
    for b, ts in terms().items():
        keep = 1 - 2 * flip(b, f, e)
        pr = ideal(b)
        size = sum(abs(h) for h, _ in ts)
        out.append(sum(h * (pr @ np.prod(1 - 2 * BITS[:, qs], axis=1)) * np.prod(keep[list(qs)], axis=0) for h, qs in ts) / size)
    return np.array(out)


def density_matrix_check(rng):
    worst = 0.0
    for _ in range(20):
        f, e = rng.uniform(0, 0.3, N), rng.uniform(0, 0.1, N)
        rho = np.outer(STATE, STATE.conj())
        for q in range(N):
            zq = kron([P["Z"] if j == q else P["I"] for j in range(N)])
            rho = (1 - f[q]) * rho + f[q] * zq @ rho @ zq
        m = exact_means(f[:, None], e[:, None])[:, 0]
        for j, (b, ts) in enumerate(terms().items()):
            val = sum(h * np.prod(1 - 2 * e[list(qs)]) * np.trace(rho @ kron([P[b] if q in qs else P["I"] for q in range(N)])).real
                      for h, qs in ts) / sum(abs(h) for h, _ in ts)
            worst = max(worst, abs(val - m[j]))
    return worst


def shots(rng, setting, f, e):
    """One outcome in [-1, 1] per shot."""
    x = np.empty(len(setting))
    for j, (b, ts) in enumerate(terms().items()):
        at = np.flatnonzero(setting == j)
        bits = BITS[rng.choice(2**N, len(at), p=ideal(b))]
        bits = bits ^ (rng.random((len(at), N)) < flip(b, f[:, at], e[:, at]).T)
        s = 1 - 2 * bits
        x[at] = sum(h * np.prod(s[:, qs], axis=1) for h, qs in ts) / sum(abs(h) for h, _ in ts)
    return x


def one_kind(job):
    kind, seed, budget, reps, methods, c = job
    rng = np.random.default_rng(seed)
    hit, err = np.zeros(len(methods)), np.zeros(len(methods))
    for _ in range(reps):
        f, e = noise_path(kind, budget, rng)
        now = c @ exact_means(f[:, -1:], e[:, -1:])[:, 0]
        for j, (_, s, w, h) in enumerate(methods):
            used = w != 0
            tail = np.arange(budget - len(w), budget)[used]
            est = w[used] @ shots(rng, s[used], f[:, tail], e[:, tail])
            hit[j] += abs(est - now) <= h
            err[j] += (est - now) ** 2
    return [{"drift": kind, "method": m[0], "coverage": hit[j] / reps, "rmse": np.sqrt(err[j] / reps)}
            for j, m in enumerate(methods)]


def sampler_check(rng, n=1_000_000):
    """Largest distance, in standard errors, between sampled means and the formula."""
    worst = 0.0
    for _ in range(3):
        f, e = np.repeat(rng.uniform(0, 0.3, (N, 1)), n, 1), np.repeat(rng.uniform(0, 0.1, (N, 1)), n, 1)
        want = exact_means(f[:, :1], e[:, :1])[:, 0]
        for j in range(3):
            x = shots(rng, np.full(n, j), f, e)
            worst = max(worst, abs(x.mean() - want[j]) / (x.std() / np.sqrt(n)))
    return worst


def main():
    c, rho = setup()
    budget = 200_000
    ours = plan(c, rho, budget)
    sharp = plan(c, rho, budget, kind="sharp")
    mix = fixed_plan(mixed_order(np.abs(c) * np.cbrt(rho), budget), c, rho)
    even = mixed_order(np.ones(3), budget)
    even_w = (c / np.bincount(even))[even]
    even_h = 1.96 * np.sqrt(np.sum(c**2 / np.bincount(even)))
    reps = 1000
    methods = [("plan", ours.setting, ours.weight, ours.half_width),
               ("sharp plan", sharp.setting, sharp.weight, sharp.half_width),
               ("best mixed", mix.setting, mix.weight, mix.half_width),
               ("average everything", even, even_w, even_h)]
    jobs = [(kind, 301 + j, budget, reps, methods, c) for j, kind in enumerate(("steady", "recovering", "wave"))]
    with ProcessPoolExecutor(3) as pool:
        rows = [r for part in pool.map(one_kind, jobs) for r in part]
    sampled = sampler_check(np.random.default_rng(304))
    save("device", {
        "repeats": reps, "budget": budget, "c": c, "rho": rho, "energy_ideal": np.linalg.eigvalsh(hamiltonian())[0],
        "density_matrix_check": density_matrix_check(np.random.default_rng(300)),
        "sampler_check": sampled, "sampler_pass": bool(sampled < 4.5),
        "half_width": {"plan": ours.half_width, "sharp plan": sharp.half_width, "best mixed": mix.half_width, "average everything": even_h},
        "limit": limit(c, rho, budget), "plan_gap": ours.gap, "plan_shots_used": len(ours.weight), "plan_switches": ours.switches,
        "plan_order": ["XYZ"[i] for i in dict.fromkeys(ours.setting)],
        "rows": rows, "pass": all(coverage_ok(r["coverage"], reps) for r in rows if r["method"] in ("plan", "sharp plan")) and ours.gap <= 0.01})


if __name__ == "__main__":
    main()
