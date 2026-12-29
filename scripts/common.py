"""Small helpers shared by the experiment scripts."""
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]


def save(name, data):
    def plain(o):
        if isinstance(o, np.generic):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    path = ROOT / "results" / f"{name}.json"
    path.write_text(json.dumps(data, indent=1, default=plain) + "\n")
    print(f"wrote {path.relative_to(ROOT)}")


def coverage_ok(rate, repeats, wanted=0.95):
    return bool(rate >= wanted - 3 * np.sqrt(wanted * (1 - wanted) / repeats))


def random_problem(rng, k, rho_low, rho_high, c_low=0.1):
    c = np.exp(rng.uniform(np.log(c_low), 0, k)) * rng.choice([-1, 1], k)
    rho = np.exp(rng.uniform(np.log(rho_low), np.log(rho_high), k))
    return c, rho


def estimates(rng, means, weight, repeats, chunk=2_000_000):
    """Weighted sums of +-1 outcomes with the given mean at each shot, `repeats` times."""
    n = len(weight)
    p = ((1 + means) / 2).astype(np.float32)
    rows = max(1, chunk // n)
    out = []
    for start in range(0, repeats, rows):
        m = min(rows, repeats - start)
        x = rng.random((m, n), dtype=np.float32) < p
        out.append(2 * (x @ weight) - weight.sum())
    return np.concatenate(out)
