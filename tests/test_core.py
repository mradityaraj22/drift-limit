import itertools

import numpy as np
import pytest
from scipy.stats import binom, norm

from driftlimit import add_dead_time, best_weights, drift_bound, error_of_best_test, fixed_plan, floor, limit, plan, small_plan
from driftlimit.core import _energy, _runs, z_hoeffding


def test_envelope_matches_direct_sum():
    rng = np.random.default_rng(10)
    for _ in range(200):
        k = rng.integers(1, 6)
        lam, rho, n = rng.uniform(0, 1, k), rng.uniform(0, 0.05, k), int(rng.integers(1, 200))
        env = np.maximum((lam[:, None] - rho[:, None] * np.arange(n)).max(0), 0)
        assert _energy(lam, rho, n)[0] == pytest.approx((env**2).sum(), rel=1e-10)
        covered = sum(b - a for _, a, b in _runs(lam, rho, n))
        assert covered >= np.count_nonzero(env)


def test_one_setting_closed_form():
    # many shots, slow drift: half-width -> (3 rho z^2)^(1/3)
    rho = 1e-7
    assert floor([1], [rho]) == pytest.approx((3 * rho * z_hoeffding(0.05) ** 2) ** (1 / 3), rel=1e-3)


def test_no_drift_is_the_usual_interval():
    c, n = np.array([1.0, 0.5, 0.25]), 7000
    usual = z_hoeffding(0.05) * c.sum() / np.sqrt(n)        # best split without drift is by |c|
    assert floor(c, [0, 0, 0], n) == pytest.approx(usual, rel=1e-6)
    assert plan(c, [0, 0, 0], n).half_width == pytest.approx(usual, rel=1e-5)


def test_eight_times_steadier_is_twice_as_accurate():
    c, rho = [1, 0.4, 0.7], np.array([3e-7, 1e-6, 2e-7])
    assert floor(c, rho) / floor(c, rho / 8) == pytest.approx(2, rel=1e-2)


def test_every_order_small():
    rng = np.random.default_rng(11)
    z = z_hoeffding(0.05)
    for _ in range(6):
        k, n = int(rng.integers(2, 4)), 6
        c, rho = rng.uniform(0.2, 1, k), rng.uniform(0, 0.5, k)
        best = min(best_weights(np.array(s), c, rho, z)[1] for s in itertools.product(range(k), repeat=n))
        assert floor(c, rho, n) <= best + 1e-6


def test_order_and_switches():
    c, rho = [1, 1, 1], [1e-5, 4e-5, 2e-5]
    p = plan(c, rho, 100_000)
    order = [int(p.setting[0])] + [int(b) for a, b in zip(p.setting, p.setting[1:]) if a != b]
    assert order == [0, 2, 1]                               # slowest first, fastest last
    assert p.switches == 2 and p.gap < 0.01


def test_weights_sum_to_coefficients():
    c, rho = np.array([1, -0.6, 0.3]), np.array([1e-4, 1e-4, 3e-4])
    p = plan(c, rho, 5000)
    assert np.allclose([p.weight[p.setting == i].sum() for i in range(3)], c)
    assert p.half_width == pytest.approx(p.half_width_if(1))


def test_limit_constant_and_ratios():
    for delta in (0.05, 0.01):
        c, rho = [1, 0.5], [1e-7, 5e-7]
        lo, safe = limit(c, rho, delta=delta), floor(c, rho, delta=delta)
        assert safe / lo == pytest.approx((2 * np.log(2 / delta) / norm.isf(delta) ** 2) ** (1 / 3), rel=5e-3)
        sharp = plan(c, rho, 400_000, delta=delta, kind="sharp").half_width
        assert lo < sharp < 1.01 * lo


def test_error_of_best_test_against_exact_binomial():
    for n in (200, 201, 1000, 5001):
        e = 1.6 / np.sqrt(n)
        x = np.arange(n + 1)
        exact = binom.pmf(x, n, (1 + e) / 2) @ (np.where(2 * x < n, 1, 0) + np.where(2 * x == n, 0.5, 0))
        assert error_of_best_test(np.array([e]), np.array([n])) == pytest.approx(exact, abs=1e-3)


def test_error_of_best_test_against_simulation():
    rng = np.random.default_rng(13)
    e = np.maximum(0.1 - 3e-4 * np.arange(400), 0)
    e = e[e > 0]
    s = np.where(rng.random((100_000, len(e))) < (1 + e) / 2, 1, -1) @ np.log((1 + e) / (1 - e))
    assert error_of_best_test(e, np.ones(len(e))) == pytest.approx(np.mean(s < 0), abs=0.005)


def test_sharp_without_drift_is_the_normal_interval():
    p = plan([1, 0.5], [0, 0], 9000, kind="sharp")
    assert p.half_width == pytest.approx(1.95996 * 1.5 / np.sqrt(9000), rel=1e-4)


def test_tied_settings_need_few_switches():
    p = plan([1, 2, 1, 0.5], [1e-5, 1e-5, 1e-5, 1e-6], 100_000)
    assert p.switches == 3 and p.gap < 1e-3


def test_rounding_loss_is_below_the_bound():
    rng = np.random.default_rng(14)
    for _ in range(40):
        k = int(rng.integers(2, 6))
        c, rho = rng.uniform(0.2, 1, k), 10 ** rng.uniform(-6, -3, k)
        p = plan(c, rho, 400_000)
        assert len(p.weight) < 400_000 - k
        assert p.half_width <= p.floor + (k - 1) * np.sum(c * rho) + 1e-9


def test_sharp_reaches_the_limit_for_small_delta():
    with pytest.raises(ValueError):
        plan([1], [1e-5], 1000, delta=0.6, kind="sharp")
    c, rho, delta = [1, 0.4], [1e-8, 1e-7], 1e-6
    assert plan(c, rho, 2_000_000, delta=delta, kind="sharp").half_width < 1.001 * limit(c, rho, 2_000_000, delta=delta)


def test_more_shots_stop_helping():
    c, rho = [1, 0.5], [1e-4, 3e-4]
    assert plan(c, rho, 10**5).half_width == pytest.approx(plan(c, rho, 10**6).half_width)
    assert plan(c, rho, 10**6).weight.size < 10_000


def test_any_order_never_beats_floor():
    rng = np.random.default_rng(12)
    c, rho = np.array([1, 0.5, 0.8]), np.array([1e-3, 3e-3, 0])
    for _ in range(50):
        p = fixed_plan(rng.integers(0, 3, 800), c, rho)
        assert p.half_width >= p.floor * (1 - 1e-9)


@pytest.mark.parametrize("c,rho", [([1, 0], [1, 1]), ([1], [-1]), ([1, 2], [1]), ([np.nan], [1])])
def test_bad_input(c, rho):
    with pytest.raises(ValueError):
        floor(c, rho, 10)


@pytest.mark.parametrize("diff", [0, 1e-15, 1e-12, 1e-9, 1e-7, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1])
def test_nearly_equal_drift_bounds(diff):
    """Found by the device experiment: bounds that differ only by rounding gave a useless plan."""
    c, rho = [3.0, 3.0, 3.4], np.array([6.4625e-6, 6.4625e-6 * (1 + diff), 2.87e-7])
    p = plan(c, rho, 200_000)
    assert p.gap < 0.01
    assert p.half_width == pytest.approx(plan(c, [6.4625e-6, 6.4625e-6, 2.87e-7], 200_000).half_width, rel=diff + 0.01)


def test_drift_bound_formula_and_confidence():
    x = np.concatenate([np.ones(10), -np.ones(10), -np.ones(7)])          # last, incomplete block is dropped
    assert drift_bound(x, 10, 0.05, spacing=3) == pytest.approx((2 + 2 * np.sqrt(np.log(20) / 10)) / 30)
    rng, rho, b = np.random.default_rng(31), 2e-3, 100
    mean = rho * np.arange(2 * b) - rho * b                               # top speed all the time
    r = np.array([drift_bound(np.where(rng.random(2 * b) < (1 + mean) / 2, 1, -1), b, 0.2) for _ in range(4000)])
    assert np.mean(r >= rho) >= 0.8
    with pytest.raises(ValueError):
        drift_bound(np.ones(15), 10)


def test_dead_time_is_lost_time():
    s = add_dead_time([0, 0, 1, 2, 2], 3)
    assert s.tolist() == [0, 0, -1, -1, -1, 1, -1, -1, -1, 2, 2]
    c, rho, z = np.array([1, -0.5]), np.array([1e-4, 2e-3]), z_hoeffding(0.05)
    p = plan(c, rho, 3000)
    late = add_dead_time(p.setting, 40)[::-1]
    v, h = best_weights(late, c, rho, z)
    assert (v[late == -1] == 0).all()
    assert p.half_width < h <= p.floor + 41 * np.sum(np.abs(c) * rho)


def test_small_plan_is_a_valid_better_plan():
    rng = np.random.default_rng(32)
    for _ in range(5):
        c, rho = rng.uniform(0.2, 1, 2), rng.uniform(0, 0.5, 2)
        q = small_plan(c, rho, 7)
        assert floor(c, rho, 7) - 1e-9 <= q.half_width <= plan(c, rho, 7).half_width + 1e-12
        assert [q.weight[q.setting == i].sum() for i in range(2)] == pytest.approx(list(c))


def test_plan_for_very_few_shots_measures_every_setting():
    """Found by a check of the proofs: this problem once stopped with an error, because the only shot of one
    setting was given to another."""
    rng = np.random.default_rng(77)
    cases = [([0.1, 1, 0.1], [0.01, 0.02, 0.03], 4)]
    for _ in range(24):                                     # the kind of problem where this happened most
        k = int(rng.integers(3, 6))
        cases.append((rng.choice([0.05, 0.3, 1, 3], k), 10.0 ** rng.uniform(-2, -0.5, k), k + int(rng.integers(0, 2))))
    for c, rho, shots in cases:
        p = plan(c, rho, shots)
        assert np.allclose(np.bincount(p.setting, p.weight, len(c)), c)
        assert len(p.weight) <= shots and p.half_width >= p.floor * (1 - 1e-9)
