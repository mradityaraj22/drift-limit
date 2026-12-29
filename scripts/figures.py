"""Draw the paper's figures from results/."""
import json

import matplotlib
import numpy as np
from common import ROOT

from driftlimit import plan
from driftlimit.core import _runs, _solve_levels, z_hoeffding

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, AQUA, INK, SOFT, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "sans-serif", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": SOFT, "axes.labelcolor": INK, "xtick.color": SOFT, "ytick.color": SOFT,
                     "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.axisbelow": True, "lines.linewidth": 2, "pdf.fonttype": 42})


def load(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())


def out(fig, name):
    fig.savefig(ROOT / "paper/figures" / f"{name}.pdf", metadata={"CreationDate": None, "Author": "Aditya Raj"})
    fig.savefig(ROOT / "docs" / f"{name}.png", dpi=200)
    plt.close(fig)


def more_shots():
    d = load("more_shots")
    n = np.array([r["shots"] for r in d["rows"]])
    get = lambda k: np.array([r[k] for r in d["rows"]])
    fig, ax = plt.subplots(figsize=(6.3, 3.5), layout="constrained")
    ax.fill_between(n, 1e-3, get("limit"), color="#ececec", lw=0)
    ax.plot(n, get("limit"), color=SOFT, lw=1.2)
    ax.plot(n, get("usual_rmse"), color=ORANGE, marker="o", ms=5, label="average every shot: typical error (no warning given)")
    ax.plot(n, get("plan_half_width"), color=AQUA, marker="o", ms=5, label="safe plan: guaranteed half-width (95%)")
    ax.plot(n, get("sharp_half_width"), color=BLUE, marker="o", ms=5, label="sharp plan: guaranteed for many shots (95%)")
    ax.text(1200, 0.0068, "no method can guarantee\na half-width in this region", color=SOFT, fontsize=8.5)
    ax.set(xscale="log", yscale="log", xlim=(900, 1.1e6), ylim=(5e-3, 1.6), xlabel="shots taken", ylabel="error in the present value")
    ax.legend(frameon=False, loc="upper left", fontsize=8.5)
    out(fig, "more-shots")


def order():
    c, rho = np.array([1.0, 1.0, 1.0]), np.array([4e-6, 1e-6, 2e-7])
    shots = 60_000
    lam = _solve_levels(*_sorted(c, rho), shots, z_hoeffding(0.05))[np.argsort(np.argsort(rho))]
    p = plan(c, rho, shots)
    fig, (ax, bar) = plt.subplots(2, 1, figsize=(6.3, 3.9), sharex=True, layout="constrained", height_ratios=[5, 1])
    age = np.linspace(0, shots, 400)
    for i, (col, name) in enumerate(((ORANGE, "fast drift"), (BLUE, "medium drift"), (AQUA, "slow drift"))):
        y = lam[i] - rho[i] * age
        ax.plot(-age[y > 0] / 1000, y[y > 0], color=col, lw=1, alpha=0.6)
        a = np.arange(len(p.setting))[::-1]
        for j, first, stop in _runs(lam, rho, shots):
            if j == i:
                x = np.array([first, stop])
                ax.plot(-x / 1000, lam[i] - rho[i] * x, color=col, lw=3.2, label=name)
                bar.barh(0, (stop - first) / 1000 - 0.25, left=-stop / 1000 + 0.12, color=col, height=0.6)
                bar.text(-(first + stop) / 2000, -0.75, name, ha="center", fontsize=8.5)
        assert set(p.setting[a < stop]) >= {0}
    ax.set(ylabel="worth of a shot", ylim=(0, lam.max() * 1.08))
    ax.legend(frameon=False, loc="upper left", fontsize=8.5)
    bar.set(xlabel="thousands of shots before the report (0 = now)", yticks=[], ylim=(-1.1, 0.5))
    bar.grid(False)
    bar.spines["left"].set_visible(False)
    out(fig, "order")


def _sorted(c, rho):
    i = np.argsort(rho)
    return np.abs(c)[i], rho[i]


def gains():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.3, 2.7), layout="constrained", width_ratios=[1, 1.15])
    names = []
    for y, s in enumerate((3, 10, 100)):
        d = load(f"optimum_spread_{s}")
        names.append(f"{s} times")
        for k, col, dy, lab in (("gain_over_mixed", BLUE, 0.13, "best mixed plan"), ("gain_over_equal_window", ORANGE, -0.13, "equal shots, recent window")):
            g = {q: 100 * v for q, v in d[k].items()}
            ax.plot([g["p10"], g["p90"]], [y + dy] * 2, color=col, lw=2, solid_capstyle="round")
            ax.plot(g["median"], y + dy, "o", color=col, ms=7, mec="white", mew=1, label=lab if y == 0 else None)
    ax.set(yticks=range(3), yticklabels=names, ylim=(-0.5, 3.4), xlim=(0, 45), xlabel="% shorter interval than ...", ylabel="spread of drift speeds")
    ax.legend(frameon=False, loc="upper left", fontsize=8, handletextpad=0.3)
    ax.grid(axis="y", visible=False)
    rows = load("outside")["rows"]
    lab = ["steady, at the bound", "steady, 2x the bound", "steady, 5x the bound", "steady, 10x the bound", "jump of 0.05", "jump of 0.1", "jump of 0.2"]
    y = np.arange(len(rows))[::-1]
    v = [100 * r["coverage"] for r in rows]
    bx.barh(y, v, color=BLUE, height=0.6)
    for yy, vv in zip(y, v):
        bx.text(122, yy, f"{vv:.1f}", va="center", ha="right", fontsize=8)
    bx.axvline(95, color=INK, lw=1, ls=(0, (4, 3)))
    bx.text(94, 6.65, "95% promised", ha="right", fontsize=8, color=SOFT)
    bx.set(yticks=y, yticklabels=lab, xlim=(0, 124), xticks=[0, 25, 50, 75, 100], ylim=(-0.5, 7.2), xlabel="% of intervals holding the truth")
    bx.grid(axis="y", visible=False)
    out(fig, "gains")


def hardware():
    d, w = load("hardware"), load("hardware_windows")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.3, 2.9), layout="constrained")
    for (n, m), col, lab in zip(w["blocks"].items(), (AQUA, BLUE, ORANGE), ("16 idle steps", "1,024 steps", "8,192 steps")):
        ax.plot((np.arange(len(m)) + 0.5) * 100 * w["seconds_per_round"] / 3600, m, color=col, lw=1.6, label=lab)
    ax.axvline(3000 * w["seconds_per_round"] / 3600, color=SOFT, lw=0.8, ls=(0, (4, 3)))
    ax.set(xlabel="hours", ylabel="average outcome (100 rounds)", ylim=(-1, 1.75), yticks=[-1, -0.5, 0, 0.5, 1])
    ax.legend(frameon=False, loc="upper left", fontsize=8)
    s = d["sum_drifting"]
    n, e = [r["rounds"] for r in w["rows"]], [r["rms"] for r in w["rows"]]
    bx.axhspan(0, s["noise_of_comparison"], color="#ececec", lw=0)
    bx.plot(n, e, color=ORANGE, marker="o", ms=5, label="plain average of the last n rounds")
    bx.plot(s["rounds_used"], s["rms"]["sharp plan"], "D", color=BLUE, ms=7, mec="white", mew=1, label="my plan", zorder=5)
    bx.text(13, s["noise_of_comparison"] * 0.3, "noise of the comparison itself", color=SOFT, fontsize=7.5)
    bx.annotate("every\nround", (n[-1], e[-1]), xytext=(0, -7), textcoords="offset points", ha="center", va="top", fontsize=8)
    bx.set(xscale="log", xlim=(10, 9000), ylim=(0, 0.65), xlabel="rounds used (n)", ylabel="error against the next 50 rounds")
    bx.legend(frameon=False, loc="upper left", fontsize=8)
    out(fig, "hardware")


if __name__ == "__main__":
    (ROOT / "docs").mkdir(exist_ok=True)
    hardware()
    more_shots()
    order()
    gains()
