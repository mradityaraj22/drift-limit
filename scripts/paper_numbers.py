"""Write every number used in the paper to paper/generated/, straight from results/."""
import json

import numpy as np
from common import ROOT

from driftlimit.core import z_hoeffding


def load(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())


def main():
    gen = ROOT / "paper/generated"
    small, dev, out, best = load("optimum_small"), load("device"), load("outside"), load("best_test")
    cov, more = load("coverage"), load("more_shots")
    spread = {s: load(f"optimum_spread_{s}") for s in (3, 10, 100)}
    A, B = small["A_every_order"], small["B_other_solver"]
    delta, z = 0.05, z_hoeffding(0.05)
    zl2 = np.log(1 / (4 * delta * (1 - delta)))
    pct = lambda x, d=1: f"{100 * x:.{d}f}\\%"
    rows = {(r["drift"], r["method"]): r for r in dev["rows"]}
    m = {r["shots"]: r for r in more["rows"]}
    worst_gap = max(d["largest_gap"] for d in spread.values())
    macros = {
        "PlanConst": f"{(3 * z * z) ** (1 / 3):.2f}", "LimitConst": f"{(3 * zl2) ** (1 / 3):.2f}",
        "Ratio": f"{(z * z / zl2) ** (1 / 3):.3f}", "RatioLow": f"{2 ** (1 / 3):.2f}",
        "ProbsA": A["problems"], "ProbsB": B["problems"],
        "WorstB": f"{B['worst_relative_difference']:.0e}".replace("e-0", r"\times10^{-") + "}",
        "ProbsC": sum(d["problems"] for d in spread.values()),
        "WorstGap": f"{worst_gap:.0e}".replace("e-0", r"\times10^{-") + "}",
        "WorstRatio": f"{max(d['largest_plan_over_limit'] for d in spread.values()):.3f}",
        "LowCov": pct(cov["lowest_coverage"]), "CovRows": len(cov["rows"]), "CovReps": f"{cov['rows'][0]['repeats']:,}".replace(",", "{,}"),
        "TestErr": pct(best["smallest_error"]),
        "AvgErrBest": f"{m[10_000]['usual_rmse']:.3f}", "AvgErrMid": f"{m[100_000]['usual_rmse']:.3f}", "AvgErrLast": f"{m[1_000_000]['usual_rmse']:.2f}",
        "AvgCovMid": pct(m[30_000]["usual_coverage"], 0), "PlanHW": f"{m[1_000_000]['plan_half_width']:.3f}",
        "AnyLimit": f"{more['limit_any_shots']:.3f}", "UsefulShots": f"{m[1_000_000]['plan_shots_used']:,}".replace(",", "{,}"),
        "PlanErrLast": f"{m[1_000_000]['plan_rmse']:.3f}",
        "DevIdeal": f"{dev['energy_ideal']:.2f}", "DevPlan": f"{dev['half_width']['plan']:.3f}", "DevMixed": f"{dev['half_width']['best mixed']:.3f}",
        "DevAvg": f"{dev['half_width']['average everything']:.3f}", "DevLimit": f"{dev['limit']:.3f}",
        "DevShots": f"{dev['plan_shots_used']:,}".replace(",", "{,}"), "DevBudget": f"{dev['budget']:,}".replace(",", "{,}"),
        "DevGain": pct(1 - dev["half_width"]["plan"] / dev["half_width"]["best mixed"], 0),
        "DevAvgErrLow": f"{min(r['rmse'] for k, r in rows.items() if k[1] == 'average everything'):.2f}",
        "DevAvgErrHigh": f"{max(r['rmse'] for k, r in rows.items() if k[1] == 'average everything'):.1f}",
        "DevPlanErrHigh": f"{max(r['rmse'] for k, r in rows.items() if k[1] == 'plan'):.2f}",
        "DevReps": f"{dev['repeats']:,}".replace(",", "{,}"),
        "OutHW": f"{out['half_width']:.3f}",
    }
    for s, name in ((3, "Three"), (10, "Ten"), (100, "Hundred")):
        g = spread[s]
        macros[f"Gain{name}"] = pct(g["gain_over_mixed"]["median"])
        macros[f"GainW{name}"] = pct(g["gain_over_equal_window"]["median"], 0)
        macros[f"Slower{name}"] = pct(g["slower_drift_mixed_would_need_median"], 0)
    macros["GainMax"] = pct(spread[100]["largest_gain_over_mixed"], 0)
    (gen / "numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))

    table = lambda head, body: ("\\begin{tabular}{@{}lllll@{}}\\toprule\n" + head + " \\\\\\midrule\n" + body
                                + "\\bottomrule\n\\end{tabular}\n")
    ok = lambda b: "pass" if b else r"\textbf{fail}"
    ratio_ok = max(d["largest_plan_over_limit"] for d in spread.values()) <= 1.65
    lines = [
        ("A", "Every order tried, small cases", "none beats the optimum", f"none of {A['problems']} did", A["pass"]),
        ("B", "Independent convex solver", r"within 0.01\%", rf"within ${macros['WorstB']}$", B["pass"]),
        ("C", "Whole-shot plan against the optimum", r"within 1\%", rf"within ${macros['WorstGap']}$", worst_gap <= 0.01),
        ("D", "Coverage, drift inside the bounds", r"at least 95\%", f"lowest {macros['LowCov']}", cov["pass"]),
        ("E", "Best test between the two devices", r"errs over 5\%", f"errs {macros['TestErr']} or more", best["pass"]),
        ("F", "Plan divided by limit", "at most 1.65", f"at most {macros['WorstRatio']}", ratio_ok),
        ("G", "Simulated device", r"coverage 95\%, gap 1\%", "both met, after a fix", dev["pass"]),
        ("H", r"Gain over best mixed plan, spread 100", r"median 10\%", f"median {macros['GainHundred']}", spread[100]["gain_over_mixed"]["median"] >= 0.1),
    ]
    (gen / "tests.tex").write_text(table(" & Test & Pass mark & Result & ",
                                         "".join(f"{a} & {b} & {c} & {d} & {ok(e)} \\\\\n" for a, b, c, d, e in lines)))

    text = ""
    for eps in (0.01, 0.003, 0.001):
        rho = eps**3 / (3 * z * z)
        cells = []
        for rate in (100, 1000, 10_000):
            d = 100 * rho * rate * 3600
            cells.append((f"{d:.0f}" if d >= 100 else f"{d:.2g}") + "\\%")
        text += f"{eps} & {rho:.1e}".replace("e-0", r"$\times10^{-").replace("e-", r"$\times10^{-") + "}$ & " + " & ".join(cells) + " \\\\\n"
    (gen / "steady.tex").write_text(table("Half-width & Drift per shot & 100 shots/s & 1{,}000 shots/s & 10{,}000 shots/s", text))
    print("wrote paper/generated")


if __name__ == "__main__":
    main()
