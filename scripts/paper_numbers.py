"""Write every number used in the paper to paper/generated/, straight from results/."""
import json

import numpy as np
from common import ROOT
from scipy.optimize import minimize_scalar
from scipy.stats import binomtest, norm

from driftlimit.core import sharp_half_width, z_hoeffding


def load(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())


def sharp_ratio(delta):
    """Sharp half-width divided by the limit, slow drift (Corollary 8)."""
    q = norm.isf(delta)
    return minimize_scalar(lambda z: 2 * sharp_half_width(1, z / 2, delta) / (3 * z ** (1 / 3) * q ** (2 / 3)),
                           bounds=(0.3, 8), method="bounded", options={"xatol": 1e-9})


def tex(x, d=1):
    a, b = f"{x:.{d}e}".split("e")
    return rf"{a}\times10^{{{int(b)}}}"


def main():
    gen = ROOT / "paper/generated"
    small, dev, out, best = load("optimum_small"), load("device"), load("outside"), load("best_test")
    cov, more = load("coverage"), load("more_shots")
    spread = {s: load(f"optimum_spread_{s}") for s in (3, 10, 100)}
    A, B = small["A_every_order"], small["B_other_solver"]
    delta, z = 0.05, z_hoeffding(0.05)
    q2 = norm.isf(delta) ** 2
    near = sharp_ratio(delta)
    sharp_const = near.fun * (3 * q2) ** (1 / 3)
    strong, covs = load("best_test_strong"), load("coverage_sharp")
    pct = lambda x, d=1: f"{100 * x:.{d}f}\\%"
    rows = {(r["drift"], r["method"]): r for r in dev["rows"]}
    m = {r["shots"]: r for r in more["rows"]}
    worst_gap = max(d["largest_gap"] for d in spread.values())
    macros = {
        "PlanConst": f"{(3 * z * z) ** (1 / 3):.2f}", "LimitConst": f"{(3 * q2) ** (1 / 3):.2f}",
        "Ratio": f"{(z * z / q2) ** (1 / 3):.3f}", "SharpRatioFormula": f"{near.fun:.4f}",
        "SharpRatioNN": f"{sharp_ratio(0.01).fun:.5f}", "SharpGapFormula": pct(near.fun - 1),
        "SafeLonger": pct((z * z / q2) ** (1 / 3) / near.fun - 1, 0),
        "ProbsA": A["problems"], "ProbsB": B["problems"],
        "WorstB": f"{B['worst_relative_difference']:.0e}".replace("e-0", r"\times10^{-") + "}",
        "ProbsC": sum(d["problems"] for d in spread.values()),
        "WorstGap": f"{worst_gap:.0e}".replace("e-0", r"\times10^{-") + "}",
        "WorstRatio": f"{max(d['largest_plan_over_limit'] for d in spread.values()):.3f}",
        "LowCov": pct(cov["lowest_coverage"]), "CovRows": len(cov["rows"]), "CovReps": f"{cov['rows'][0]['repeats']:,}".replace(",", "{,}"),
        "TestErr": pct(best["smallest_error"]),
        "AvgErrBest": f"{m[10_000]['usual_rmse']:.3f}", "AvgErrMid": f"{m[100_000]['usual_rmse']:.3f}", "AvgErrLast": f"{m[1_000_000]['usual_rmse']:.2f}",
        "AvgCovMid": pct(m[30_000]["usual_coverage"], 0), "PlanHW": f"{m[1_000_000]['plan_half_width']:.3f}",
        "AnyLimit": f"{more['limit_any_shots']:.4f}", "UsefulShots": f"{m[1_000_000]['plan_shots_used']:,}".replace(",", "{,}"),
        "PlanErrLast": f"{m[1_000_000]['plan_rmse']:.3f}",
        "DevIdeal": f"{dev['energy_ideal']:.2f}", "DevPlan": f"{dev['half_width']['plan']:.3f}", "DevMixed": f"{dev['half_width']['best mixed']:.3f}",
        "DevAvg": f"{dev['half_width']['average everything']:.3f}", "DevLimit": f"{dev['limit']:.4f}",
        "DevShots": f"{dev['plan_shots_used']:,}".replace(",", "{,}"), "DevBudget": f"{dev['budget']:,}".replace(",", "{,}"),
        "DevGain": pct(1 - dev["half_width"]["plan"] / dev["half_width"]["best mixed"], 0),
        "DevAvgErrLow": f"{min(r['rmse'] for k, r in rows.items() if k[1] == 'average everything'):.2f}",
        "DevAvgErrHigh": f"{max(r['rmse'] for k, r in rows.items() if k[1] == 'average everything'):.1f}",
        "DevPlanErrHigh": f"{max(r['rmse'] for k, r in rows.items() if k[1] in ('plan', 'sharp plan')):.2f}",
        "DevReps": f"{dev['repeats']:,}".replace(",", "{,}"),
        "SharpLowCov": pct(covs["lowest_coverage"]), "StrongBelow": pct(strong["smallest_error_below"]), "StrongAbove": pct(strong["largest_error_above"]),
        "SpareProbs": sum(d["problems_with_unused_shots"] for d in spread.values()),
        "WorstSharp": pct(max(d["largest_sharp_over_limit"] for d in spread.values()) - 1),
        "SharpFew": pct(m[1000]["sharp_half_width"] / m[1000]["limit"] - 1, 0),
        "SharpHW": f"{m[1_000_000]['sharp_half_width']:.4f}", "SharpShots": f"{m[1_000_000]['sharp_shots_used']:,}".replace(",", "{,}"),
        "DevSharp": f"{dev['half_width']['sharp plan']:.4f}", "DevRatio": f"{dev['rho'][0] / dev['rho'][2]:.0f}",
        "SamplerSE": f"{dev['sampler_check']:.1f}",
        "SmallOrderGap": pct(max(r["best_of_all_orders"] / r["floor"] - 1 for r in A["rows"])),
        "SmallPlanGap": pct(max(r["plan"] / r["best_of_all_orders"] - 1 for r in A["rows"]), 0),
        "ShareUnderTen": pct(spread[100]["share_gaining_under_10_percent"]), "GainTwo": pct(spread[100]["gain_over_mixed_median_two_settings"]),
        "OutTwo": pct(out["rows"][1]["coverage"], 0), "OutFive": pct(out["rows"][2]["coverage"]),
        "OutJumpA": pct(out["rows"][5]["coverage"], 0), "OutJumpB": pct(out["rows"][6]["coverage"], 0),
    }
    hw, win, dry = load("hardware"), load("hardware_windows"), load("hardware_dry")
    six, everyone = hw["sum_drifting"], hw["sum_all"]
    best_window = min(win["rows"], key=lambda r: r["rms"])
    speeds = [r["rho"] for r in hw["single"] if r["clear_drift"]]
    macros.update({
        "HwDrifting": hw["circuits_with_clear_drift"], "HwReports": hw["M"]["reports"], "HwCov": pct(hw["M"]["coverage"]),
        "HwUsual": pct(hw["M"]["usual_coverage"]), "HwLowCov": pct(min(r["coverage"] for r in hw["single"] if r["clear_drift"])),
        "HwSame": pct(sum(r["usual_coverage_same_allowance"] * r["reports"] for r in hw["single"] if r["clear_drift"]) / hw["M"]["reports"]),
        "HwAllowLow": f"{min(r['allowed'] for r in hw['single'] if r['clear_drift']):.2f}", "HwAllowHigh": f"{max(r['allowed'] for r in hw['single'] if r['clear_drift']):.2f}",
        "HwSlow": tex(min(speeds)), "HwFast": tex(max(speeds)), "HwSpread": f"{max(speeds) / min(speeds):.0f}",
        "HwErr": f"{six['rms']['sharp plan']:.2f}", "HwAllErr": f"{six['rms']['average everything']:.2f}", "HwNoise": f"{six['noise_of_comparison']:.2f}",
        "HwWindow": best_window["rounds"], "HwWindowErr": f"{best_window['rms']:.2f}", "HwShuffled": f"{win['shuffled_everything']:.2f}",
        "HwRounds": six["rounds_used"], "HwHalf": f"{six['half_width']['sharp plan']:.2f}", "HwOverLimit": pct(six["half_width"]["sharp plan"] / six["half_width"]["limit"] - 1, 0),
        "HwOrder": pct(1 - six["half_width"]["safe plan"] / six["half_width"]["best mixed"], 0),
        "HwOrderErr": pct(1 - six["rms"]["safe plan"] / six["rms"]["best mixed"], 0),
        "HwSumCov": pct(six["coverage"]), "HwSumUsual": pct(six["usual_coverage"]), "HwFourteenCov": pct(everyone["coverage"]), "HwFourteenUsual": pct(everyone["usual_coverage"]),
        "HwDryM": dry["M"]["True"], "HwDryRuns": dry["M"]["True"] + dry["M"]["False"], "HwDryOFail": dry["O"]["False"],
    })
    ci = lambda rate, n: "{:.1f} to {:.1f}\\%".format(*(100 * x for x in binomtest(round(rate * n), n).proportion_ci(method="exact")))
    worst = [r for r in covs["rows"] if r["drift"] == "worst direction"]
    low, sharp_low = (min(d["rows"], key=lambda r: r["coverage"]) for d in (cov, covs))
    pooled = float(np.mean([r["coverage"] for r in worst]))
    idle, cal, dead, few = load("idle"), load("calibration"), load("dead_time"), load("small_plans")
    runs = [idle["ramsey"], idle["run_1"], idle["run_2_stabilised"]]
    steady = cal["steady stretch"]
    allowed = [r["allowed"] for run in runs[1:] for r in run["single"]]
    macros.update({
        "LowCovCI": ci(low["coverage"], low["repeats"]), "SharpLowCovCI": ci(sharp_low["coverage"], sharp_low["repeats"]),
        "SharpWorstRows": len(worst), "SharpWorstCov": pct(pooled), "SharpWorstCI": ci(pooled, sum(r["repeats"] for r in worst)),
        "SmallProbs": few["problems"], "SmallSearch": pct(few["largest_excess"]["small_plan"], 2),
        "DeadProbs": dead["problems"], "DeadGainNone": pct(dead["median_gain_over_taking_turns"]["0"], 0),
        "DeadGainMid": pct(dead["median_gain_over_taking_turns"]["1000"], 0), "DeadGainHigh": pct(dead["median_gain_over_taking_turns"]["5000"], 0),
        "DeadLossMid": pct(dead["median_loss_to_dead_time"]["1000"], 0), "DeadLossHigh": pct(dead["median_loss_to_dead_time"]["5000"], 0),
        "CalReps": f"{steady['repeats']:,}".replace(",", "{,}"), "CalHeld": pct(steady["all_bounds_large_enough"]), "CalCov": pct(steady["coverage"]),
        "CalPrice": pct(steady["median_extra_width"], 0), "CalHidden": pct(1 - cal["hidden"]["all_bounds_large_enough"]),
        "HwSeparate": round(sum(r["reports"] * 25 / (r["rounds_used"] + 50) for r in hw["single"] if r["clear_drift"])),
        "IdHoursA": "5.4", "IdHoursB": "40", "IdCircA": runs[1]["circuits"], "IdCircB": runs[2]["circuits"],
        "IdAgreeA": pct(runs[1]["agree"]), "IdAgreeB": pct(runs[2]["agree"]),
        "IdSameA": pct(runs[1]["averaging_agrees_same_allowance"]), "IdSameB": pct(runs[2]["averaging_agrees_same_allowance"]),
        "IdAllowLow": f"{min(allowed):.2f}", "IdAllowHigh": f"{max(allowed):.2f}",
        **{f"IdLong{who}{ab}": f"{run['single'][11][key]:.2f}" for ab, run in zip("AB", runs[1:]) for who, key in (("Avg", "rms_everything"), ("Plan", "rms_plan"))},
        "IdKalman": pct(runs[0]["rivals"]["Kalman_agrees"]),
    })
    blocks = load("idle_blocks")
    low, high = blocks["bound_without_drift"]
    bounds = [r["rho"] for run in runs[1:] for r in run["single"]]
    row150 = next(r for r in blocks["ramsey"] if r["block"] == 150)
    assert blocks["run_1"][3]["steps_2048"]["extra_squared_error_of_averaging_low"] < 0 and blocks["run_1"][4]["steps_2048"]["extra_squared_error_of_averaging_low"] < 0
    assert all(r["agree"] >= 0.9 for name in ("ramsey", "run_1", "run_2_stabilised") for r in blocks[name])
    assert all(r["rms"]["average everything"] <= r["rms"]["plan"] for name in ("run_1", "run_2_stabilised") for r in blocks[name])
    macros.update({
        "RealLow": f"{int(100 * min(hw['M']['coverage'], runs[1]['agree'], runs[2]['agree']))}\\%",
        "NoDriftLow": f"{low:.4f}", "NoDriftHigh": f"{high:.4f}", "NoDriftIn": sum(low <= b <= high for b in bounds), "NoDriftOf": len(bounds),
        "ShortWindow": f"{row150['rms']['tuned window']:.3f}", "ShortForget": f"{row150['rms']['tuned forgetting']:.3f}",
    })
    names = ("ramsey", "run_1", "run_2_stabilised")
    lines = [f"{blocks['ramsey'][i]['block']} & " + " & ".join(
        f"{blocks[n][i]['rms']['plan']:.3f} & $\\pm${blocks[n][i]['allowed']:.2f} & {pct(blocks[n][i]['agree'])}" for n in names) for i in range(5)]
    (gen / "blocks.tex").write_text("\\begin{tabular}{@{}r*{3}{rrr}@{}}\\toprule\n & \\multicolumn{3}{c}{Ramsey} & \\multicolumn{3}{c}{Run 1} & \\multicolumn{3}{c}{Run 2} \\\\\n"
        "Block & error & allowed & agree & error & allowed & agree & error & allowed & agree \\\\\\midrule\n" + " \\\\\n".join(lines) + " \\\\\\bottomrule\n\\end{tabular}\n")
    r2 = lambda key: [f"{run['rivals']['rms'][key]:.3f}" for run in runs]
    span = lambda run: "$\\pm${:.2f} to {:.2f}".format(*(f(r["allowed"] for r in run["single"]) for f in (min, max)))
    table = [("", ["Ramsey, drifting", "Run 1, less drift", "Run 2, stabilised"]), None,
             ("Circuits, time steps", [f"{run['circuits']}, {run['slots']:,}".replace(",", "{,}").replace("{,} ", ", ") for run in runs]),
             ("Reports (separate windows)", [f"{run['reports']} ({run['separate_windows']:.0f})" for run in runs]),
             ("Plan agrees, one circuit at a time", [pct(run["agree"]) for run in runs]),
             ("Averaging agrees, same allowance", [pct(run["averaging_agrees_same_allowance"]) for run in runs]),
             ("Allowed difference", [span(run) for run in runs]), None,
             ("Error: plan", r2("plan"))] + [(f"Error: {name}", r2(name)) for name in (
                 "average everything", "tuned window", "tuned forgetting", "tuned trend", "adaptive window", "Kalman filter")] + [
             ("Noise of the comparison itself", [f"{run['rivals']['noise_of_comparison']:.3f}" for run in runs]), None,
             ("Kalman interval agrees", [pct(run["rivals"]["Kalman_agrees"]) for run in runs]),
             ("Plan agrees, same target", [pct(run["rivals"]["plan_agrees"]) for run in runs]),
             ("Allowed: Kalman, plan", [f"$\\pm${run['rivals']['Kalman_allowed']:.2f}, $\\pm${run['rivals']['allowed']:.2f}" for run in runs])]
    (gen / "runs.tex").write_text("\\begin{tabular}{@{}lrrr@{}}\\toprule\n" + "".join(
        "\\midrule\n" if t is None else f"{t[0]} & {' & '.join(t[1])} \\\\\n" for t in table) + "\\bottomrule\n\\end{tabular}\n")
    when = out["jump_of_0.2_by_time"]
    for name, row in zip("ABC", (when[0], when[2], when[3])):
        macros[f"JumpWhen{name}"], macros[f"JumpCov{name}"] = pct(row["newest_share_after_jump"], 0), pct(row["coverage"], 0)
    rho = (0.001 / sharp_const) ** 3
    n_used = near.x ** 2 * 3 / (3 * near.x**2 * rho) ** (2 / 3)
    macros.update(SteadyRate=tex(rho), SteadyHour=pct(rho * 3.6e6, 3), SteadyShots=f"{n_used / 1e6:.0f} million", SteadyHours=f"{n_used / 3.6e6:.1f}")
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
        ("D", "Coverage of the safe interval", r"95\%, less 3 st.\ errors", f"lowest {macros['LowCov']}", cov["pass"]),
        ("E", "Best test, at the simpler limit", r"errs over 5\%", f"errs {macros['TestErr']} or more", best["pass"]),
        ("F", "Safe plan divided by limit, 400{,}000 shots", "at most 1.65", f"at most {macros['WorstRatio']}", ratio_ok),
        ("G", "Simulated device", r"coverage 95\%, gap 1\%", "both met, after a fix", dev["pass"]),
        ("H", r"Gain over best mixed plan, spread 100", r"median 10\%", f"median {macros['GainHundred']}", spread[100]["gain_over_mixed"]["median"] >= 0.1),
        ("I", r"Best test at 97\% and 103\% of the limit", r"over and under 5\%", f"{macros['StrongBelow']} or more, {macros['StrongAbove']} or less", strong["pass"]),
        ("J", "Coverage of the sharp interval", r"95\%, less 3 st.\ errors", f"lowest {macros['SharpLowCov']}", covs["pass"]),
        ("K", "Sharp plan divided by limit, unused shots left", "at most 1.02", f"at most {1 + max(d['largest_sharp_over_limit'] for d in spread.values()) - 1:.4f}", max(d["largest_sharp_over_limit"] for d in spread.values()) <= 1.02),
        ("L", "Sampler of the simulated device", "4.5 standard errors", f"{macros['SamplerSE']} or less", dev["sampler_pass"]),
        ("M", "Real qubit: agreement with the next rounds", r"at least 90\%", macros["HwCov"], hw["M"]["pass"]),
        ("N", "Real qubit: averaging every round is worse", r"clearly larger error", f"{macros['HwAllErr']} against {macros['HwErr']}", hw["N"]["pass"]),
        ("O", "Real qubit: bounds from the first half hold later", "none broken", "none of 14 broken", hw["O"]["pass"]),
        ("P", "Bounds from a calibration", r"99\%, 95\%, price 50\%", f"{macros['CalHeld']}, {macros['CalCov']}, {macros['CalPrice']}", cal["pass"]),
        ("Q", "Lost time at each change", "bound kept, gain grows", f"kept, {macros['DeadGainNone']} to {macros['DeadGainMid']}", dead["pass"]),
        ("R", "Searched plan, 6 to 10 shots", r"within 1\%", f"within {macros['SmallSearch']}", few["pass"]),
        ("S", "Runs 1, 2: agreement with the next outcomes", r"at least 90\%", f"{macros['IdAgreeA']}, {macros['IdAgreeB']}", idle["S"]["pass"]),
        ("T", "Run 1, drifting: averaging all is worse", "clearly larger error", f"{macros['IdLongAvgA']} against {macros['IdLongPlanA']}", idle["T"]["pass"]),
        ("U", "Run 2, stabilised: it is not worse", "not clearly larger", f"{macros['IdLongAvgB']} against {macros['IdLongPlanB']}", idle["U"]["pass"]),
    ]
    (gen / "tests.tex").write_text(table(" & Test & Pass mark & Result & ",
                                         "".join(f"{a} & {b} & {c} & {d} & {ok(e)} \\\\\n" for a, b, c, d, e in lines)))

    assert macros["SpareProbs"] == macros["ProbsC"]         # the text says "all"
    text = ""
    for eps in (0.01, 0.003, 0.001):
        cells = [eps**3 / (3 * z * z), (eps / sharp_const) ** 3, eps**3 / (3 * q2)]
        text += f"{eps} & " + " & ".join(f"${tex(r, 2)}$" for r in cells) + f" & {100 * cells[1] * 3.6e6:.2g}\\% \\\\\n"
    (gen / "steady.tex").write_text(table(r"Half-width & safe plan & sharp plan & any method & per hour", text))
    print("wrote paper/generated")


if __name__ == "__main__":
    main()
