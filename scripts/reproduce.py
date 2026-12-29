"""Rebuild every result, figure and number and the paper, then compare with the stored results.

Run: uv run python scripts/reproduce.py          (about 20 minutes on a laptop)
"""
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

from common import ROOT

RESULTS = ["optimum_small", "coverage", "coverage_sharp", "best_test_strong", "outside", "best_test", "more_shots", "device", "hardware", "hardware_windows", "hardware_dry", "idle", "idle_dry", "idle_blocks", "calibration", "dead_time", "small_plans",
           "optimum_spread_100", "optimum_spread_10", "optimum_spread_3"]
ENV = {**os.environ, "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}


def run(*args, cwd=ROOT):
    print("run ", " ".join(map(str, args)), flush=True)
    subprocess.run([str(a) for a in args], cwd=cwd, env=ENV, check=True)


def py(script, *args):
    run(sys.executable, ROOT / "scripts" / script, *args)


def biggest_change(old, new):
    if isinstance(old, dict):
        assert old.keys() == new.keys(), "different entries"
        return max((biggest_change(old[k], new[k]) for k in old), default=0)
    if isinstance(old, list):
        assert len(old) == len(new), "different lengths"
        return max((biggest_change(a, b) for a, b in zip(old, new)), default=0)
    if old is None or new is None or isinstance(old, (bool, str)):
        return 0 if old == new else 1
    return 0 if abs(old - new) < 1e-6 else abs(old - new) / max(abs(old), abs(new))


def main():
    old = {n: json.loads((ROOT / "results" / f"{n}.json").read_text()) for n in RESULTS}
    run(sys.executable, "-m", "pytest", "-q")
    with ThreadPoolExecutor(3) as pool:
        jobs = [("exp_optimum.py", "small")] + [("exp_coverage.py", p) for p in ("coverage", "coverage_sharp", "best_test_strong", "outside", "best_test", "more_shots")]
        jobs += [("exp_device.py",), ("exp_hardware.py", "real"), ("exp_idle.py", "real")]
        list(pool.map(lambda j: py(*j), jobs))
    for script, part in (("exp_hardware.py", "dry"), ("exp_idle.py", "dry"), ("exp_idle.py", "blocks"), ("exp_extensions.py", "calibration"),
                         ("exp_extensions.py", "dead_time"), ("exp_extensions.py", "small")):
        py(script, part)
    for spread in (100, 10, 3):
        py("exp_optimum.py", spread)
    py("figures.py")
    py("paper_numbers.py")
    if shutil.which("latexmk"):
        run("latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "-quiet", "-outdir=build", "main.tex", cwd=ROOT / "paper")
        shutil.copy(ROOT / "paper/build/main.pdf", ROOT / "paper/drift-limit.pdf")
    else:
        print("latexmk not found: the PDF was not rebuilt")
    bad = 0
    for n in RESULTS:
        change = biggest_change(old[n], json.loads((ROOT / "results" / f"{n}.json").read_text()))
        print(f"{'same' if change <= 1e-3 else 'DIFFERENT':9} {n} (largest relative change {change:.1e})")
        bad += change > 1e-3
    sys.exit(bool(bad))


if __name__ == "__main__":
    main()
