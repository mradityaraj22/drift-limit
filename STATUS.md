# Status

30 December 2026

## Done
- Question, model and pass marks, committed before the experiments.
- Proofs of two intervals, the best plan, the cube-root law, the mixing formula, and a limit that the sharp interval almost reaches.
- Test on published data from a real trapped-ion qubit, with the rules committed first (1b86106).
- Revision after a reader's comments: drift bounds from calibration, time lost at changes of setting, small plans, two more real runs, six rival methods, comparison with the closest work. Rules committed first (99766dd).
- Solver, tests, experiments, failure log, paper and one-command rebuild.
- Preprint published on Zenodo on 30 December 2026: [10.5281/zenodo.25796771](https://doi.org/10.5281/zenodo.25796771). Page and paper on the [website](https://theeternity.vercel.app/projects/001-the-drift-limit).

## Not done
- Another kind of machine, such as superconducting qubits, and a run planned in advance on a real processor.
- Intervals that are shorter when little drifts, and a rule for the block length of the calibration.
- A shorter interval that uses the variance of the outcomes.
- A limit for methods that choose when to report.
- An outside expert to read the proofs.
- No GitHub release yet, and not submitted to a journal.

## Run
`uv sync`, then `uv run python scripts/reproduce.py`. After a fresh clone also run `git config core.hooksPath .githooks`.
