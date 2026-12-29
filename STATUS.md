# Status

29 December 2026

## Done
- Question, model and pass marks, committed before the experiments.
- Proofs of two intervals, the best plan, the cube-root law, the mixing formula, and a limit that the sharp interval almost reaches.
- Test on published data from a real trapped-ion qubit, with the rules committed first (1b86106).
- Solver, tests, experiments, failure log, paper and one-command rebuild.

## Not done
- More real machines: superconducting qubits, several qubits, other days.
- A shorter interval that uses the variance of the outcomes.
- A limit for methods that choose when to report.
- An outside expert to read the proofs.
- No release, DOI or website page yet.

## Run
`uv sync`, then `uv run python scripts/reproduce.py`. After a fresh clone also run `git config core.hooksPath .githooks`.
