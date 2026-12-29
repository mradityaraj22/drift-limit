# Status

29 December 2026

## Done
- Question, model and pass marks, committed before the experiments.
- Proofs of two intervals, the best plan, the cube-root law, the mixing formula, and a limit that the sharp interval almost reaches.
- Solver, tests, experiments, failure log, paper and one-command rebuild.

## Not done
- Test on real, time-ordered hardware data. A candidate is the public trapped-ion data of Proctor and others (Zenodo, doi:10.5281/zenodo.4033077, CC BY 4.0). The rules and pass marks must be written before the data is opened.
- A shorter interval that uses the variance of the outcomes.
- A limit for methods that choose when to report.
- An outside expert to read the proofs.
- No release, DOI or website page yet.

## Run
`uv sync`, then `uv run python scripts/reproduce.py`. After a fresh clone also run `git config core.hooksPath .githooks`.
