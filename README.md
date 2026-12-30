# The Drift Limit

**How accurately can a changing quantum computer be measured, however many shots are taken?**

ETERNITY, Investigation 001. By Aditya Raj. This is an independent student project. The University of Edinburgh, where I study, has not reviewed, funded or endorsed it.

**Preprint:** [PDF](paper/drift-limit.pdf), [doi:10.5281/zenodo.25796771](https://doi.org/10.5281/zenodo.25796771)

![More shots can make the answer worse](docs/more-shots.png)

## The answer
A quantum computer is read by repeating a measurement and averaging. While that happens, the machine drifts. Old shots describe a machine that no longer exists.

- **There is a limit that more shots cannot beat.** I prove it for every method that measures one setting per shot, even one that decides as it goes.
- **To be twice as accurate, the machine must be eight times steadier.** In this model the limit grows with the cube root of the drift speed.
- **A simple plan almost reaches it.** Measure what drifts slowly first and what drifts fast last, trust recent shots more, ignore the oldest. For slow drift, and with more independent shots than the plan needs, its 95% interval is within 0.2% of the limit, for any fixed number of settings if the drift is slow enough.
- **On a drifting real qubit its reports held up.** I replayed it on eight hours of published data from a trapped-ion qubit, with the rules fixed before I opened the outcomes. 98.4% of its reports agreed, within the allowed difference, with what the qubit did next. For ordinary averaging it was 28.7%, or 39.6% with the same allowance.
- **When little drifts, simply average.** Two more real runs, with less drift, show the price of a guarantee: the intervals are wide, and simple averaging had less than half the typical error of my plan.
- **The drift speed can be measured first,** with a stated confidence, if the calibration shows the drift at its top speed. In simulation this makes the interval 27% longer than knowing the speed.

![Real data: the qubit drifts, and averaging more rounds makes the answer worse](docs/hardware.png)

![Why the fastest-drifting setting goes last](docs/order.png)

The mathematical tools are classical. For an order fixed in advance, a near-best estimate and a limit within a known factor of it were already known (Juditsky and Nemirovski, 2009). What I add is several settings competing for the same shots: the best order, and a limit that also covers methods that choose as they go. I did not find that in the work I read. That is not proof that nobody has done it.

## What passed and what failed
The pass marks were committed before the experiments, in [ASSUMPTIONS.md](ASSUMPTIONS.md).

| Check | Result |
| --- | --- |
| Every possible order, 40 small problems | none beat the calculated optimum |
| A second, independent solver | same answer within 0.00001% |
| Coverage of the safe interval, 30 combinations of problem and drift | 99.6% or more (95% wanted, so it is cautious) |
| Coverage of the shorter, sharp interval, 30 combinations | 94.5% or more, which is 95% within the simulation error |
| The best possible test at the limit | errs over 5% just below the limit and under 5% just above it, as it should |
| Sharp interval against the limit, 800 problems | at most 0.2% longer |
| Gain from the right order | median 14% when drift speeds differ up to 100 times, 9.6% for 10 times, 4.9% for 3 times. **Modest** |
| Simulated 4-qubit device, first run | **failed**: it "passed" with an interval 26 times too wide. A solver error, now fixed and tested |
| Real trapped-ion qubit: reports that agree with the next 50 rounds | 98.4% (mark 90%). Ordinary averaging: 28.7%, with the same allowance 39.6% |
| Real qubit: averaging every round against the plan | error 0.44 against 0.10 |
| Real qubit: gain from the right order | the guaranteed interval is 20% shorter, but the actual error only 6% smaller. **Not confirmed** by this short run |
| Two more real runs, bounds measured with 99% confidence | 99.8% and 97.5% agree (mark 90%), but **a weak test**: the allowed differences are 0.46 to 0.59 on a scale from -1 to 1 |
| Typical error on these two runs | **simple averaging wins**: 0.05 and 0.04, my plan 0.12 and 0.13 |
| Six rival methods on the drifting run | my plan 0.12. A straight-line trend is better (0.09), averaging everything much worse (0.39). A Kalman filter's intervals agree only 82.8% of the time |
| Other block lengths for measuring the bounds, tried after the test | **the result depends on them**: agreement stays above 90%, my plan's error on the two runs falls to 0.07 to 0.10 with longer blocks, and averaging is still best there |
| Time lost at each change of setting | gain over taking the settings in turn grows from 10% (none lost) to 17% (1,000 shots lost) |
| 6 to 10 shots | a search gets within 0.02% of the best order. The normal plan can be 15% worse |
| Drift twice as fast as assumed | **the promise breaks**: 91% instead of 95%, and almost 0% at five times |
| A sudden jump just before the report | **the promise breaks completely**: 0% |

**The real data are three published runs of trapped-ion qubits from one laboratory, replayed.** I have not run a quantum computer myself, and no other kind of machine was tested. Everything else is mathematics and simulation. The drift bound has to come from outside, and the method does not notice when it is wrong. All failures are in [RESEARCH_LOG.md](RESEARCH_LOG.md).

## Use it
```python
from driftlimit import plan, limit

# three settings: coefficients, and how far each mean may move per shot
p = plan(c=[1.0, 0.6, 0.3], rho=[5e-6, 2e-7, 1e-6], shots=100_000)
p.setting       # which setting to measure at each shot, first to last
p.half_width    # the guaranteed 95% half-width, known before measuring
p.interval(outcomes)                              # after measuring
limit(c=[1.0, 0.6, 0.3], rho=[5e-6, 2e-7, 1e-6])  # nobody can guarantee less
```
`plan(..., kind="sharp")` gives the shorter interval. Use it only with many independent shots. `drift_bound(outcomes, block)` measures a drift bound from calibration data, and `small_plan(...)` is better for up to about 30 shots.

## Rebuild everything
Needs [uv](https://docs.astral.sh/uv/), and LaTeX with `latexmk` for the PDF.
```bash
uv sync
uv run python scripts/reproduce.py
```
It runs every test, repeats every experiment, rebuilds every number, figure and the paper, and compares the results with those stored here. Allow about 20 minutes.

## Where things are
| Path | What |
| --- | --- |
| `paper/drift-limit.pdf` | the paper (preprint) with all proofs, [doi:10.5281/zenodo.25796771](https://doi.org/10.5281/zenodo.25796771) |
| `src/driftlimit/core.py` | the plan, the interval and the limit |
| `scripts/` | one script per experiment |
| `results/` | every number, as JSON |
| `data/` | the outcomes of the real qubits, from Proctor and others. `scripts/recheck_hardware.py` and `scripts/recheck_idle.py` check them against the original archive |
| `DEFENCE.md` | the project in simple words, and hard questions |

## Cite the paper
Raj, A. (2026). *The Drift Limit: How accurately can a changing quantum computer be measured, however many shots are taken?* Preprint. Zenodo. [doi:10.5281/zenodo.25796771](https://doi.org/10.5281/zenodo.25796771)

## Licence
Code: MIT, see [LICENSE](LICENSE). The paper: (c) 2026 Aditya Raj, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as published on Zenodo. The files in `data/` come from [Proctor and others (2020)](https://doi.org/10.5281/zenodo.4033077), licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); I kept only the Ramsey and idle circuits and changed the format.
