# The Drift Limit

**How accurately can a changing quantum computer be measured, however many shots are taken?**

ETERNITY, Investigation 001. By Aditya Raj. This is an independent student project. The University of Edinburgh, where I study, has not reviewed, funded or endorsed it.

![More shots can make the answer worse](docs/more-shots.png)

## The answer
A quantum computer is read by repeating a measurement and averaging. While that happens, the machine drifts. Old shots describe a machine that no longer exists.

- **There is a limit that more shots cannot beat.** I prove it for every method that measures one setting per shot, however clever it is.
- **To be twice as accurate, the machine must be eight times steadier.** The limit grows with the cube root of the drift speed.
- **There is a simple plan close to the limit.** Measure what drifts slowly first and what drifts fast last, trust recent shots more, ignore the oldest. At 95% confidence and slow drift it is within a factor 1.644 of the limit, for any number of settings.

![Why the fastest-drifting setting goes last](docs/order.png)

The mathematical tools are classical. I did not find this problem, its order or its limit in the work I read. That is not proof that nobody has done it.

## What passed and what failed
The pass marks were committed before the experiments, in [ASSUMPTIONS.md](ASSUMPTIONS.md).

| Check | Result |
| --- | --- |
| Every possible order, 40 small problems | none beat the calculated optimum |
| A second, independent solver | same answer within 0.00001% |
| Coverage in 30 combinations of problem and drift | 99.6% or more (95% wanted, so the interval is cautious) |
| The best possible test at the limit | still wrong 9.8% of the time, as the proof needs (over 5%) |
| Gain from the right order | median 14% when drift speeds differ up to 100 times, 9.6% for 10 times, 4.9% for 3 times. **Modest** |
| Simulated 4-qubit device, first run | **failed**: it "passed" with an interval 26 times too wide. A solver error, now fixed and tested |
| Drift twice as fast as assumed | **the promise breaks**: 91% instead of 95%, and almost 0% at five times |

**No real quantum hardware data is used.** Everything is mathematics and simulation. The drift bound has to come from outside, and the method does not notice when it is wrong. All failures are in [RESEARCH_LOG.md](RESEARCH_LOG.md).

## Use it
```python
from driftlimit import plan, limit

# three settings: coefficients, and how far each mean may move per shot
p = plan(c=[1.0, 0.6, 0.3], rho=[5e-6, 2e-7, 1e-6], shots=100_000)
p.setting       # which setting to measure at each shot, first to last
p.half_width    # the promised 95% half-width, known before measuring
p.interval(outcomes)                              # after measuring
limit(c=[1.0, 0.6, 0.3], rho=[5e-6, 2e-7, 1e-6])  # nobody can promise less
```

## Rebuild everything
Needs [uv](https://docs.astral.sh/uv/), and LaTeX with `latexmk` for the PDF.
```bash
uv sync
uv run python scripts/reproduce.py
```
It runs every test, repeats every experiment, rebuilds every number, figure and the paper, and compares the results with those stored here. Allow about 5 minutes.

## Where things are
| Path | What |
| --- | --- |
| `paper/drift-limit.pdf` | the paper (preprint) with all proofs |
| `src/driftlimit/core.py` | the plan, the interval and the limit |
| `scripts/` | one script per experiment |
| `results/` | every number, as JSON |
| `DEFENCE.md` | the project in simple words, and hard questions |

## Licence
Code: MIT, see [LICENSE](LICENSE). The paper: (c) 2026 Aditya Raj.
