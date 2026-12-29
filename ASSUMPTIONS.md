# Question, assumptions and limits

Written and committed before the experiments they judge. Later changes go in RESEARCH_LOG.md, never silently here.

## Question
A quantum computer changes a little while it is being measured. **How accurately can its present value be known, however many shots are taken, and which measurement order gets closest to that limit?**

## Model
1. Time is counted in shots. One shot uses one measurement setting, chosen from K settings.
2. A shot of setting i at time t gives a number in [-1, 1] with mean m_i(t). Given the past, its mean depends only on i and t.
3. **Bounded drift.** m_i changes by at most r_i per shot. The bounds r_i are given, not learned.
4. The target is the present value of the weighted sum c_1 m_1(T) + ... + c_K m_K(T) at the report time T, which is the time of the last shot.
5. The value is that of the noisy machine. It is not the value an ideal machine would give.

## What is claimed, and what would break it
- An upper result: a schedule and an interval that covers the present value at least 95% of the time.
- A lower result: no method that measures one setting per shot can promise a shorter half-width than a stated limit, whatever its order, its adaptivity or its number of shots.
- If assumption 3 is false (a sudden jump, or faster drift than r_i), the interval has no guarantee. This will be tested and shown.

## Limits fixed before the experiments
| Test | Passes if |
| --- | --- |
| A. Every schedule tried, small cases | no schedule is better than the calculated optimum (tolerance 1e-6) |
| B. Independent convex solver | same optimum within 0.01% |
| C. Whole-shot schedule against the calculated optimum | within 1% when the plan has at least 100 shots per setting |
| D. Coverage, drift inside the bounds | at least 95%, less three simulation standard errors, in every scenario |
| E. The lower limit | the best possible test, simulated, still errs more than 5% at the limit |
| F. Upper divided by lower half-width at 95% | at most 1.65 when the drift per shot is small |
| G. Simulated quantum device | the coverage rule of test D |
| H. "The order matters" | claimed only if the median half-width is at least 10% shorter than the best evenly mixed plan |

Drift outside the bounds is an extra experiment with no pass mark: it is expected to fail, and how badly is reported.

## Seen before this file was written
Small trial runs showed that ordinary averaging loses the present value under steady drift, and that 25 small cases agree with test A. Those runs shaped the question. The tests above use new code and new random seeds.

## Exact test problems, also fixed before running
- **A:** 40 random problems, 2 or 3 settings, 6 to 8 shots, |c| from 0.2 to 1, drift bounds from 0 to 0.5. Every possible order is tried.
- **B:** 40 random problems, 2 to 6 settings, 200 to 2,000 shots.
- **C, F, H:** 400 random problems, 2 to 8 settings, |c| log-uniform from 0.1 to 1, drift bounds log-uniform from 1e-7 to 1e-5 per shot (a spread of 100). H is also reported for spreads of 3 and 10, because the gain must depend on it.
- **D:** 6 random problems, 2 to 6 settings, drift bounds from 2e-5 to 5e-4, 4,000 repeats each, five kinds of drift: none, steady in the worst direction, steady in the opposite direction, a wave at full speed, and a random walk at full speed.
- **E:** 5 random problems, 200,000 repeats. The best test between the two devices of the proof is the likelihood ratio, by the Neyman-Pearson lemma.
- **G:** the ground state of a 4-qubit XXZ chain (coupling 1, anisotropy 0.6, field 0.4), measured in the X, Y and Z bases. Dephasing changes by at most 2e-6 and readout error by at most 2e-7 per shot and qubit. These speeds are made up: they are not taken from a real machine.
- **Outside the bounds:** drift 2, 5 and 10 times faster than assumed, and one sudden jump of 0.05, 0.1 or 0.2 at a random moment of the plan.

## Added after a check of the proofs, before the new runs
The check found that the limit could be proved in a stronger form, and that a shorter "sharp" interval, based on the normal distribution, should almost reach it. New tests, with new seeds:

| Test | Passes if |
| --- | --- |
| I. The stronger limit | the best test, simulated, errs more than 5% at 97% of the limit and less than 5% at 103% of it |
| J. Coverage of the sharp interval, drift inside the bounds | the rule of test D |
| K. Sharp interval divided by the limit | at most 1.02 whenever the plan leaves some of the 400,000 shots unused |
| L. The shot sampler of the simulated device | every mean within 4.5 standard errors of the formula |

- **E** is still judged at the first, simpler limit, as planned. **F** now uses the stronger limit, which makes it easier to pass.
- **I:** 5 random problems, drift bounds from 1e-5 to 1e-4, 200,000 repeats. **J:** 6 random problems, drift bounds from 2e-6 to 5e-5, 4,000 repeats, the five kinds of drift of D. **K:** the problems of C.
- Seen before this was written: the ratio of K for four trial problems (1.002 for the three with slow drift).
- The sharp interval needs independent shots and many of them. The safe interval needs neither.

## Real hardware: rules written before the outcomes were opened
**Data.** Proctor and others (2020), https://doi.org/10.5281/zenodo.4033077: 14 Ramsey circuits of length 1, 2, 4, ... 8192 on one trapped-ion qubit, each run once per round, 6,000 rounds in about 8 hours. Outcomes are counted as +1 and -1. One round is one shot of time. Every circuit has an outcome in every round, so any order can be replayed: the plan names one circuit per round and only that outcome is used.

**Drift bounds.** From the first 3,000 rounds only. I compare neighbouring block averages for blocks of 100, 200, 300, 500 and 1,000 rounds. A change is clear if it is over 4 standard errors. The bound of a circuit is its fastest clear change per round. If there is none, it is the slowest change this look could have shown (0.00018 per round).

**Check.** The true value is unknown, so I compare each report in the last 3,000 rounds with the average of the next 50 rounds. The allowed difference comes from the sharp interval, with the drift and the noise of those 50 rounds added, at 95%. Reports are made every 25 rounds and use only rounds from the second half.

| Test | Passes if |
| --- | --- |
| M. Real coverage | over all circuits with clear drift, taken one at a time, at least 90% of the reports are within the allowed difference. This is below 95% because the reports overlap in time |
| N. "More shots make it worse on a real machine" | for the average of all circuits with clear drift, using every round since the start has a larger mean squared error than the plan, and the 2.5% point of the difference is above zero (whole blocks of 500 rounds resampled) |
| O. The bound from the past holds later | in the second half no circuit shows a change that is faster than its bound by over 4 standard errors |

- If fewer than two circuits drift clearly, N cannot be tested, and I say so.
- **Control for M:** the usual 95% interval from averaging every round goes through the same check. It should fail.
- Also reported, without a mark: the sum over all 14 circuits, and the best mixed plan.
- **Tried first on 60 invented runs** (`results/hardware_dry.json`). M passed in 52 of the 53 runs with clear drift, and the control in none. N passed in 41 of 43. O failed in 7 of 60, so it can fail here too. After the first try I replaced a weaker mark for M (about 84%) by 90%, and added the control.
- **Seen before writing this:** the published paper, the list of files, the README, the layout of the data file with the outcomes hidden, and the first cells of the authors' notebook. These cells list the drift frequencies that the authors found, so I knew that the drift is slow. I have not seen any outcome.
- One change of the model: a round takes about 4.9 seconds, so "per shot" means "per round" here.
