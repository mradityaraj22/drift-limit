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
