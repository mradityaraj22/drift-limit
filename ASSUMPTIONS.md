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
