# Research log

Newest last. Failures stay here.

## 29 December 2026: choosing the question
- First idea: a system that chooses quantum measurements, splits the shots and decides when to stop. A search showed most parts are done. Hart and Cirstoiu (arXiv 2612.06471) stop early with a guarantee that survives drift, but for a weighted average over the run, not for the present value.
- What I did not find in the papers I read: a limit on how well the present value can be known under drift, or the measurement order that gets near it. "Not found" is not proof that it does not exist.
- A first toy run used an error target so loose that drift hardly mattered, and it wrongly suggested that nothing was wrong. A second run with fixed shot numbers showed the effect.

## 29 December 2026: solver
- 25 small trial problems, every order tried: none beat the calculated optimum.
- The assumptions and pass marks were committed before the experiments (commits c3f0720 and dd08430).

## 29 December 2026: experiments, first run
- **The device experiment stopped with an error.** My starting noise was too high, so dephasing passed 50% before the end. I lowered the starting range for the two steady cases to 2-8%. No result had been seen.
- **It then "passed" with a useless answer.** The interval covered the truth every time because it was 8.8 wide on each side, 26 times too wide. The X and Y drift bounds differed only in the last decimal place, and the solver treated them as two different settings in the wrong order. The pass mark checked coverage only, so it could not see this.
- Fix: nearly equal bounds are now solved together first. A new test covers ten sizes of difference and failed before the fix. The device test now also needs a plan within 1% of the optimum. Interval after the fix: 0.34.
- All other experiments were run again with the fixed solver. The numbers agree with the first run (largest change 0.1%, in the spread-3 set).

## What did not turn out as hoped
- "The order matters" passed its mark (14% median, mark 10%) only for the problems it was registered for, where drift speeds differ up to 100 times. With a spread of 10 the median gain is 9.6%, and with a spread of 3 it is 4.9%. Against a good mixed plan, the order is a modest gain.
- The intervals are cautious. Coverage was 99.6% or more where 95% was asked.

## 29 December 2026: real data
- Found public, time-ordered data from a real trapped-ion processor (Proctor and others, 2020): 14 circuits repeated 6,000 times over about 8 hours. Not downloaded or used yet.
