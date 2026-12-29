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

## 29 December 2026: a line-by-line check of the proofs
No theorem was false, but several sentences were wrong or too strong, and a closer earlier result was missing.
- **The limit could be stronger.** I had bounded the best test with the Cauchy-Schwarz inequality. Computing its error directly raises the limit by 18% for slow drift. A shorter interval based on the normal distribution then almost reaches it. Tests I to L were committed (23132b1) before their runs.
- **Missing credit.** For an order fixed in advance, Juditsky and Nemirovski (2009, Theorem 3.2) already have a near-best estimate and a matching limit. Now stated in the paper. Drifting bandits with the same drift assumption (Krishnamurthy and Gopalan, 2021) are now cited too.
- **Wrong or too strong, now corrected:** the ratio to the limit needs enough shots (at 1,000 shots it is worse); a table note said that drift was "no obstacle" where it was; the high coverage comes from Hoeffding's inequality, not from "having to work for every machine"; the solver failure was one very old shot for X, not separate blocks; the limit for the simulated device is for any machine with the same bounds, not for that device.
- **Few shots.** With 6 to 8 shots my rounded plan can be 14% worse than the best order. Now in the paper.
- The first version of the new code was slow, so I stopped its run on the 800 problems before seeing any result, made it faster, and checked that the numbers agree within 0.00003%.
- **A fragile test.** After that change one plan had 8,591 shots instead of 8,589. This shifted the random numbers, so test J ran on other random problems than before. It passed both times (lowest coverage 94.38%, then 94.45%). The plan now rounds one internal number, so that small differences between computers no longer do this. Everything was then run again (lowest coverage 94.55%), and the paper uses that last run.

## 29 December 2026: second check of the proofs
- The new limit, the sharp interval and both ratios held up.
- **Corrected:** "many shots" was the wrong condition for the 0.2%: there must be more shots than the plan uses, or the gap can be 19%. The sharp interval needs an error rate below 1/2. The earlier result of Juditsky and Nemirovski is within a known factor, not matching. The credit in the first entry above is worded too strongly in that respect.
- **Closed a gap:** a bound on the loss from rounding shared shots (Corollary 3 in the paper), with a unit test.

## 29 December 2026: real hardware
- Downloaded the archive of Proctor and others (checksum correct). Rules, code and a trial on 60 invented runs were committed (1b86106) before the outcomes were opened.
- The first attempt to read the file stopped: I expected the header "0, 1" and it says "1, 0". Only this check was changed. Swapping the labels changes no test.
- **All three tests passed.** M: 98.4% of 628 reports agreed with the next 50 rounds (mark 90%), the usual interval 28.7%. N: averaging every round is clearly worse. O: no bound from the first half was broken in the second.
- A separate program (`scripts/recheck_hardware.py`), reading the original archive and using none of the project's code, gave 97.4% and 28.7% (its reports start at slightly other rounds).
- Added after the test, and marked so: the curve of error against the number of rounds, and a control with the outcomes shuffled in time. With the drift destroyed, averaging every round is fine again (0.059, which is the noise of the comparison).
- Also added after the test: is the plan only better because its interval is wide (0.30 to 0.65)? No. With the same allowance averaging every round agrees 39.6% of the time.
- **Not shown:** a gain in actual error from the best order (6%, one short run). There is one pause of 54 seconds in the data, which counting in rounds ignores.

## 29 December 2026: revision after a reader's comments
- The repository was made public (cb240a7) before this revision.
- Added: Proposition 9 (drift bound from calibration), Corollary 10 (time lost at each change), `small_plan`, two more real runs, six rival methods, a table of the closest work, confidence intervals for the simulated coverage. Rules committed first (99766dd). Tests P to U passed.
- **The rivals win on calm machines.** On runs 1 and 2 averaging everything had errors of 0.047 and 0.037, my plan 0.124 and 0.135. On the drifting Ramsey run a straight-line trend had 0.090, my plan 0.120. I had seen this in the invented runs and written it down as my expectation.
- **Test S is weak.** The allowed differences are 0.46 to 0.59, and averaging everything with the same allowance agreed 93.0% and 99.6% of the time.
- Found before the data was opened: my first rule for the signs of the idle circuits forgot to subtract the value at zero phase and would have picked the wrong circuits. Printing the table of signs showed it.
- New papers read or checked for the comparison: Mazzetto and Upfal 2023, Low 1997, Bhardwaj and others 2026, Majumder and others 2020 (details checked with arXiv and Crossref, abstracts read).
- A separate program (`scripts/recheck_idle.py`), reading the original archive, using none of the project's code and finding the signs in another way, gave the same results for tests S, T and U: 99.8% of 515 and 97.5% of 718 reports.
- **A second check of the proofs and of the real-data section.** No theorem was wrong. It found:
  - A bug: `plan()` stopped with an error on some problems with very few shots, because the only shot of one setting was given to another. Fixed, and checked once on 301 random problems. A new test keeps 25 of the kind where the old program stopped. It never gave a wrong answer, and no stored result changed.
  - Corollary 8 said "whatever K" also for whole-shot plans. That needs K² times the largest drift bound to be small. Corrected.
  - The block length of 150 steps in S, T and U was not stated in the paper and matters a lot. Other lengths are now shown. With 400 or 600 steps averaging everything is no longer clearly worse for the circuit of test T.
  - The rivals' shortest window was too long for the Ramsey run. With shorter ones two of them equal my plan there.
  - "Kept its promise" was too strong for agreement with the next outcomes. The uneven spacing of the steps, the use of all circuits in the first half and the exact claim of Low (1997) were not described correctly. Corrected.
