# The project in simple words, and hard questions

Paper: [doi:10.5281/zenodo.25796771](https://doi.org/10.5281/zenodo.25796771)

## In one minute
Imagine weighing a block of ice again and again to get a precise answer. The ice melts while you weigh it. A thousand weighings are better than ten, but a million are worse, because most of them describe ice that is gone.

A quantum computer is like that. One answer needs many repeated shots, and the machine changes while they run. I asked: what is the best anyone can do? The result is a limit. To halve the error you need a machine that changes eight times more slowly. More shots do not help after a point.

## Why eight times?
Two errors fight. With `n` recent shots, the chance error is about `1/sqrt(n)`. The drift error is about `rho * n`, because the oldest shot is `n` shots old. They are equal when `n` is about `rho^(-2/3)`, and then both are about `rho^(1/3)`. The cube root of 8 is 2.

## Why measure the fastest-drifting setting last?
Draw a line for each setting: how much a shot is worth against its age. A fast-drifting setting has a steep line. Always measure the setting whose line is highest. Two straight lines cross only once, so each setting gets one block, and the steepest line is on top only at the end.

## How can you prove that nobody can do better?
I build two imaginary machines. Both obey the drift bound. Their present values are far apart, but they differ only a little and only near the end. Any method sees almost the same data from both. If it guaranteed an interval shorter than the distance allows, it would have to tell them apart more reliably than the data permit. Choosing settings cleverly does not help: the data of any choice can be made from the most telling data by adding random noise.

## Hard questions
**Is this new?** The tools are not. If the order is fixed in advance, Juditsky and Nemirovski (2009, Theorem 3.2) already give a near-best estimate and a limit within a known factor of it. For one setting the cube root is classical. I did not find the case where several settings compete for shots while all of them drift: the best order, and a limit for methods that choose as they go. My search was one day of searching online, not a full review.

**Hart and Cirstoiu already handle drift. What is different?** Their interval stays valid under drift, but it covers a weighted average over the run. Mine covers the value now. The price is that I must assume a bound on the drift. Theirs needs none.

**Where does the drift bound come from?** From outside: calibration history or a separate drift study. If it is wrong, the promise is gone. I show this: 91% at twice the bound, near 0% at five times.

**Real drift jumps. Is your model realistic?** Not for jumps. A jump of 0.1 or 0.2 at a random moment leaves 84 to 87%, and a jump of 0.2 just before the report leaves 0%. A steady bound is a model, not a fact.

**Did you use a quantum computer?** Not myself. I used three published runs of trapped-ion qubits from one laboratory (Proctor and others, 2020). The rest is mathematics and simulation.

**How can you test on real data when the true value is unknown?** I compare each report with what the qubit did in the next 50 rounds, and allow for the noise and drift of those rounds. I fixed the rules before opening the outcomes. My reports agreed 98.4% of the time, ordinary averaging 28.7%. My allowed differences are wide (0.30 to 0.65 on a scale from -1 to 1), so I also gave averaging the same allowance: 39.6%.

**Does your method beat the usual ones?** Not always. On the drifting run it beats averaging everything by far, but a straight-line trend had a smaller typical error. On two runs with less drift simple averaging had less than half my error. My plan makes the *guaranteed* error small, and it has to allow for drift that the calibration cannot exclude. If you only want a small typical error on a machine that hardly drifts, average.

**How would anyone know the drift bound?** Measure it first. Proposition 9 turns calibration data into a bound with, say, 99% confidence. It only works if the calibration shows the drift at its top speed. A machine that speeds up later cannot be caught by any earlier data. A bound that is twice too large costs only 26%, because of the cube root.

**The agreement on runs 1 and 2 is almost 100%. Is that impressive?** No. The allowed differences there are about half of the largest outcome, so the test is easy. It agrees with the promise, but it does not show that the interval is useful for such short runs.

**Why blocks of 150 steps for the bounds?** I fixed that before the test, and it was short. Mostly the calibration then measured its own noise, so the bounds were large. After the test I tried 100 to 600 steps. Longer blocks give shorter intervals and fewer agreeing reports, always above 90%. Averaging stays best on those two runs. With 400 or 600 steps, averaging is no longer clearly worse for the circuit I had picked in run 1, so test T is weak evidence.

**Is 0.2% true for any number of settings?** For any fixed number, if the drift is slow enough. The rounding to whole shots has to be small too, which needs (number of settings)² times the drift bound to be small.

**Is averaging eight hours a fair opponent?** It is the extreme case. A plain average of about the last 100 rounds is almost as good as my plan, but you only learn that length afterwards. My plan calculates it in advance, with a guarantee. The better order made the guaranteed interval 20% shorter, but this run is too short to show a gain in the actual error.

**The order gains only 14%?** Yes, in the median, when the drift speeds are very different, and less otherwise. The main result is the limit, not the gain.

**The safe interval covers 99.6%, not 95%. Isn't it too long?** Yes, by about 40%. It uses Hoeffding's inequality, which holds for any number of shots but is loose. The sharp interval uses the normal distribution, covers about 95% in the worst case, and is within 0.2% of the limit when drift is slow and there are more shots than the plan needs. It needs independent shots. With too few shots for drift to matter, the gap is up to 19%.

**So the problem is solved?** Inside this model, for slow drift and many shots, almost. Outside it, no: other kinds of drift, few shots, joint measurements and choosing the report time are open.

**Is this artificial intelligence or a quantum advantage?** Neither. It is statistics for quantum experiments.

## Words to know
- **Shot:** one run of the circuit with one reading.
- **Setting:** which property is read, for example all qubits in the X basis.
- **Half-width:** the number after the plus-minus sign.
- **Coverage:** how often the interval holds the truth.
