# The project in simple words, and hard questions

## In one minute
Imagine weighing a block of ice again and again to get a precise answer. The ice melts while you weigh it. A thousand weighings are better than ten, but a million are worse, because most of them describe ice that is gone.

A quantum computer is like that. One answer needs many repeated shots, and the machine changes while they run. I asked: what is the best anyone can do? The result is a limit. To halve the error you need a machine that changes eight times more slowly. More shots do not help after a point.

## Why eight times?
Two errors fight. With `n` recent shots, the chance error is about `1/sqrt(n)`. The drift error is about `rho * n`, because the oldest shot is `n` shots old. They are equal when `n` is about `rho^(-2/3)`, and then both are about `rho^(1/3)`. The cube root of 8 is 2.

## Why measure the fastest-drifting setting last?
Draw a line for each setting: how much a shot is worth against its age. A fast-drifting setting has a steep line. Always measure the setting whose line is highest. Two straight lines cross only once, so each setting gets one block, and the steepest line is on top only at the end.

## How can you prove that nobody can do better?
I build two imaginary machines. Both obey the drift bound. Their present values are far apart, but they differ only a little and only near the end. Any method sees almost the same data from both. If it promised an interval shorter than the distance allows, it would have to tell them apart more reliably than the data permit.

## Hard questions
**Is this new?** The tools are not: Hoeffding 1963, Donoho 1994, Sacks and Ylvisaker 1978. I did not find this problem, with several settings competing for shots while all of them drift, nor its order or limit. My search was one day of searching online, not a full review.

**Hart and Cirstoiu already handle drift. What is different?** Their interval stays valid under drift, but it covers a weighted average over the run. Mine covers the value now. The price is that I must assume a bound on the drift. Theirs needs none.

**Where does the drift bound come from?** From outside: calibration history or a separate drift study. If it is wrong, the promise is gone. I show this: 91% at twice the bound, near 0% at five times.

**Real drift jumps. Is your model realistic?** Not for jumps. A jump of 0.1 or 0.2 breaks the promise (84 to 87%). A steady bound is a model, not a fact.

**Did you use a quantum computer?** No. This is mathematics and simulation.

**The order gains only 14%?** Yes, in the median, when the drift speeds are very different, and less otherwise. The main result is the limit, not the gain.

**Your coverage is 99.6%, not 95%. Isn't the interval too long?** For one given machine, yes. It must work for the worst machine. It is at most 1.644 times the limit, and part of that factor may be the proof of the limit, not the plan.

**Is this artificial intelligence or a quantum advantage?** Neither. It is statistics for quantum experiments.

## Words to know
- **Shot:** one run of the circuit with one reading.
- **Setting:** which property is read, for example all qubits in the X basis.
- **Half-width:** the number after the plus-minus sign.
- **Coverage:** how often the interval holds the truth.
