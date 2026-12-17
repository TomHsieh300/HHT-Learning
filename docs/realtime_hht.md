# HHT in Real Time: a Sliding Window on a Drifting mHz QPO

> *How much does it cost to read the frequency of a drifting oscillation at the moment the newest
> sample arrives?* The HHT is defined for a whole record, with the past and the future on both sides of
> every point. A stream has only the past. This tutorial measures what that costs, on a simulation
> modelled on the ~8 mHz QPO of 4U 1636-53.

Companion code: [`docs/_realtime.py`](_realtime.py) (simulation and tracker),
[`docs/demo_realtime.py`](demo_realtime.py) (figures),
[`docs/solutions/realtime_hht.py`](solutions/realtime_hht.py) (every number below), and
[`tests/test_realtime.py`](../tests/test_realtime.py). The tracker is teaching code, not part of the
`hht` package. Prerequisites: [Ensemble EMD](ensemble_emd.md), [Hilbert transform in practice](hilbert_transform.md)
(Sections 6 and 7) and [Fourier, wavelet and HHT compared](fourier_wavelet_hht.md).
Translation: [繁體中文](realtime_hht.zh-TW.md).

---

## 1. What "real time" means for this data

The mHz QPO of 4U 1636-53 is analysed in Hsieh & Chou (2020) from XMM-Newton EPIC-pn timing-mode
events, which have a time resolution of 0.03 ms. For the HHT the events are binned into light curves of
**1.3333 s** resolution. The QPO has a period near 125 s, so a cycle is about 94 samples and the sixth IMF
carries it. A single continuous exposure lasts about 30 000 s, roughly 22 500 samples, and the
dynamic power spectra of that paper use a window of 1130 s, about ten cycles.

Two consequences shape everything below.

* **The data are binned before the decomposition.** The decomposition does not see 1 kHz samples, it sees
  one sample per 1.33 s. Section 7 shows why: at 1 kHz the same window costs seconds per EMD instead of
  milliseconds.
* **"Real time" has to be defined by the window**, not by the sampling rate. At every new bin, the last
  $`W`$ seconds are decomposed again and the frequency is read from the IMF that holds the QPO. The result
  of interest is the frequency at the newest sample of the window.

The count rate of the real source is not taken from the paper here. The noise level is a parameter
instead: with $`a`$ the fractional amplitude of the QPO and $`N`$ the number of counts in a bin,

```math
\frac{\sigma}{a} = \frac{\sqrt{N}}{aN} = \frac{1}{a\sqrt{N}}
```

is the Poisson standard deviation of one bin over the amplitude of the fundamental in that bin. The
simulation uses $`a=0.05`$, so $`\sigma/a=1`$ means 400 counts per bin (300 counts/s) and the QPO is as
large as the noise of one bin. The values 0.5, 1 and 2 are swept.

## 2. The simulated record

[`simulate`](_realtime.py) returns 12 000 s of a light curve whose rate is

```math
N\,\bigl[\,1 + a(\cos\varphi + h\cos(2\varphi+0.7))\,\bigr]\quad\text{counts per bin},
```

with Poisson noise, the frequency falling linearly from 9.5 mHz to 6 mHz (a drift of the kind that
precedes a type-I burst) and a harmonic of relative amplitude $`h=0.6`$. Two records (seeds 0 and 1) are
pooled in every table.

![A simulated record, and the frequency tracked in sliding windows](figures/realtime_example.png)

The lower panel is the point of the tutorial. The same windows give two estimates of the frequency: the
value **at the newest sample** (red) and the value **one cycle, 125 s, earlier** (blue). The first is
scattered over 0 to 16 mHz, the second follows the drift.

## 3. The tracker

For every window (1125 s, 843 samples, one every 300 s in the tables):

1. decompose it by EMD, EEMD or CEEMDAN (the ensembles use 30 members and noise of 0.2 of the standard
   deviation);
2. compute the instantaneous frequency of every IMF and keep those whose **median** frequency lies in
   4 to 14 mHz;
3. follow the one whose median is **nearest to the median followed in the previous window**
   (Section 6 explains why);
4. take the phase of that IMF and read the frequency as a difference over $`L=48`$ samples. In the interior
   it is centred. At the last sample only the past exists, so it is a backward difference over $`L/2`$
   samples, the average frequency of the last 32 s.

Nothing in the rule uses the true signal. It uses only the window and the previous choice, so it can run
at every update.

## 4. The cost of the newest sample

The error is measured at a given **lag behind the newest sample** of the window: lag 0 is the newest
sample, lag 125 s is one QPO cycle earlier. The true frequency is known, so the rms error of the frequency
can be computed for each lag.

![rms frequency error against the lag behind the newest sample](figures/realtime_errors.png)

Left panel, $`\sigma/a=1`$, window 1125 s (the dashed curves are the same decomposition applied to the
whole 12 000 s record at once, read at the same times):

| method | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s | whole record at 125 s |
|---|---|---|---|---|---|---|---|
| EMD | 4.74 | 3.69 | 3.44 | 3.43 | 2.47 | 2.09 | 1.68 |
| EEMD | 4.36 | 3.09 | 2.17 | 1.74 | 1.37 | 1.32 | 1.18 |
| CEEMDAN | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 | 0.51 |

(rms error in mHz.) Four things follow.

* **The newest sample is nearly useless.** Guessing the mean frequency of the record for every window gives
  an rms error of 1.01 mHz, the width of the drift divided by $`\sqrt{12}`$. At lag 0 every method is 4 to
  5.5 times worse than that, and CEEMDAN is worse than EMD.
* **The error falls with the lag and levels off at about one cycle.** For CEEMDAN it drops from 5.5 mHz to
  0.83 mHz between lag 0 and lag 125 s and then stays near 0.5 to 0.9 mHz. That is the cost of real time:
  the answer is available at the newest sample, but it is reliable one cycle later.
* **The plateau is the accuracy of the method, not of the window.** At one cycle the real-time error is 1.5
  to 2 times that of the decomposition of the whole record (0.83 against 0.51 mHz for CEEMDAN), and at
  500 s it is within 10 % of it for all three methods. What the window removes is the information of the
  future, and the future is needed only within about a cycle or two of the end.
* **The ensemble methods are what makes the plateau low.** Plain EMD stays at 2 to 3.4 mHz even far from
  the end: the failure under noise that [the comparison](fourier_wavelet_hht.md) (Section 5) shows, here with
  the QPO as large as the noise of one bin.
  CEEMDAN is the best of the three at every lag of one cycle or more.

The two end effects named in earlier tutorials act together here. EMD extrapolates the envelopes of the
last extrema ([EMD in practice](emd_algorithms.md), Section 5), and the Hilbert transform treats the
window as one period of a repeating record ([Hilbert transform in practice](hilbert_transform.md),
Section 6). Both are one-sided at the newest sample.

## 5. Noise and window length

Middle and right panels, CEEMDAN:

| | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| $`\sigma/a=0.5`$ | 4.21 | 3.09 | 2.10 | 0.64 | 0.32 | 0.28 |
| $`\sigma/a=1`$ | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |
| $`\sigma/a=2`$ | 4.55 | 3.31 | 2.68 | 1.31 | 1.24 | 0.99 |
| window 750 s | 5.72 | 4.20 | 2.78 | 0.90 | 0.84 | 0.93 |
| window 1125 s | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |
| window 2250 s | 5.74 | 4.20 | 2.68 | 0.98 | 0.68 | 0.47 |

* **Noise matters beyond one cycle and hardly at all at the end.** At lag 125 s the error grows from 0.64
  to 1.31 mHz as the noise doubles twice, while at lag 0 it is 4 to 5.5 mHz at every level. Near the end
  the limit is the missing future, not the noise.
* **A longer window does not buy a shorter delay.** The curves for 750 s, 1125 s and 2250 s agree at lags
  up to 125 s, within the scatter between the two records. A longer window helps only far from the end, at
  lag 500 s, and it costs update time. About ten cycles, the window of the paper's dynamic spectra, is enough.
* The tables pool two records of about 35 windows each, so differences of a few tenths of a mHz between
  neighbouring entries are within the scatter. The trends are the result, not the second digit.

## 6. Two choices that decide the result

**Which IMF to follow.** The QPO is often split between two neighbouring IMFs: in one window of the
simulation (without harmonic, CEEMDAN) the IMFs with median frequencies 10.5 and 7.7 mHz correlate with the
noise-free rate at 0.70 and 0.89. Following
*the most energetic IMF of the band* switches between them from window to window, and the frequency jumps. Following
*the one nearest the previous median* does not:

| rule | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| most energetic in the band | 5.64 | 3.63 | 4.05 | 3.24 | 3.97 | 4.38 |
| nearest the previous median | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |

At the end the two rules are alike, since neither can help there. From one cycle onward the continuity rule
is four to eight times better. The cost is a state carried from window to window, which also means a wrong
choice persists once made, and the first window uses the middle of the band, 8 mHz, as its reference.

**The difference lag $`L`$.** The phase is differentiated over $`L`$ samples:

| $`L`$ | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| 24 | 7.17 | 4.01 | 2.27 | 0.88 | 0.92 | 0.61 |
| 48 | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |
| 94 | 3.77 | 3.01 | 2.48 | 0.83 | 0.70 | 0.50 |

A longer difference averages more noise at the end, 3.8 instead of 7.2 mHz, but it smooths a drift over a
longer time. Beyond one cycle the choice makes no difference. It is the same trade as in
[Instantaneous frequency](instantaneous_frequency.md) (Section 6), now with one side missing.

## 7. Time per update, and the bin width

The cost of one EMD of a 1125 s window against the bin width:

| bin | samples | EMD |
|---|---|---|
| 1.333 s | 843 | 0.005 s |
| 0.1 s | 11 250 | 0.06 s |
| 0.01 s | 112 500 | 0.93 s |
| 0.001 s | 1 125 000 | 13.7 s |

(one Windows machine, one process; the timings depend on the machine.) Each ten-fold increase in the
number of samples multiplies the cost by about 15.

At the 1.33 s of the paper the update takes 7 ms for EMD, 178 ms for EEMD and 339 ms for CEEMDAN (30
members, one process), against a new bin every 1.33 s. **The time is not the constraint**, even for CEEMDAN,
and neither is a compiled core. At 1 kHz without binning one EMD alone takes about ten times the
interval between two updates of the paper's cadence, and the window holds a million samples. The QPO sits
at 8 mHz, so nothing in it needs the 1 kHz information: binning loses none of it.

## 8. What to take from this

* A sliding-window HHT delivers its frequency **one QPO cycle late**. Within a cycle of the newest sample the
  error is larger than that of a constant guess. After that it approaches the error of the whole-record
  decomposition.
* The ensemble methods (CEEMDAN best) are needed once the noise of a bin is comparable to the QPO. The time
  they need, a third of a second, fits in the 1.33 s of a bin.
* The IMF that holds the QPO has to be chosen by continuity with the previous window. The most energetic IMF
  of the band does not give a stable answer.
* Bin the events first. The window length (about ten cycles) matters less than the lag.

Limits of these numbers: one noise model (Poisson on a sinusoid and its harmonic), a linear drift, no gaps,
no red noise or low-frequency trend in the light curve (the real record has them, and an EMD absorbs a trend
into its last IMFs), and two records per entry.

## 9. Exercises

1. Guessing the mean frequency of the record gives an rms error of 1.01 mHz. Compare it with each method at
   lag 0 and at lag 125 s, and say at which lag each method starts to beat it.
2. How many QPO cycles of delay does each of the three methods need to reach an rms error below 1 mHz at
   $`\sigma/a=1`$?
3. Why does a longer window not shorten the delay?
4. Section 6 compares two selection rules. Give a situation in which the continuity rule is worse than the
   energy rule.
5. A window holds 843 samples at 1.333 s. How many samples would it hold at 1 kHz, and how long would one
   EMD take compared with the interval between two bins of the paper?
6. Change the tracker to read the frequency at lag 125 s instead of lag 0 and say what the user of the
   result gives up.

## 10. Solutions

**Exercise 1.** At lag 0 the errors are 4.74 (EMD), 4.36 (EEMD) and 5.54 mHz (CEEMDAN), 4 to 5.5 times the
1.01 mHz of the constant guess. Only CEEMDAN gets below it, from a lag of 125 s on (0.83, 0.85 and 0.55 mHz at
125, 250 and 500 s). EEMD (1.74, 1.37 and 1.32 mHz) and EMD (3.43, 2.47 and 2.09 mHz) stay above it for all
lags up to 500 s. The constant guess uses knowledge of the whole record that a stream does not have, so it is
a bar that a reading has to clear to be worth anything, not a method.

**Exercise 2.** Only CEEMDAN, with one cycle (0.83 mHz at 125 s; 2.30 mHz at half a cycle). EEMD stays between
1.3 and 1.7 mHz at lags of 1 to 4 cycles and EMD between 2.1 and 3.4 mHz.

**Exercise 3.** The delay comes from the end of the window, where the future is missing. A longer window
adds more past, and the past is not what is missing. The error far from the end is already within 10 % of that of the
whole record at 500 s (Section 4), and at one cycle the table of Section 5 shows no gain from 1125 s to 2250 s.

**Exercise 4.** When a second oscillation in the band is stronger than the QPO and the previous median was
on the QPO, the energy rule jumps to it while continuity stays. The reverse failure is when the QPO jumps by
more than the distance to a neighbouring IMF: continuity then keeps the wrong IMF. In the simulation the drift
is slow, 3.5 mHz in 12 000 s, so the second case does not arise. A faster drift would make it more likely.

**Exercise 5.** 1 125 000 samples. One EMD takes 13.7 s on the machine of the table, ten times the 1.33 s
interval, so the stream would fall behind.

**Exercise 6.** The result is then available 125 s after the sample it describes, with an error of 0.83 mHz
(CEEMDAN) instead of 5.54 mHz. What is given up is the ability to react to a change within the last cycle,
for instance a sudden change of the frequency.

## 11. References

* Hsieh, H.-E. & Chou, Y. (2020), *Phase-resolved analyses of mHz quasi-periodic oscillations in 4U
  1636-53 using Hilbert-Huang transform*, ApJ, [arXiv:2008.09321](https://arxiv.org/abs/2008.09321).
  Data description of Section 1.
* Torres, M. E., Colominas, M. A., Schlotthauer, G. & Flandrin, P. (2011), *A complete ensemble empirical mode
  decomposition with adaptive noise*, ICASSP. The CEEMDAN used here.
* Wu, Z. & Huang, N. E. (2009), *Ensemble empirical mode decomposition*, Adv. Adapt. Data Anal. 1, 1.
