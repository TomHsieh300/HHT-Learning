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
precedes a type-I burst) and a harmonic of relative amplitude $`h=0.6`$. Four records (seeds 0 to 3) are
pooled in every table.

![A simulated record, and the frequency tracked in sliding windows](figures/realtime_example.png)

The lower panel is the point of the tutorial. The same windows give two estimates of the frequency: the
value **at the newest sample** (red) and the value **one cycle, 125 s, earlier** (blue). The first
scatters from about -11 to 18 mHz (the panel is cut at 0 and 16 mHz, so 22 of the 146 red points are outside
it), the second follows the drift.

### The instantaneous frequency and the Hilbert spectrum of a window

![The last window, and the Hilbert spectrum three ways](figures/realtime_spectrum.png)

The top row is one window, the last of the record. Its instantaneous amplitude (left) is 13.8 counts/s
in the middle and rises to 58.0 counts/s at the newest sample and 59.8 counts/s at the oldest: the
envelope of the Hilbert transform is distorted at both ends of a window, not only the phase. The
instantaneous frequency (right) is a continuous curve over the window. In this window the error at the
newest sample is +0.72 mHz, a good case: over all 146 windows of the record the rms error at the newest
sample is 5.90 mHz.

The bottom row is the Hilbert spectrum, the amplitude of every (time, frequency) point added into
time-frequency cells, built three ways from the same data. Left, the whole record decomposed once (the
offline spectrum, the one a published paper shows). Middle, what a real-time user holds: from every window
only the newest 75 s are kept, and they scatter over 0 to 16 mHz. Right, the same windows read one cycle
(125 s) later: the ridge along the drift is back. The spectrum of a real-time run is therefore the
middle panel at the moment of observation and the right panel one cycle later.

## 3. The tracker

For every window (1125 s, 843 samples, one every 450 s in the tables):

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
| EMD | 4.96 | 3.99 | 3.46 | 3.18 | 2.83 | 3.11 | 1.95 |
| EEMD | 4.98 | 3.47 | 2.32 | 1.76 | 1.19 | 1.50 | 1.34 |
| CEEMDAN | 4.71 | 3.52 | 2.45 | 0.85 | 0.60 | 0.61 | 1.11 |

(rms error in mHz, four records.) Four things follow.

* **The newest sample is nearly useless.** Guessing the mean frequency of the record for every window gives
  an rms error of 1.01 mHz, the width of the drift divided by $`\sqrt{12}`$. At lag 0 every method is 4.7 to
  4.9 times worse than that.
* **The error falls with the lag and levels off at about one cycle.** For CEEMDAN it drops from 4.7 mHz to
  0.85 mHz between lag 0 and lag 125 s and then stays near 0.6 mHz. That is the cost of real time: the
  answer is available at the newest sample, but it is reliable one cycle later.
* **The plateau is the accuracy of the method, not of the window.** From one cycle on, the real-time errors
  are of the same order as those of the decomposition of the whole record read at the same times (the last
  column; its values scatter between lags, CEEMDAN 0.52 to 1.11 mHz, so ratios between the two are not
  quoted).
* **The ensemble methods are what makes the plateau low.** Plain EMD stays at 2.8 to 3.2 mHz even far from
  the end: the failure under noise that [the comparison](fourier_wavelet_hht.md) (Section 5) shows, here with
  the QPO as large as the noise of one bin. From one cycle on CEEMDAN is the best of the three at every lag.

### Where the error at the newest sample comes from

The two end effects named in earlier tutorials act here. EMD extrapolates the envelopes of the last extrema
([EMD in practice](emd_algorithms.md), Section 5), and the Hilbert transform treats the window as one period
of a repeating record ([Hilbert transform in practice](hilbert_transform.md), Section 6). To see which
matters, the same windows are analysed without noise, and without EMD. The records here have no harmonic,
so that the noise-free rate is a pure drifting cosine:

| | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| Hilbert transform alone, noise-free | 4.37 | 2.31 | 0.50 | 0.20 | 0.12 | 0.09 |
| EMD, noise-free | 4.45 | 2.34 | 0.33 | 0.15 | 0.06 | 0.01 |
| CEEMDAN, noise-free | 5.20 | 3.63 | 3.65 | 3.52 | 2.65 | 8.46 |
| EMD, $`\sigma/a=1`$ | 5.56 | 4.25 | 3.53 | 5.56 | 5.56 | 4.79 |
| CEEMDAN, $`\sigma/a=1`$ | 5.01 | 3.65 | 2.83 | 2.66 | 2.97 | 1.98 |

* **Most of the error at the newest sample is the end treatment of the phase estimate** (the transform and the
  one-sided difference), not noise and not EMD.
  The Hilbert transform alone, on a noise-free drifting cosine, is 4.37 mHz wrong at the newest sample,
  2.31 mHz half a minute back, 0.5 mHz at 62 s and 0.20 mHz at one cycle. EMD on the noise-free rate gives
  the same numbers, and noise raises lag 0 only to 5.0 to 5.6 mHz.
* **A causal FIR transformer removes that end effect and pays for it in latency.** The FIR of
  [Hilbert transform in practice](hilbert_transform.md) (Section 7) with 2M+1 coefficients needs M future
  samples. On the noise-free rate, read $`M+24`$ samples back (24 samples because the phase is differenced
  over 48), it is wrong by 0.5 mHz for M=24 (latency 32 s), 0.21 mHz for M=47 (63 s) and 0.07 mHz for M=94
  (125 s). The short ones lose accuracy near DC, as that section says. The waiting time is the price in either
  design.
* **With noise, the transformer is no longer the limit.** The records without harmonic are harder: EMD stays
  at 5 mHz and CEEMDAN at 2 to 3 mHz at one cycle (below), and the FIR variant on the noisy rate is no better
  than the FFT one (2.5 to 4.2 mHz for the three M against 2.0 to 3.0 mHz). CEEMDAN fails even on the
  noise-free record at 500 s, because the ensemble noise splits one oscillation between neighbouring IMFs and
  the tracker can then follow the wrong half. EMD on the same noise-free record is exact.
* **The result depends on the signal.** Per record, at one cycle, CEEMDAN with the harmonic gives 1.11, 0.68,
  0.53 and 0.98 mHz; without it 2.82, 3.20, 2.37 and 2.14 mHz (and 4.70 mHz at 250 s for one of them).
  The tables of this tutorial are for the signal with a harmonic of relative amplitude 0.6.

## 5. Noise and window length

Middle and right panels, CEEMDAN, records with the harmonic:

| | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| $`\sigma/a=0.5`$ | 4.61 | 3.26 | 2.27 | 0.75 | 0.36 | 0.28 |
| $`\sigma/a=1`$ | 4.71 | 3.52 | 2.45 | 0.85 | 0.60 | 0.61 |
| $`\sigma/a=2`$ | 4.51 | 3.35 | 2.36 | 1.35 | 1.34 | 1.00 |
| window 750 s | 5.62 | 3.98 | 2.42 | 0.92 | 0.76 | 0.48 |
| window 1125 s | 4.71 | 3.52 | 2.45 | 0.85 | 0.60 | 0.61 |
| window 2250 s | 5.68 | 3.93 | 2.34 | 0.77 | 0.56 | 0.46 |

* **Noise matters beyond one cycle and hardly at all at the end.** At lag 125 s the error grows from 0.75
  to 1.35 mHz as the noise doubles twice, while at lag 0 it is 4.5 to 4.7 mHz at every level. Near the end
  the limit is the end effect of Section 4, not the noise.
* **A longer window does not buy a shorter delay.** At one cycle the three windows give 0.92, 0.85 and
  0.77 mHz, and the curves agree at the lags up to 62 s (the lag-0 values, 5.62, 4.71 and 5.68 mHz, differ by
  up to 1 mHz and show no trend with the window length). A longer window helps little far from the end, and
  it costs update time. About ten cycles, the window of the paper's dynamic spectra, is
  enough.
* The tables pool four records of about 25 windows each, so differences of a few tenths of a mHz between
  neighbouring entries are within the scatter. The trends are the result, not the second digit.

## 6. Two choices that decide the result

**Which IMF to follow.** The QPO is often split between two neighbouring IMFs: in one window of the
simulation (without harmonic, CEEMDAN) the IMFs with median frequencies 10.5 and 7.7 mHz correlate with the
noise-free rate at 0.70 and 0.89. Following
*the most energetic IMF of the band* switches between them from window to window, and the frequency jumps.
Following *the one nearest the previous median* does not:

| rule | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| most energetic in the band | 4.26 | 3.28 | 3.17 | 4.17 | 4.35 | 4.06 |
| nearest the previous median | 4.71 | 3.52 | 2.45 | 0.85 | 0.60 | 0.61 |

At the end the two rules are alike, since neither can help there. From one cycle onward the continuity rule
is five to seven times better. The cost is a state carried from window to window, which also means a wrong
choice persists once made, and the first window uses the nominal QPO frequency, 8 mHz, as its reference.

**The difference lag $`L`$.** The phase is differentiated over $`L`$ samples:

| $`L`$ | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| 24 | 6.13 | 3.76 | 2.42 | 0.91 | 1.14 | 0.68 |
| 48 | 4.71 | 3.52 | 2.45 | 0.85 | 0.60 | 0.61 |
| 94 | 3.52 | 2.86 | 2.33 | 0.85 | 0.37 | 0.48 |

A longer difference averages more noise at the end, 3.5 instead of 6.1 mHz, but it smooths a drift over a
longer time. From one cycle on the choice matters little. It is the same trade as in
[Instantaneous frequency](instantaneous_frequency.md) (Section 6), now with one side missing.

## 7. Time per update, and the bin width

The cost of one EMD of a 1125 s window against the bin width:

| bin | samples | EMD |
|---|---|---|
| 1.333 s | 843 | 0.006 s |
| 0.1 s | 11 250 | 0.06 s |
| 0.01 s | 112 500 | 0.92 s |
| 0.001 s | 1 125 000 | 14.1 s |

(one Windows machine, one process; the timings depend on the machine.) Each ten-fold increase in the
number of samples multiplies the cost by about 15.

At the 1.33 s of the paper the whole update takes 7 ms for EMD, 176 ms for EEMD and 335 ms for CEEMDAN (30
members, one process), against a new bin every 1.33 s. **The time is not the constraint**, even for CEEMDAN,
and neither is a compiled core. At 1 kHz without binning one EMD alone takes about ten times the
interval between two bins of the paper, and the window holds a million samples. The QPO sits at 8 mHz, so
nothing in it needs the 1 kHz information: binning loses none of it.

## 8. What to take from this

* A sliding-window HHT, as built here, delivers its frequency **about one QPO cycle late**. Within a cycle of
  the newest sample the error is larger than that of a constant guess. After that it is of the order of the
  error of the whole-record decomposition. Most of the first part is the end treatment of
  the phase estimate, which a causal FIR transformer trades for a latency of its own.
* The ensemble methods (CEEMDAN best) are needed once the noise of a bin is comparable to the QPO. The time
  they need, a third of a second, fits in the 1.33 s of a bin.
* The IMF that holds the QPO has to be chosen by continuity with the previous window. The most energetic IMF
  of the band does not give a stable answer.
* Bin the events first. The window length (about ten cycles) matters less than the lag.
* The result depends on the signal: with a harmonic the plateau is near 0.6 to 0.9 mHz, without it 2 to
  3 mHz in these records, and the tracker can lock onto the wrong half of a split mode.

Limits of these numbers: the tracker is not the pipeline of the paper (which repeats CEEMD 10³ times for
confidence limits, applies a post-processing EMD and a normalised Hilbert transform); which of the three
$`\sigma/a`$ rows matches the real light curves is not established here, since the count rate was not taken
from the paper; one noise model (Poisson on a sinusoid and its harmonic), a linear drift, no gaps, no red
noise or low-frequency trend in the light curve (the real record has them, and an EMD absorbs a trend into
its last IMFs), and four records per entry.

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
7. The Hilbert transform alone is 4.37 mHz wrong at the newest sample of a noise-free drifting cosine. Does
   that number show noise, the EMD or the end treatment of the phase estimate, and what does a causal FIR
   transformer change?

## 10. Solutions

**Exercise 1.** At lag 0 the errors are 4.96 (EMD), 4.98 (EEMD) and 4.71 mHz (CEEMDAN), 4.7 to 4.9 times the
1.01 mHz of the constant guess. Only CEEMDAN gets below it, from a lag of 125 s on (0.85, 0.60 and 0.61 mHz at
125, 250 and 500 s). EEMD (1.76, 1.19 and 1.50 mHz) and EMD (3.18, 2.83 and 3.11 mHz) stay above it for all
lags up to 500 s. The constant guess uses knowledge of the whole record that a stream does not have, so it is
a bar that a reading has to clear to be worth anything, not a method.

**Exercise 2.** Only CEEMDAN, with one cycle (0.85 mHz at 125 s; 2.45 mHz at half a cycle). EEMD stays between
1.2 and 1.8 mHz at lags of 1 to 4 cycles and EMD between 2.8 and 3.2 mHz.

**Exercise 3.** The delay comes from the end of the window, where the future is missing. A longer window
adds more past, and the past is not what is missing. At one cycle the windows of 750 s, 1125 s and 2250 s give
0.92, 0.85 and 0.77 mHz (Section 5), within the scatter.

**Exercise 4.** When a second oscillation in the band is stronger than the QPO and the previous median was
on the QPO, the energy rule jumps to it while continuity stays. The reverse failure is when the QPO jumps by
more than the distance to a neighbouring IMF: continuity then keeps the wrong IMF. In the simulation the drift
is slow, 3.5 mHz in 12 000 s, so the second case does not arise. A faster drift would make it more likely.
The tracker also fails when a mode is split between neighbouring IMFs (Section 4).

**Exercise 5.** 1 125 000 samples. One EMD takes 14.1 s on the machine of the table, ten times the 1.33 s
interval, so the stream would fall behind.

**Exercise 6.** The result is then available 125 s after the sample it describes, with an error of 0.85 mHz
(CEEMDAN) instead of 4.71 mHz. What is given up is the ability to react to a change within the last cycle,
for instance a sudden change of the frequency.

**Exercise 7.** It shows the end treatment of the phase estimate: the FFT version treats the window as one
period of a repeating record, so the two ends are joined although the phase and the frequency differ there,
and the difference over 48 samples is one-sided at the last sample. This tutorial does not separate the two.
EMD has no part in it, since the number is the same with and without EMD. A causal FIR transformer has no such joint, but it needs M future samples, so its
value is complete only M samples back: 0.07 mHz at 157 s for M=94 on the noise-free rate.

## 11. References

* Hsieh, H.-E. & Chou, Y. (2020), *Phase-resolved analyses of mHz quasi-periodic oscillations in 4U
  1636-53 using Hilbert-Huang transform*, ApJ, [arXiv:2008.09321](https://arxiv.org/abs/2008.09321).
  Data description of Section 1.
* Torres, M. E., Colominas, M. A., Schlotthauer, G. & Flandrin, P. (2011), *A complete ensemble empirical mode
  decomposition with adaptive noise*, ICASSP. The CEEMDAN used here.
* Wu, Z. & Huang, N. E. (2009), *Ensemble empirical mode decomposition*, Adv. Adapt. Data Anal. 1, 1.
