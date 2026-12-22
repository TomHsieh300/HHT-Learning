# HHT in Real Time: a Sliding Window on a Drifting mHz QPO

> *How much does it cost to read the frequency of a drifting oscillation at the moment the newest
> sample arrives?* The HHT is defined for a whole record, with the past and the future on both sides of
> every point. A stream has only the past. This tutorial measures what that costs, on a simulation
> modelled on the ~8 mHz QPO of 4U 1636-53.

Companion code: [`docs/_realtime.py`](_realtime.py) (simulation and tracker),
[`docs/demo_realtime.py`](demo_realtime.py) (figures),
[`docs/solutions/realtime_hht.py`](solutions/realtime_hht.py) (every number below), and
[`tests/test_realtime.py`](../tests/test_realtime.py). The tracker is teaching code, not part of the
`hht` package; the repeated CEEMD it uses is [`hht.repeat_ceemd`](api.md#following-an-imf-over-repeats). Prerequisites: [Ensemble EMD](ensemble_emd.md), [Hilbert transform in practice](hilbert_transform.md)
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

The top row is one window, the last of the record. Its instantaneous amplitude (left) has a median of
13.8 counts/s and rises to 58.0 counts/s at the newest sample and 59.8 counts/s at the oldest: the
envelope of the Hilbert transform is distorted at both ends of a window, not only the phase. The
instantaneous frequency (right) is a continuous curve over the window. In this window the error at the
newest sample is +0.72 mHz, a good case: over all 146 windows of the record the rms error at the newest
sample is 5.90 mHz.

The bottom row is the Hilbert spectrum, the amplitude of every (time, frequency) point added into
its time-frequency cell, each time column then divided by its number of points so that every column weighs
the same, built three ways from the same data. Left, the whole record decomposed once (the
offline spectrum, the one a published paper shows). Middle, what a real-time user holds: from every window
only the newest 75 s are kept, and they scatter over 0 to 16 mHz. Right, the same windows read one cycle
(125 s) later: the ridge along the drift is back. The spectrum of a real-time run is therefore the
middle panel at the moment of observation and the right panel one cycle later.

## 3. The tracker

For every window (1125 s, 844 samples, one every 450 s in the tables):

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
  an rms error of 1.01 mHz over the whole record, the width of the drift divided by $`\sqrt{12}`$, and of
  0.96 mHz at the times the table scores (window ends every 450 s, lag 0). At lag 0 every method is 4.9 to
  5.2 times worse than that.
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
| 1.333 s | 844 | 0.006 s |
| 0.1 s | 11 250 | 0.06 s |
| 0.01 s | 112 500 | 0.92 s |
| 0.001 s | 1 125 000 | 14.1 s |

(one Windows machine, one process; the timings depend on the machine.) Each ten-fold increase in the
number of samples multiplies the cost by about 15.

At the 1.33 s of the paper the whole update takes 7 ms for EMD, 176 ms for EEMD and 335 ms for CEEMDAN (30
members, one process), against a new bin every 1.33 s. **For one decomposition the time is not the
constraint**, even for CEEMDAN, and neither is a compiled core. The pipeline of the papers repeats the
decomposition 1000 times, which is another matter (Section 8). At 1 kHz without binning one EMD alone takes about ten times the
interval between two bins of the paper, and the window holds a million samples. The QPO sits at 8 mHz, so
nothing in it needs the 1 kHz information: binning loses none of it.

## 8. The CEEMD repeated 1000 times of the papers, rebuilt here

Hsieh & Chou (2020, Section 3) and Su et al. (2015, Section 3.3) do not decompose a window once. The CEEMD
(complementary EEMD) with a post-processing EMD is repeated 10³ times with different white noise, which
gives 10³ versions of the QPO IMF. The Hilbert transform of every version gives an instantaneous amplitude
and frequency, and their mean and standard deviation over the versions, sample by sample, are the confidence
limits. A stretch of the record has a significant oscillation where the mean amplitude is above the time
average of its 3σ lower limit (mean minus three standard deviations).

[`hht.repeat_ceemd`](api.md#following-an-imf-over-repeats) rebuilds this for a window from the descriptions in the papers, with [`hht.postprocess`](api.md#following-an-imf-over-repeats) for the
post-processing EMD (from the fastest component to the slowest, the first IMF of the component plus what the
faster ones left over is kept, and the rest is carried on; what remains after the last component is one more
row, so nothing is lost; [ensemble_emd.md](ensemble_emd.md), section 8, explains and measures it). Every repeat chooses its IMF by continuity with the same previous median, and the
noise of repeat $`r`$ is the $`r`$-th child of one `SeedSequence`, so a run is reproducible and no two
repeats share a draw. [`realtime_ceemd.py`](solutions/realtime_ceemd.py) prints the numbers below.

Four things are choices of this tutorial, not of the papers: the CEEMD uses 10 noise draws (20 EMDs) of 0.2
of the standard deviation, since the number of draws and the noise amplitude were not found in the two
papers; the Hilbert transform is the FFT analytic signal, not the normalised Hilbert transform of the
papers; it is the plain CEEMD of this package, not the fast algorithm the papers cite; and the time average
of the 3σ lower limit is taken over one window of 1125 s, where the papers take it over the record. The 4
records of Section 2 are used, with 100 repeats per window in the tables. What follows is therefore a
reconstruction, and says nothing about how the pipeline of the papers behaves on the real light curves; [HHT on real data](real_mhz_qpo.md) runs it on them.

### Cost

One repeat of a window of 1125 s takes 0.136 s, so 1000 repeats take 136 s in one process: 102 bins of
1.33 s, about one QPO cycle. The repeats are independent of each other, so they distribute over processes:
two windows of 1000 repeats in two processes took 129 s. One core keeps up with the stream only at 9 repeats
per bin (1.33 s / 0.136 s); 1000 repeats at every bin would take about 100 cores.

### A compiled core, for a Hz-range QPO

The 136 s above belong to an mHz QPO. A Hz-range QPO (Su et al. 2015: 4 Hz, 0.01 s bins) has a window of about
ten cycles of 250 samples and a cycle of 0.25 s, so an update per cycle needs the 1000 repeats in 0.25 s. The
Python path takes about a minute for them, and the time goes to small NumPy calls (the spline, the extrema), which is
interpreter overhead and not arithmetic. The [compiled core](compiled_core.md) runs the sifting and the EMDs of a
batch of rows in C; `python -m hht._build_core` builds it with any C compiler, and [`hht.repeat_ceemd`](api.md#following-an-imf-over-repeats) uses it
when it is built (`HHT_CORE=0` selects the Python reference). The noise is drawn by NumPy exactly as in the Python path,
the core decomposes a batch of rows per call, and the Hilbert transform (a Bluestein or mixed-radix FFT, the unwrap, the
median frequency) and the choice of the IMF run in C on the same batch, in threads. The result agrees with the Python path
to rounding (1e-9 Hz on the corpus) and is bit-identical for every number of threads. [`realtime_core.py`](solutions/realtime_core.py) prints the timings below. Its
windows are those of the 4 Hz case with the time axis stretched by 500 (4 Hz at 0.01 s is 8 mHz at 5 s), because the band
of the tracker is that of the 8 mHz QPO; the decompositions do not depend on the unit of time. The timings
are those of the decomposition and of the selection; plotting is not included.

One EMD of such a window, with the number of IMFs of the CEEMD (one core):

| window | Python | C | ratio |
|---|---|---|---|
| 250 samples at 0.01 s (10 cycles) | 2.62 ms | 85 µs | 31 |
| 500 samples at 0.01 s (20 cycles) | 3.65 ms | 135 µs | 27 |
| 844 samples at 0.01 s (34 cycles) | 4.94 ms | 204 µs | 24 |
| 2500 samples at 0.001 s (10 cycles) | 12.54 ms | 689 µs | 18 |

1000 repeats (a CEEMD of 10 noise draws, 20 EMDs, plus the post-processing). Python on one core takes 58 s (250 samples), 97 s (500), 140 s (844) and 312 s (2500). The core, in seconds, with the Hilbert transform and the selection in NumPy (`numpy`) and in C (`C`), by the number of threads; the two variants alternate round by round, and the ratio is that of the medians:

| window | variant | 1 thread | 2 | 4 | 8 | 12 | 22 |
|---|---|---|---|---|---|---|---|
| 250 samples at 0.01 s (10 cycles) | numpy | 3.746 | 1.855 | 1.328 | 1.124 | 0.601 | 0.512 |
| | C | 3.174 | 1.556 | 1.070 | 0.884 | 0.459 | 0.388 |
| | ratio | 1.18 | 1.19 | 1.24 | 1.27 | 1.31 | 1.32 |
| 500 samples at 0.01 s (20 cycles) | numpy | 3.250 | 2.002 | 1.405 | 1.140 | 1.068 | 1.032 |
| | C | 3.024 | 1.714 | 1.055 | 0.758 | 0.692 | 0.675 |
| | ratio | 1.07 | 1.17 | 1.33 | 1.50 | 1.54 | 1.53 |
| 844 samples at 0.01 s (34 cycles) | numpy | 6.293 | 4.053 | 3.043 | 2.665 | 2.452 | 2.281 |
| | C | 6.695 | 3.497 | 2.216 | 1.457 | 1.273 | 1.237 |
| | ratio | 0.94 | 1.16 | 1.37 | 1.83 | 1.93 | 1.84 |
| 2500 samples at 0.001 s (10 cycles) | numpy | 21.53 | 12.72 | 9.213 | 13.17 | 12.89 | 12.81 |
| | C | 19.45 | 10.66 | 6.712 | 8.618 | 8.139 | 8.088 |
| | ratio | 1.11 | 1.19 | 1.37 | 1.53 | 1.58 | 1.58 |

and the same call, with the stage in C, on 22 threads with fewer repeats, in seconds (median of the runs):

| window | 10 | 30 | 100 | 300 | 1000 |
|---|---|---|---|---|---|
| 250 samples at 0.01 s (10 cycles) | 0.011 | 0.017 | 0.047 | 0.126 | 0.379 |
| 500 samples at 0.01 s (20 cycles) | 0.013 | 0.028 | 0.073 | 0.210 | 0.671 |
| 844 samples at 0.01 s (34 cycles) | 0.023 | 0.046 | 0.128 | 0.513 | 1.332 |
| 2500 samples at 0.001 s (10 cycles) | 0.093 | 0.236 | 0.913 | 2.280 | 8.159 |

The machine is a laptop with a 16-core hybrid processor (22 logical cores). After a few seconds of load its clock drops: a
loop of 1000 repeats at 250 samples on one thread took 1.4 s at first and 2.6 to 3.4 s after that. The rows that run longest
(one to eight threads at 250 samples, four to eight threads at 2500) are therefore uneven, as the ranges in the output of the
script show, and the absolute times of the table are upper bounds. The ratios of the two variants, which alternate within a
run, are the comparison. Per repeat at 250 samples on one thread: 0.03 ms to draw the noise, 1.13 ms for the CEEMD with its
post-processing and noise, and 0.141 ms (NumPy) against 0.077 ms (C) for the Hilbert transform and the selection.

What follows from the numbers:

* At 4 Hz with a window of ten cycles, 1000 repeats take 0.39 s (250 samples) to 0.67 s (500 samples) on 22 threads, 150 times
  less than Python on one core at 250 samples. That is 1.6 to 2.7 cycles of 0.25 s, so an update per cycle with 1000 repeats
  does not fit; 300 repeats take 0.13 to 0.21 s and fit in a cycle, and 100 repeats take 0.05 to 0.07 s.
* An update at every bin of 0.01 s does not fit: 10 repeats take 0.011 s at 250 samples and 0.013 s at 500. At 0.001 s bins
  one update of 100 repeats takes 0.91 s and one of 1000 takes 8.2 s.
* The Hilbert transform and the selection in C shorten 1000 repeats on 22 threads by a factor of 1.3 (250 samples) to 1.8
  (844 samples); on one thread the factor is 1.1 to 1.2, except at 844 samples, where the stage in C is slower than in NumPy
  (1.145 against 0.952 ms per repeat). The stage is a small part of a repeat (0.141 of 1.13 ms at 250 samples), and its share
  grows with the number of threads, as the NumPy version is many small array calls and the C version is one call per batch
  (the mechanism was not measured). At 844 = 4 x 211 samples the FFT is of Bluestein's kind; a transform for the prime factor
  211 itself is not in the core.
* More threads help: at 250 and 844 samples the time still falls from 12 to 22 threads (0.46 to 0.39 s, 1.27 to 1.24 s), and
  at 500 and 2500 samples it is level from 12 threads on. A batch is not cut into blocks of less than 16000 samples, so the
  small batches of the post-processing are not spread over more threads than they pay for.
* Whether 30 to 100 repeats are enough at 4 Hz, as they were for the mean and the spread of the mHz records above, was not measured.

### How many repeats the mean needs

Two windows (ending at samples 4500 and 8800 of the first record) were decomposed 1000 times. The table
compares the mean of the first $`n`$ repeats with the mean of all 1000:

| repeats $`n`$ | window 1: change of the mean (mHz) | window 2: change of the mean (mHz) | window 1: σ at the newest sample (mHz) | window 2: σ at the newest sample (mHz) |
|---|---|---|---|---|
| 1 | 0.169 | 0.334 | 0 | 0 |
| 10 | 0.083 | 0.244 | 0.23 | 0.42 |
| 30 | 0.019 | 0.048 | 0.19 | 0.59 |
| 100 | 0.011 | 0.053 | 0.22 | 0.61 |
| 300 | 0.006 | 0.017 | 0.24 | 0.61 |
| 1000 | 0 | 0 | 0.23 | 0.62 |

(rms over the window of the difference of the means; a single repeat has no spread.) The mean has settled to
about 0.05 mHz by 30 to 100 repeats, and so has the spread. The error of the mean at the newest sample is
+0.96 mHz with one repeat and +1.07 mHz with 1000 in window 1, and -1.64 and -1.62 mHz in window 2: the
extra 900 repeats change it by 0.05 mHz. All 1000 repeats of each window found the QPO in the same IMF (the
fifth, index 4), and none found no IMF in the band. The same holds over the 10 000 repeats of the four
records.

### What the repeats do to the error

rms error (mHz) of the mean frequency at the lags behind the newest sample, window 1125 s, four records,
100 windows each of 100 repeats at most:

| | 0 s | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| CEEMD + post-processing, 1 repeat | 4.26 | 2.99 | 2.26 | 1.25 | 0.90 | 1.57 |
| 10 repeats | 3.40 | 2.69 | 2.14 | 1.10 | 0.67 | 1.56 |
| 30 repeats | 3.31 | 2.67 | 2.15 | 1.14 | 0.64 | 1.47 |
| 100 repeats | 3.24 | 2.65 | 2.19 | 1.16 | 0.61 | 1.47 |
| CEEMD without post-processing, 30 repeats | 3.41 | 2.68 | 2.23 | 1.50 | 1.04 | 1.01 |
| CEEMDAN, one run (Section 4) | 4.71 | 3.52 | 2.45 | 0.85 | 0.60 | 0.61 |

* Repeating helps in the first minute (4.26 to 3.24 mHz at lag 0) and most of it is there at 10 to 30
  repeats. It does not remove the delay: the error is still 3.24 mHz at the newest sample, more than three times the
  0.96 mHz of the constant guess at the scored times.
* A single run of CEEMDAN is better from one cycle on (0.85 against 1.16 mHz at 125 s, 0.61 against 1.47 mHz
  at 500 s) and worse at the newest sample (4.71 against 3.24 mHz). With the harmonic, the repeated CEEMD
  is not more accurate than the CEEMDAN of the tables once a cycle has passed; the next table shows what
  happens without it.
* The post-processing EMD lowers the error at 125 and 250 s (1.14 against 1.50, 0.64 against 1.04 mHz) and
  raises it at 500 s (1.47 against 1.01 mHz). The 500 s value is not explained here.

The records above have the harmonic of Section 2. The same comparison without it (harmonic 0, the other
parameters unchanged), 30 repeats, rms error in mHz:

| | harmonic | lag 0 s | 31 s | 62 s | 125 s | 250 s | 500 s | each record at 125 s |
|---|---|---|---|---|---|---|---|---|
| CEEMD + post-processing, 30 repeats | 0.6 | 3.31 | 2.67 | 2.15 | 1.14 | 0.64 | 1.47 | 1.43, 0.83, 0.62, 1.43 |
| CEEMDAN, one run | 0.6 | 4.71 | 3.52 | 2.45 | 0.85 | 0.60 | 0.61 | 1.11, 0.68, 0.53, 0.98 |
| CEEMD + post-processing, 30 repeats | 0 | 3.84 | 3.42 | 3.55 | 2.41 | 3.05 | 2.16 | 1.60, 1.84, 2.91, 2.95 |
| CEEMDAN, one run | 0 | 5.01 | 3.65 | 2.83 | 2.66 | 2.97 | 1.98 | 2.82, 3.20, 2.37, 2.14 |

With the harmonic CEEMDAN is better at 125 s in all four records. Without it neither is better beyond the
scatter (each wins in two records), and both are at 2 to 3 mHz after a cycle: repeating the CEEMD does not
remove the dependence on the signal that Section 9 lists.

### What the spread says

The standard deviation over the repeats measures only how much the result depends on the draw of the noise.
Whatever the repeats share, the end effect and the mode that was followed, it does not see.

| lag | rms error (mHz) | median σ (mHz) | with the error within 3σ | samples flagged significant | rms error where flagged / not flagged (mHz) |
|---|---|---|---|---|---|
| 0 s | 3.24 | 1.17 | 72% | 96% | 3.21 / 3.84 |
| 31 s | 2.65 | 0.73 | 65% | 81% | 2.51 / 3.18 |
| 62 s | 2.19 | 0.41 | 44% | 88% | 2.15 / 2.41 |
| 125 s | 1.16 | 0.30 | 74% | 87% | 1.04 / 1.79 |
| 250 s | 0.61 | 0.19 | 72% | 92% | 0.58 / 0.93 |
| 500 s | 1.47 | 0.17 | 70% | 92% | 0.90 / 4.20 |

* The error is 2.8 to 8.4 times the median spread, and the error lies within the 3σ band in 44% to 74% of the
  windows, not in 99.7%. The band is a statement about the noise draw, not about the distance to the true
  frequency.
* The significance rule of the papers answers another question: is there an oscillation here. From a lag of
  125 s on, the samples it does not flag are the worse ones (1.79 against 1.04, 0.93 against 0.58, 4.20
  against 0.90 mHz). At the newest 62 s it hardly separates (3.84 against 3.21 mHz at lag 0), and it flags
  81% to 96% of the samples there. The amplitude of the QPO IMF rises at the end of a window (Section 2): the
  mean amplitude at the newest sample is 1.86 times its median in the window (quartiles 1.24 to 2.49, above
  1.5 in 64% of the 100 windows), so the rule does not catch the end effect.

In short, 10³ repeats buy confidence limits for the amplitude and frequency of the IMF that was found; for
the accuracy of the mean, 30 to 100 repeats are as good, and with the harmonic neither beats a single
CEEMDAN run after one cycle (without it neither is better).

## 9. What to take from this

* A sliding-window HHT, as built here, delivers its frequency **about one QPO cycle late**. Within a cycle of
  the newest sample the error is larger than that of a constant guess. After that it is of the order of the
  error of the whole-record decomposition. Most of the first part is the end treatment of
  the phase estimate, which a causal FIR transformer trades for a latency of its own.
* The ensemble methods (CEEMDAN best) are needed once the noise of a bin is comparable to the QPO. The time
  they need, a third of a second, fits in the 1.33 s of a bin. Repeating the CEEMD 1000 times, as the papers
  do for confidence limits, does not: 136 s on one core, and in this reconstruction its mean is not more
  accurate than one CEEMDAN after a cycle (Section 8).
* The IMF that holds the QPO has to be chosen by continuity with the previous window. The most energetic IMF
  of the band does not give a stable answer.
* Bin the events first. The window length (about ten cycles) matters less than the lag.
* The result depends on the signal: with a harmonic the plateau is near 0.6 to 0.9 mHz, without it 2 to
  3 mHz in these records, and the tracker can lock onto the wrong half of a split mode.

Limits of these numbers: the tracker is not the pipeline of the paper. Section 8 adds the CEEMD repeated
1000 times and the post-processing EMD, but not the normalised Hilbert transform, nor the fast CEEMD
algorithm, nor the decomposition of the whole record that the papers do instead of a trailing window; the
number of noise draws per CEEMD and their amplitude are choices made here. The real light
curves have $`\sigma/a\approx2`$ ([HHT on real data](real_mhz_qpo.md), Section 5), the noisiest of the three rows. The
simulation has one noise model (Poisson on a sinusoid and its harmonic), a linear drift, no gaps, no red
noise or low-frequency trend in the light curve (the real record has them, and an EMD absorbs a trend into
its last IMFs), and four records per entry.

## 10. Exercises

1. Guessing the mean frequency of the record gives an rms error of 1.01 mHz over the whole record. Compare it with each method at
   lag 0 and at lag 125 s, and say at which lag each method starts to beat it.
2. How many QPO cycles of delay does each of the three methods need to reach an rms error below 1 mHz at
   $`\sigma/a=1`$?
3. Why does a longer window not shorten the delay?
4. Section 6 compares two selection rules. Give a situation in which the continuity rule is worse than the
   energy rule.
5. A window holds 844 samples at 1.333 s. How many samples would it hold at 1 kHz, and how long would one
   EMD take compared with the interval between two bins of the paper?
6. Change the tracker to read the frequency at lag 125 s instead of lag 0 and say what the user of the
   result gives up.
7. The Hilbert transform alone is 4.37 mHz wrong at the newest sample of a noise-free drifting cosine. Does
   that number show noise, the EMD or the end treatment of the phase estimate, and what does a causal FIR
   transformer change?
8. A bin arrives every 1.333 s and one repeat of the CEEMD takes 0.136 s. How many repeats can one core
   afford per bin? How many cores does 1000 repeats at every bin need? How many repeats can one core afford
   if an update is wanted once per QPO cycle (125 s)?
9. Over the repeats the frequency has a standard deviation of 0.30 mHz at lag 125 s, yet the rms error there
   is 1.16 mHz. Give two reasons why the 3σ band does not contain the true frequency in 99.7% of the
   windows.

## 11. Solutions

**Exercise 1.** At lag 0 the errors are 4.96 (EMD), 4.98 (EEMD) and 4.71 mHz (CEEMDAN), 4.9 to 5.2 times the
0.96 mHz of the constant guess at the times the table scores (0.95 to 0.96 mHz at every lag; 1.01 mHz is
its value over the whole record). Only CEEMDAN gets below it, from a lag of 125 s on (0.85, 0.60 and 0.61 mHz at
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

**Exercise 8.** 1.333 s / 0.136 s = 9.8, so 9 repeats per bin on one core. 1000 repeats cost 136 s, and
136 s / 1.333 s = 102 bins, so about 100 cores (more exactly 102, if the repeats distribute perfectly). With
an update once per 125 s one core affords 125 s / 0.136 s = 919 repeats, close to the 1000 of the papers;
since 30 to 100 repeats give the mean (Section 8), the confidence limits are what the rest pays for.

**Exercise 9.** The spread over the repeats comes only from the draw of the noise. (1) Every repeat shares
the same window, and so the same end effect and the same missing future: the error that is common to all
repeats is not in the spread (at lag 0 the error is 3.24 mHz and the spread 1.17 mHz). (2) Every repeat is a
decomposition of the same data with a mode followed by the same continuity rule, so a bias of the method
(the post-processing, the choice of the IMF) is common to them. The mean converges to the expectation of the
method, not to the true frequency.

## 12. References

* Hsieh, H.-E. & Chou, Y. (2020), *Phase-resolved analyses of mHz quasi-periodic oscillations in 4U
  1636-53 using Hilbert-Huang transform*, ApJ, [arXiv:2008.09321](https://arxiv.org/abs/2008.09321).
  Data description of Section 1.
* Torres, M. E., Colominas, M. A., Schlotthauer, G. & Flandrin, P. (2011), *A complete ensemble empirical mode
  decomposition with adaptive noise*, ICASSP. The CEEMDAN used here.
* Wu, Z. & Huang, N. E. (2009), *Ensemble empirical mode decomposition*, Adv. Adapt. Data Anal. 1, 1.
* Yeh, J.-R., Shieh, J.-S. & Huang, N. E. (2010), *Complementary ensemble empirical mode decomposition: a
  novel noise enhanced data analysis method*, Adv. Adapt. Data Anal. 2, 135. The CEEMD of Section 8.
* Su, Y.-H., Chou, Y., Hu, C.-P. & Yang, T.-C. (2015), *Characterizing intermittency of 4-Hz quasi-periodic
  oscillation in XTE J1550-564 using Hilbert-Huang transform*, ApJ 815, 74,
  [arXiv:1510.09122](https://arxiv.org/abs/1510.09122). The confidence limits of Section 8.
