# EEMD, CEEMD and CEEMDAN: Noise-Assisted EMD

*Companion to [why_emd_gives_frequency.md](why_emd_gives_frequency.md),
[imf.md](imf.md) and [hilbert_spectrum.md](hilbert_spectrum.md).
中文版：[ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md).
All numbers below are printed by [`demo_ensemble.py`](demo_ensemble.py).
Code: `hht.eemd` (also CEEMD via `complementary=True`) and `hht.ceemdan`.*

---

## 1. The problem: mode mixing

Plain EMD assigns to each IMF "the fastest oscillation that still has enough
extrema to define envelopes". When a fast oscillation is **intermittent**, that
rule breaks: where the fast wave is absent, the sifting process grabs the slow
wave instead, so one IMF contains pieces of two different physical components,
and the slow component is spread over several IMFs. This is **mode mixing**.

Test signal (E1): a 0.5 Hz tone of amplitude 1.5 plus a 12 Hz burst of
amplitude 0.5 that exists only for $`8<t<12`$ s (20 s at 100 Hz).

![mode mixing](figures/ensemble_mode_mixing.png)

*Top: the signal. Below: IMF1 of each method (coloured) against the true burst (grey).*

| method | corr(IMF1, burst) | best corr with the slow tone | reconstruction rms error | time (s) |
|---|---|---|---|---|
| EMD | **0.147** | **0.668** | 2e-16 | 0.0 |
| EEMD (100 draws) | 0.942 | 0.997 | 2.2e-2 | 1.2 |
| CEEMD (50 pairs) | 0.981 | 0.998 | 3e-16 | 1.4 |
| CEEMDAN (100 draws) | 0.956 | 0.995 | 1e-16 | 2.4 |

EMD's IMF1 has almost no correlation with the burst and no IMF correlates with
the slow tone above 0.67. All three noise-assisted methods recover both
components with correlation above 0.94. The remaining sections explain why, and
what each method costs.

---

## 2. The idea: noise as a reference scale

Add white noise $`w`$ of small amplitude to the data. The noisy signal has
extrema at *every* scale (the noise guarantees them), so the sifting process is
no longer starved of extrema in the gaps of an intermittent wave; the noise
supplies a uniform, known set of time scales, and the signal's components are
projected onto the nearest of them. One draw is a random, noisy answer. The
**average over many independent draws** cancels the noise while the signal's
share of each IMF survives.

This relies on a property of EMD that is worth seeing directly. For white noise,
EMD acts like a filter bank in which each IMF has roughly half the frequency of
the previous one (Wu & Huang 2004; Flandrin et al. 2004). Measured on 4096
samples of white noise (E6), using the zero-crossing rate of each IMF in
cycles per sample:

| IMF | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| EMD rate | 0.3402 | 0.1398 | 0.0596 | 0.0256 | 0.0109 | 0.0046 | 0.0018 | 0.0007 |
| ratio to previous | | 2.43 | 2.35 | 2.32 | 2.36 | 2.34 | 2.53 | 2.50 |
| EEMD rate (20 draws) | 0.3280 | 0.1317 | 0.0562 | 0.0219 | 0.0106 | 0.0044 | 0.0015 | 0.0006 |
| ratio to previous | | 2.49 | 2.35 | 2.57 | 2.06 | 2.42 | 3.00 | 2.40 |

The ratios are between about 2 and 3 (2.32-2.53 for EMD, 2.06-3.00 for EEMD; zero-crossing rate is only a rough
frequency measure, and the last values are based on few cycles), not exactly 2,
but the geometric "one octave-ish per IMF" structure is clear and the same for
EMD and EEMD. Added noise therefore places a predictable ladder of scales under
the signal.

---

## 3. EEMD

**Algorithm** (Wu & Huang 2009). For $`i=1,\dots,n`$: draw white noise $`w_i`$
with standard deviation $`\epsilon\,\mathrm{std}(x)`$, decompose $`x+w_i`$ with
EMD, and **average the $`k`$-th IMF over the draws**:

```math
\bar c_k(t)=\frac1n\sum_{i=1}^{n}c_k^{(i)}(t),\qquad c_k^{(i)}=k\text{-th IMF of }x+w_i .
```

**What does not add up.** Every trial satisfies
$`x+w_i=\sum_k c_k^{(i)}+r^{(i)}`$ exactly. Averaging over $`i`$:

```math
x+\bar w=\sum_k\bar c_k+\bar r\quad\Longrightarrow\quad
x-\Bigl(\sum_k\bar c_k+\bar r\Bigr)=-\bar w ,
```

where $`\bar w`$ is the average of $`n`$ independent noise draws, with standard
deviation $`\epsilon\,\mathrm{std}(x)/\sqrt n`$. So **EEMD does not reconstruct the
signal exactly; it reconstructs it up to the averaged noise.** Measured with
$`\epsilon=0.2`$ (E2, rms of the reconstruction error):

| draws $`n`$ | EEMD | predicted $`\epsilon\,\mathrm{std}(x)/\sqrt n`$ | CEEMD (n/2 pairs) | CEEMDAN |
|---|---|---|---|---|
| 10 | 6.81e-2 | 6.78e-2 | 1.45e-16 | 1.07e-16 |
| 40 | 3.47e-2 | 3.39e-2 | 1.99e-16 | 1.05e-16 |
| 160 | 1.70e-2 | 1.69e-2 | 3.40e-16 | 1.02e-16 |

The EEMD column follows the $`1/\sqrt n`$ prediction; the other two methods are
at rounding level. In `hht`, `eemd(...)` returns `residue` as the average of the
trials' residues, so `imfs.sum(0) + residue` differs from `x` by exactly this
$`-\bar w`$.

```python
from hht import eemd
res = eemd(x, t, n_ensemble=100, noise_std=0.2, seed=0)   # EnsembleResult
res.imfs        # (n_imfs, N)    averaged IMFs, fastest first
res.imfs_std    # (n_imfs, N)    spread over trials (how stable each mode is)
res.residue     # (N,)           averaged residue
```

Trials can produce different numbers of IMFs; `eemd` keeps at most `max_imfs`
rows (default $`\lfloor\log_2N\rfloor-1`$) and pads shorter decompositions with
zeros, so the average is always over all trials. Rows that no trial produced
are left out, so with `noise_std=0` the result is that of `emd`.

---

## 4. CEEMD (complementary EEMD)

**Idea** (Yeh, Shieh & Huang 2010). Use each noise draw **twice, as $`+w_i`$ and
$`-w_i`$**, and average the decompositions of both. Because
$`(x+w_i)+(x-w_i)=2x`$, the sum over IMFs and residues of the pair is exactly
$`2x`$, so the noise cancels **in the reconstruction** exactly instead of only
on average:

```math
\frac12\Bigl[\bigl(x+w_i\bigr)+\bigl(x-w_i\bigr)\Bigr]=x
\ \Longrightarrow\
\sum_k\bar c_k+\bar r=x\ \text{(to rounding)} .
```

This is the "CEEMD" column above: reconstruction error $`10^{-16}`$ instead of
$`10^{-2}`$. Two caveats:

* It is **not** the case that the IMFs of $`x-w_i`$ are the negatives of those
  of $`x+w_i`$ (EMD is nonlinear), so the cancellation is for the *sum*, not
  mode by mode. Noise inside each individual IMF still decays like $`1/\sqrt n`$.
* Every pair costs two decompositions. At equal cost (100 decompositions) CEEMD
  scored 0.981 against EEMD's 0.942 in E1; that comparison uses one signal and
  one seed, so treat it as consistent with, not proof of, "CEEMD is a bit
  better".

In `hht` this is `eemd(..., complementary=True)`; `n_ensemble` then counts noise
draws, and $`2n`$ decompositions are averaged (`result.n_trials` reports this).

---

## 5. CEEMDAN

**Idea** (Torres et al. 2011; improved by Colominas et al. 2014). Instead of
averaging *finished* decompositions, average **at every stage**, so that the
modes are extracted one at a time from a residue that already is an ensemble
average. With $`M(y)=y-(\text{first IMF of }y)`$ the local mean of $`y`$,
$`E_k(w)`$ the $`k`$-th EMD mode of the noise $`w`$, and $`\langle\cdot\rangle`$
the average over draws:

```math
\begin{aligned}
r_1&=\bigl\langle M\bigl(x+\beta_0\,E_1(w_i)\bigr)\bigr\rangle, & d_1&=x-r_1,\\
r_k&=\bigl\langle M\bigl(r_{k-1}+\beta_{k-1}\,E_k(w_i)\bigr)\bigr\rangle, & d_k&=r_{k-1}-r_k .
\end{aligned}
```

Properties that follow directly from the construction:

* **Exact reconstruction:** $`\sum_k d_k+r_K=x`$ telescopes, regardless of the noise.
* **Same number of modes for every draw:** each mode is produced from the
  average of $`n`$ sifts, so the mode count is a property of the data, not of one
  noise realisation. EEMD has to pad trials with different counts. (E1: 8 modes
  for CEEMDAN; the 9 reported for EEMD/CEEMD is just the cap.)
* **The noise injected at stage $`k`$ is a mode of the noise** ($`E_k(w_i)`$),
  not raw white noise. From the second stage on this is already in the 2011
  original of Torres et al. What the "improved" 2014 version changes is
  (a) averaging the **local means** $`M(\cdot)`$ instead of averaging first IMFs,
  which removes the residual noise left in the modes and avoids spurious modes,
  and (b) using $`\beta_0E_1(w_i)`$ instead of raw white noise at the first
  stage as well.
* **The noise level adapts to the residue:** the code sets
  $`\beta_{k-1}=\epsilon\,\mathrm{std}(r_{k-1})/\mathrm{std}(E_k(w_i))`$ per draw
  and per stage, so the injected noise always has standard deviation
  $`\epsilon\,\mathrm{std}(r_{k-1})`$. The small high-frequency stages are therefore not
  swamped by noise scaled to the whole signal. This differs from Colominas et
  al., who divide only the first stage by the noise-mode spread,
  $`\beta_0=\epsilon_0\,\mathrm{std}(x)/\mathrm{std}(E_1(w))`$, and use
  $`\beta_k=\epsilon_0\,\mathrm{std}(r_k)`$ for $`k\ge 1`$; there the injected
  noise at later stages also shrinks with $`\mathrm{std}(E_{k+1}(w))`$, which
  decreases as $`k`$ grows.

Cost: $`n`$ full EMDs of noise up front, then $`n`$ sifts per mode. About twice
EEMD's time in E1 (2.4 s against 1.2 s) for the same $`n`$.

```python
from hht import ceemdan
res = ceemdan(x, t, n_ensemble=100, noise_std=0.2, seed=0)   # res.imfs_std is None
```

---

## 6. How much noise, how many draws? (experiments)

### 6.1 Noise amplitude (E3; $`n=60`$)

| noise $`\epsilon`$ | EEMD slow | EEMD burst | EEMD recon err | CEEMDAN slow | CEEMDAN burst |
|---|---|---|---|---|---|
| 0.00 | 0.668 | 0.147 | 4e-15 | 0.668 | 0.147 |
| 0.05 | 0.809 | 0.998 | 6.9e-3 | 0.997 | 0.998 |
| 0.10 | 0.987 | 0.993 | 1.4e-2 | 0.970 | 0.993 |
| 0.20 | 0.995 | 0.916 | 2.8e-2 | 0.989 | 0.940 |
| 0.40 | 0.965 | 0.572 | 5.5e-2 | 0.991 | 0.879 |
| 1.00 | 0.985 | 0.251 | 1.4e-1 | 0.944 | 0.675 |

($`\epsilon=0`$ is plain EMD.) A very small amount of noise already cures this
mixing; **too much noise hurts the fast component** (the burst is only 0.5 in
amplitude and is drowned as noise grows), most severely for EEMD, whose noise is
scaled to the whole signal. CEEMDAN degrades more slowly because its noise
follows the residue. The reconstruction error of EEMD grows linearly in
$`\epsilon`$. A sensible range here is 0.05–0.2, and the best value is
signal-dependent: look at the result at two or three values rather than trusting
the default.

### 6.2 Number of draws (E4; corr(IMF1, burst), mean ± std over 6 seeds)

| $`n`$ | EEMD | CEEMDAN |
|---|---|---|
| 5 | 0.567 ± 0.032 | 0.710 ± 0.022 |
| 20 | 0.803 ± 0.012 | 0.880 ± 0.014 |
| 80 | 0.932 ± 0.006 | 0.951 ± 0.003 |

Quality improves steadily with $`n`$ and the seed-to-seed scatter shrinks. At a
few draws you are mostly looking at noise. **Rule of thumb:** use $`n\ge100`$ for
anything you intend to publish, and check that the result does not change when
you change `seed`.

---

## 7. What noise-assisted EMD does not fix

**Close tones are still not resolved** (E5). Two equal tones at 8 and 6 Hz
(frequency ratio 0.75, beyond the $`\approx0.67`$ separability limit of
Rilling & Flandrin 2008) give:

| method | IMFs | best corr with 8 Hz | best corr with 6 Hz |
|---|---|---|---|
| EMD | 7 | 0.712 | 0.698 |
| EEMD | 10 | 0.699 | 0.681 |
| CEEMD | 10 | 0.700 | 0.678 |
| CEEMDAN | 8 | 0.703 | 0.690 |

No method separates them: the noise helps with intermittency and with scale
placement, not with two components that are too close in frequency to be
distinguished by their extrema.

**Noise in the data is not removed either.** For a 5 Hz tone plus white noise,
the weight of the Hilbert marginal spectrum (all IMFs, `trim=300`) within
5 ± 0.5 Hz / 5 ± 2 Hz is (E7):

| data noise $`\sigma`$ | EMD | EEMD | CEEMDAN |
|---|---|---|---|
| 0.2 | 0.35 / 0.87 | 0.50 / 0.96 | 0.54 / 0.95 |
| 0.5 | 0.37 / 0.75 | 0.51 / 0.80 | 0.58 / 0.82 |
| 1.0 | 0.26 / 0.55 | 0.32 / 0.57 | 0.33 / 0.60 |

Ensembles help (0.35 → 0.50–0.54 at $`\sigma=0.2`$) but the spectrum is still far
from clean; once the data noise is comparable to the tone the methods are barely
better than EMD. The earlier warning of [hilbert_spectrum.md](hilbert_spectrum.md)
stands: always compare against noise-only surrogates.

---

## 8. Post-processing: making the averages IMFs again

**Why an average is not an IMF.** Every trial's $`k`$-th IMF is an IMF, but the
noise moves a given time scale between neighbouring rows from trial to trial,
and the extrema of different trials sit at different times. The average of such
rows carries small riding waves: maxima below zero, minima above zero, and more
extrema than zero crossings. A CEEMDAN mode is a difference of two averaged
residues and has the same problem. The Hilbert transform assumes IMFs, so a row
that is not one gives a poor instantaneous frequency.

**The post-processing EMD.** Hsieh & Chou (2020, section 3) and Su et al.
(2015, section 3.3) follow CEEMD with a post-processing EMD. The scheme below is
how [`hht.postprocess`](api.md#following-an-imf-over-repeats) reads their description; it is a step of its own,
not part of `hht.eemd` or `hht.ceemdan`. Given the rows
$`c_1,\dots,c_K`$, fastest first, and $`s_0=0`$:

```math
y_k=c_k+s_{k-1},\qquad \hat c_k=\text{first IMF of }y_k,\qquad s_k=y_k-\hat c_k,
\qquad k=1,\dots,K,
```

and $`s_K`$ is returned as one more row, $`\hat c_{K+1}`$. Each row keeps only
the fastest IMF of itself plus what the faster rows left over, and everything
slower is carried down. A row that held a leak of a faster mode therefore keeps
the leak, its own mode moves into the next row, and the output has $`K+1`$ rows.
The rows still add up to the input exactly (exercise 6):

```math
\sum_{k=1}^{K+1}\hat c_k=\sum_{k=1}^{K}c_k .
```

**Measured on E1** (E8; 100 decompositions, seed 1, the runs of section 1).
"Gap" is $`\lvert\#\text{extrema}-\#\text{zero crossings}\rvert`$, which is at
most 1 for an IMF, and "wrong sign" counts maxima at or below zero plus minima
at or above zero, which is 0 for an IMF. Both are summed over all rows:

| method | rows | gap | wrong sign | rms(sum after − sum before) |
|---|---|---|---|---|
| EEMD | 7 → 8 | 314 → 34 | 158 → 16 | 1.5e-16 |
| CEEMD | 7 → 8 | 367 → 60 | 183 → 29 | 1.6e-16 |
| CEEMDAN | 8 → 9 | 528 → 81 | 263 → 39 | 1.3e-16 |

Row by row for EEMD:

| row | gap before → after | corr with burst before → after | corr with slow tone before → after |
|---|---|---|---|
| 1 | 161 → 16 | 0.942 → 0.938 | −0.004 → −0.005 |
| 2 | 94 → 3 | 0.989 → 0.989 | 0.003 → 0.000 |
| 3 | 55 → 11 | 0.008 → 0.022 | 0.190 → 0.020 |
| 4 | 0 → 0 | −0.002 → −0.002 | 0.997 → 0.995 |
| 5 | 0 → 1 | −0.002 → −0.002 | 0.866 → 0.840 |
| 8 | (new) → 2 | (new) → −0.000 | (new) → 0.001 |

Four observations:

* The IMF condition is met far more often, but not everywhere: the gap falls by
  a factor of 6 to 9 and does not reach zero. Each $`\hat c_k`$ comes from
  `emd`, whose sifting stops at the SD threshold, so the IMF it returns is
  itself only close to an IMF (exercise 7).
* The sum is kept to rounding, so the reconstruction properties of
  sections 3–5 survive post-processing.
* The large rows hardly change: the burst rows and the main slow-tone row move
  by at most 0.004 in correlation. Post-processing does **not** cure mode
  mixing; that is the job of the noise.
* The small rows do change. In EEMD row 3 loses its slow-tone leak
  (0.190 → 0.020). In CEEMDAN row 3's correlation with the burst rises from
  0.194 to 0.305 and row 6's with the slow tone falls from 0.615 to 0.193. A
  last row appears (rms 0.009 for EEMD). Small rows are rearranged, not
  cleaned, so read them with care after post-processing as well as before.

Use post-processing when each row goes on to a Hilbert transform, as in the
repeated CEEMD of [realtime_hht.md](realtime_hht.md), section 8. Run it once and
report that it was run (exercise 7 shows why a second pass changes the result).

```python
from hht import postprocess
res = eemd(x, t, n_ensemble=100, seed=1)
rows = postprocess(res.imfs, t)           # (n_imfs + 1, N); rows.sum(0) == res.imfs.sum(0)
```

---

## 9. Practical notes and pitfalls

1. **Averaged IMFs are not guaranteed to be IMFs.** An average of IMFs
   need not satisfy the extrema/zero-crossing condition, and a CEEMDAN mode is a
   difference of averaged residues. Section 8 measures this and the
   post-processing EMD that reduces it. Run `hilbert_spectrum` and watch
   `dropped` (section 8.1 of [hilbert_spectrum.md](hilbert_spectrum.md)) before
   trusting instantaneous frequencies.
2. **Report the settings.** `n_ensemble`, `noise_std`, `seed`, which method, and
   `max_imfs`. Unlike EMD, the result is random.
3. **`noise_std` is relative.** For EEMD/CEEMD it is a fraction of
   $`\mathrm{std}(x)`$; a signal with a large trend or one dominant component makes
   the absolute noise large compared with the small components. Remove the trend
   first, or use CEEMDAN, whose noise follows the residue.
4. **The added noise is Gaussian and white.** Count data (Poisson) has a
   different noise model; adding Gaussian noise to a light curve is a numerical
   device, not a description of the photon statistics.
5. **Speed.** The spline step is a pure-Python loop (see the README's
   limitations). The tutorial examples (2000 samples, 100 draws) take 1–3 s; a
   $`10^5`$-sample record with hundreds of draws will take far longer.
6. **Significance tests are not implemented.** Wu & Huang (2004) propose
   comparing IMF energies against the distribution expected for noise; that test
   is not in this package.
7. **Options of the inner EMD.** Every noisy copy is decomposed by `emd()`, and
   `eemd` and `ceemdan` forward the extra options of `emd()` (`stopping`,
   `theta1`, `theta2`, `alpha`, `boundary`, `interpolation`) through
   `emd_options`, for example
   `eemd(x, t, seed=0, emd_options={"stopping": "rilling"})`. The sifting
   threshold and cap keep their own arguments, `sd_threshold` and `max_sifts`.
   Unknown keys are rejected. See [emd_algorithms.md](emd_algorithms.md) for what
   the options do, and report them with the other settings.

---

## 10. Exercises

1. Reproduce the $`1/\sqrt n`$ law of section 3 for a signal of your own and check
   that $`\epsilon`$ enters linearly.
2. In E1, vary the burst amplitude from 0.5 down to 0.1 while keeping
   $`\epsilon=0.2`$. At what amplitude does the burst stop being recovered by
   EEMD? By CEEMDAN?
3. Explain why $`(x+w)+(x-w)=2x`$ gives exact reconstruction but does **not** make
   the IMFs of $`x-w`$ equal to minus those of $`x+w`$.
4. Show from the CEEMDAN recursion that $`\sum_{k\le K}d_k=x-r_K`$.
5. Run `ceemdan` with `n_ensemble=1`. What do you get, and how does it differ
   from `emd` with the same noise added?
6. Show that the post-processing of section 8 keeps the sum of the rows,
   whatever EMD returns for each $`y_k`$. Check it on rows that are not IMFs at
   all, such as white noise.
7. Post-process a 1 Hz tone, and post-process the post-processed EEMD of E8 a
   second time. Is post-processing idempotent? Why or why not?

---

## 11. Solutions

All numbers in this section come from short scripts run with the same `hht`
code and the E1 signal of section 1 ($`\mathrm{std}(x)=1.072`$, 20 s at 100 Hz).

### Exercise 1

**Derivation.** Section 3 gives $`x-\bigl(\sum_k\bar c_k+\bar r\bigr)=-\bar w`$
with $`\bar w=\frac1n\sum_i w_i`$. The $`w_i`$ are independent, zero-mean, with
standard deviation $`\sigma=\epsilon\,\mathrm{std}(x)`$, so
$`\mathrm{Var}(\bar w)=\sigma^2/n`$ and

```math
\mathrm{rms}\Bigl(x-\sum_k\bar c_k-\bar r\Bigr)\approx\frac{\epsilon\,\mathrm{std}(x)}{\sqrt n}.
```

This is proportional to $`\epsilon`$ and to $`n^{-1/2}`$.

```python
import numpy as np
from hht import eemd
rms = lambda e: np.sqrt(np.mean(e**2))
for n in (10, 40, 160):
    err = [rms(x - (r := eemd(x, t, n_ensemble=n, seed=s)).imfs.sum(0) - r.residue)
           for s in range(5)]
    print(n, np.mean(err), 0.2 * np.std(x) / np.sqrt(n))
```

Mean over 5 seeds, $`\epsilon=0.2`$:

| $`n`$ | measured | $`\epsilon\,\mathrm{std}(x)/\sqrt n`$ |
|---|---|---|
| 10 | 6.74e-2 | 6.78e-2 |
| 40 | 3.43e-2 | 3.39e-2 |
| 160 | 1.72e-2 | 1.69e-2 |

Quadrupling $`n`$ halves the error. At $`n=40`$, varying $`\epsilon`$:

| $`\epsilon`$ | 0.05 | 0.1 | 0.2 | 0.4 |
|---|---|---|---|---|
| measured | 8.56e-3 | 1.71e-2 | 3.43e-2 | 6.85e-2 |
| predicted | 8.47e-3 | 1.69e-2 | 3.39e-2 | 6.78e-2 |
| measured / $`\epsilon`$ | 0.171 | 0.171 | 0.171 | 0.171 |

The ratio error/$`\epsilon`$ is constant, so $`\epsilon`$ enters linearly. In
fact the relation is an identity, not only a statistical law: regenerating the
same noise sequence (each $`w_i`$ is `eps * np.std(x) * rng.standard_normal(N)`
with `rng = np.random.default_rng(0)`), $`x-\sum_k\bar c_k-\bar r+\bar w`$ is
zero to $`8\times10^{-16}`$.

### Exercise 2

**Interpretation.** "Recovered" means corr(IMF1, burst) above 0.8; the burst
amplitude $`a`$ is the only thing changed, $`\epsilon=0.2`$, $`n=100`$, and the
values are means over seeds 0, 1, 2 (the spread between seeds is at most 0.02).

```python
for a in (0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1):
    burst = np.where((t > 8) & (t < 12), a * np.cos(2 * np.pi * 12 * t), 0.0)
    x = low + burst
    print(a, corr(eemd(x, t, n_ensemble=100, seed=0).imfs[0], burst),
             corr(ceemdan(x, t, n_ensemble=100, seed=0).imfs[0], burst))
```

| burst amplitude | EMD | EEMD | CEEMDAN |
|---|---|---|---|
| 0.5 | 0.147 | 0.941 | 0.958 |
| 0.4 | 0.123 | 0.876 | 0.941 |
| 0.3 | 0.091 | 0.728 | 0.918 |
| 0.25 | 0.078 | 0.623 | 0.892 |
| 0.2 | 0.063 | 0.529 | 0.857 |
| 0.15 | 0.047 | 0.420 | 0.803 |
| 0.1 | 0.032 | 0.293 | 0.698 |

EEMD falls below 0.8 between amplitude 0.4 and 0.3 (about 0.35); CEEMDAN stays
above 0.8 down to amplitude 0.15 and falls below it at 0.1. The reason is the
noise level: the added noise has standard deviation
$`0.2\times1.072\approx0.21`$, set by the dominant slow tone, which is comparable
to the burst amplitude once $`a`$ is below about 0.3. EEMD injects raw white
noise of that size at every scale. CEEMDAN injects, at the first stage, a
rescaled first noise mode of the same standard deviation and from the second
stage on scales the noise to the (smaller) residue; this is consistent with, but
was not isolated as, the reason why it holds out to smaller amplitudes. The threshold depends on the 0.8 criterion, on $`\epsilon`$
and on the signal; a smaller $`\epsilon`$ moves it to smaller amplitudes
(section 6.1).

### Exercise 3

**Why the sum is exact.** For each decomposition, $`y=\sum_kc_k+r`$ exactly.
Applying this to $`y=x+w`$ and $`y=x-w`$ and adding,

```math
\Bigl(\sum_kc_k^{+}+r^{+}\Bigr)+\Bigl(\sum_kc_k^{-}+r^{-}\Bigr)=(x+w)+(x-w)=2x ,
```

so $`w`$ cancels in the total, whatever the IMFs are. Numerically, the left side
differs from $`2x`$ by $`2.5\times10^{-16}`$ rms.

**Why the IMFs are not negatives.** Suppose $`c_k^{-}=-c_k^{+}`$ for all $`k`$ and
$`r^{-}=-r^{+}`$. Summing the decomposition of $`x-w`$ gives
$`x-w=\sum_kc_k^-+r^-=-\bigl(\sum_kc_k^++r^+\bigr)=-(x+w)`$, hence $`x=0`$. So for any
nonzero $`x`$ the IMFs of $`x-w`$ cannot all be the negatives of those of
$`x+w`$.

What EMD does satisfy is odd symmetry: the extrema swap roles under
$`y\to-y`$, the envelopes swap, and every IMF changes sign, so the IMFs of
$`-(x+w)`$ are exactly the negatives of those of $`x+w`$ (checked: difference
0.0). But $`x-w=-(-x+w)`$, not $`-(x+w)`$: negating the noise is not negating
the signal, and EMD is not additive, so $`\mathrm{EMD}(x-w)`$ is not related to
$`\mathrm{EMD}(x+w)`$ by any simple rule.

Numerical example (one draw, $`\epsilon=0.2`$): $`x+w`$ gives 7 IMFs and
$`x-w`$ gives 6. Writing $`c^{\pm}_k`$ for the $`k`$-th IMF of $`x\pm w`$,
the ratio $`\mathrm{rms}(c_k^-+c_k^+)/\mathrm{rms}(c_k^+)`$ would be 0 if
they were negatives; measured for $`k=1,\dots,5`$: 0.94, 1.54, 0.86, 3.83, 1.55.
Cancellation therefore holds for the sum only, as the second caveat of
section 4 states.

### Exercise 4

**Proof.** Put $`r_0=x`$. By definition $`d_k=r_{k-1}-r_k`$ for every
$`k\ge1`$ (for $`k=1`$ this is $`d_1=x-r_1`$). Then

```math
\sum_{k=1}^{K}d_k=\sum_{k=1}^{K}\bigl(r_{k-1}-r_k\bigr)
=r_0-r_K=x-r_K ,
```

because every intermediate $`r_k`$ appears once with each sign. The argument uses
only the definition of $`d_k`$, not how $`r_k`$ is computed, so it holds for
every noise draw and every $`n`$. Setting $`K`$ to the last stage gives
$`\sum_kd_k+r_K=x`$.

Numerical check (`n_ensemble=20`, `seed=5`): the full run has 7 modes with
$`x-\sum_kd_k-r_K`$ of $`9\times10^{-17}`$ rms. Running with `max_imfs=K` gives
the same first $`K`$ modes as the full run (difference 0.0) and
$`x-\sum_{k\le K}d_k-r_K`$ of order $`10^{-18}`$ for $`K=1,2,3`$, so the
returned residue after $`K`$ modes is $`r_K`$.

### Exercise 5

With one draw the average over $`i`$ disappears. In the code, the noise injected
at stage 1 is the first EMD mode $`E_1(w)`$ of a white-noise draw, rescaled to
standard deviation $`\epsilon\,\mathrm{std}(x)`$ (the recursion of
section 5 with $`k=1`$). Call that rescaled noise $`v`$ and $`h_1`$ the first IMF of
$`x+v`$. Then $`r_1=M(x+v)=x+v-h_1`$ and

```math
d_1=x-r_1=h_1-v .
```

So the first mode is the first IMF of the noisy signal **with the injected noise
subtracted back out**. Checked numerically (`seed=2`): `ceemdan(x, t, n_ensemble=1, seed=2).imfs[0]`
equals `emd(x + v).imfs[0] - v` to $`7\times10^{-17}`$ rms, while `emd(x + v).imfs[0]`
itself differs from `d_1` by $`v`$ (rms 0.214). Later stages work the same way
with fresh noise modes $`E_k`$ added to the residue and subtracted again.

What you get, compared with `emd(x + v)` on the same signal:

| | `ceemdan`, `n_ensemble=1` | `emd(x + v)` |
|---|---|---|
| number of IMFs | 8 | 5 |
| reconstruction rms error | 1.2e-16 | 1.3e-16 |
| rms of IMF1 | 0.110 | 0.232 |
| corr(IMF1, burst) | 0.479 | 0.239 |
| best corr with slow tone | 0.590 | 0.836 |

For reference, `emd(x)` gives 0.147 and 0.668 and `ceemdan` with `n_ensemble=100`
gives 0.961 and 0.993. Both decompositions are exact and both are one random
sample, so the single-draw numbers fluctuate with the seed (the slow-tone
correlation of the `n_ensemble=1` run is lower than that of the plain `emd` run
here, but this is one seed and no conclusion should be drawn from the
ordering). The structural difference is the one derived above: `ceemdan` does
not leave the injected noise in the modes, `emd(x + v)` does, and the mode
counts differ (8 against 5). The statistical benefit of CEEMDAN comes only when
$`n`$ is large enough for the averages to converge (section 6.2).

### Exercise 6

**Proof.** By definition $`s_k=y_k-\hat c_k`$, so $`\hat c_k+s_k=y_k=c_k+s_{k-1}`$
for every $`k`$. Summing over $`k=1,\dots,K`$,

```math
\sum_{k=1}^{K}\hat c_k+\sum_{k=1}^{K}s_k=\sum_{k=1}^{K}c_k+\sum_{k=0}^{K-1}s_k
\quad\Longrightarrow\quad
\sum_{k=1}^{K}\hat c_k+s_K=\sum_{k=1}^{K}c_k+s_0 .
```

With $`s_0=0`$ and $`\hat c_{K+1}=s_K`$ this is $`\sum_{k=1}^{K+1}\hat c_k=\sum_kc_k`$.
The argument uses only the definition of $`s_k`$, not what $`\hat c_k`$ is: the
sum is kept even if EMD returned a poor IMF, or none ($`\hat c_k=0`$, which
`postprocess` uses when $`y_k`$ has no IMF).

**Check.** On the EEMD of E8 (7 rows → 8) the sums differ by
$`1.5\times10^{-16}`$ rms. On 4 rows of white noise (seed 6), which are not IMFs,
the output has 5 rows and the sums differ by $`2.6\times10^{-16}`$ rms.

### Exercise 7

**A tone.** A 1 Hz cosine is an exact IMF, and `emd` returns it unchanged as
its only IMF. Post-processing gives two rows: the tone itself (difference 0.0)
and an empty last row (rms 0.0). An exact IMF is a fixed point.

**The EEMD of E8, twice.** The first pass turns 7 rows into 8, the second into
11. The second pass changes every non-empty row:

| row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| rms after the first pass | 0.064 | 0.099 | 0.009 | 0.914 | 0.181 | 0.008 | 0.014 | 0.009 |
| rms(second − first) | 0.0041 | 0.0035 | 0.0031 | 0.0116 | 0.0077 | 0.0059 | 0.0075 | 0.0089 |

and adds a 9th row of rms $`4.2\times10^{-3}`$. So post-processing is **not**
idempotent. The reason is the stopping rule: $`\hat c_1`$ is the first IMF that
`emd` returned, and its sifting stopped once the SD criterion was met, not when
the mean envelope was exactly zero. Running `emd` on row 1 of the first pass
sifts further and returns 8 IMFs; the first differs from row 1 by 0.0041 rms,
exactly the change in the table. Every pass also appends one row. Run the
post-processing once, and state it with the other settings (section 9, note 2).

---

## 12. References

* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* J.-R. Yeh, J.-S. Shieh, N. E. Huang, "Complementary ensemble empirical mode decomposition: a novel noise enhanced data analysis method," *Adv. Adapt. Data Anal.* **2**(2), 135–156 (2010). doi:10.1142/S1793536910000422
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
* M. A. Colominas, G. Schlotthauer, M. E. Torres, "Improved complete ensemble EMD: a suitable tool for biomedical signal processing," *Biomed. Signal Process. Control* **14**, 19–29 (2014). doi:10.1016/j.bspc.2014.06.009
* Z. Wu, N. E. Huang, "A study of the characteristics of white noise using the empirical mode decomposition method," *Proc. R. Soc. Lond. A* **460**, 1597–1611 (2004). doi:10.1098/rspa.2003.1221
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008). doi:10.1109/TSP.2007.906771
* H.-E. Hsieh, Y. Chou, "Phase-resolved analyses of mHz quasi-periodic oscillations in 4U 1636-53 using Hilbert-Huang transform," *ApJ* (2020). [arXiv:2008.09321](https://arxiv.org/abs/2008.09321)
* Y.-H. Su, Y. Chou, C.-P. Hu, T.-C. Yang, "Characterizing intermittency of 4-Hz quasi-periodic oscillation in XTE J1550-564 using Hilbert-Huang transform," *ApJ* **815**, 74 (2015). [arXiv:1510.09122](https://arxiv.org/abs/1510.09122)
