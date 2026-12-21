# EMD in Practice: Sifting Details, Stopping Criteria and Boundary Handling

*Companion to [why_emd_gives_frequency.md](why_emd_gives_frequency.md),
[imf.md](imf.md) and [ensemble_emd.md](ensemble_emd.md).
中文版：[emd_algorithms.zh-TW.md](emd_algorithms.zh-TW.md).
All numbers below are printed by [`demo_emd_algorithms.py`](demo_emd_algorithms.py).*

---

## 1. Why you should care

"EMD" is defined by an algorithm, not by a formula, so two programs that both
call themselves EMD can return different IMFs from the same data. Every difference
comes from a handful of implementation choices: how extrema are found, how the
envelopes are interpolated, what happens at the two ends of the record, when
sifting stops, and when the whole decomposition stops. This tutorial walks through
those choices as they are discussed in

> G. Rilling, P. Flandrin, P. Gonçalvès, "On empirical mode decomposition and its
> algorithms," NSIP-03, Grado, Italy (2003),

a short workshop paper that discusses the practical side of EMD, and then connects each choice to the NumPy-only `emd()` of this repository,
which accepts three optional arguments (`stopping`, `boundary`, `interpolation`)
so that the alternatives can be compared on the same data.

**Scope.** The paper describes its algorithms in words and refers to MATLAB
scripts of the authors. Those scripts are not used here; the paper's algorithms
are described as the paper states them, and every experiment runs this repository's
code. Where the paper gives a number (the thresholds of its stopping criterion) it
is quoted, and where it is silent (for example how many extrema are mirrored) the
text says so.

**Conventions.** $`x(t)`$ is the signal, $`h`$ the iterate being sifted,
$`e_{\max}`$, $`e_{\min}`$ the upper and lower envelopes, $`m=\tfrac12(e_{\max}+e_{\min})`$
the local mean, and $`a=\tfrac12(e_{\max}-e_{\min})`$ the local amplitude. Two test
signals are used throughout ($`f_s=100`$ Hz, 10 s, 1000 samples):

* $`X_3`$: an 8 Hz tone of amplitude 1, plus a 1.3 Hz tone of amplitude 1.5, plus a
  slow trend $`0.01\,t`$. It is easy: the scales are well separated.
* $`H`$: a linear chirp sweeping 5 to 15 Hz, plus a 0.9 Hz tone of amplitude 0.8,
  plus white noise of standard deviation 0.15 (seed 5). It is hard: noise is
  present on every scale, so sifting has real work to do. There is no
  ground truth for the noise, so on $`H`$ only structural quantities are reported.

---

## 2. The algorithm as the paper states it

The paper summarises EMD in five steps:

1. identify all extrema of $`x(t)`$;
2. interpolate between the minima (respectively maxima) to get the envelope
   $`e_{\min}(t)`$ (respectively $`e_{\max}(t)`$);
3. compute the mean $`m(t)=\tfrac12\bigl(e_{\min}(t)+e_{\max}(t)\bigr)`$;
4. extract the detail $`d(t)=x(t)-m(t)`$;
5. iterate on the residual $`m(t)`$.

In practice steps 1 to 4 are first repeated on the detail $`d(t)`$ until it can be
considered zero-mean according to a stopping criterion. This inner loop is the
**sifting** process. The detail then becomes an IMF, the remainder is computed and
step 5 applies. The paper stresses two consequences. First, the number of extrema
decreases from one residual to the next, so the whole decomposition ends after a
finite number of modes. Second, the high-frequency versus low-frequency split is
only *local*: it corresponds to no predetermined sub-band filter, and the choice of
modes amounts to an automatic, signal-dependent, time-variant filtering.

Figure `emdalg_sifting.png` shows sift 1 on $`X_3`$ (top), the evaluation function
$`\sigma(t)`$ defined in Section 6 after the first three sifts (middle), and the
iterate after eight sifts against the true 8 Hz tone (bottom).

![sifting](figures/emdalg_sifting.png)

The sifting trace of the first IMF of $`X_3`$ (E1) shows how fast sifting converges
when the scales are well separated:

| sift | 1 | 2 | 3 | 4 | 8 |
|---|---|---|---|---|---|
| SD of the mean ($`\sum m^2/\sum h^2`$) | 6.89e-01 | 6.28e-04 | 2.68e-05 | 9.23e-06 | 1.12e-06 |
| fraction of samples with $`\sigma<0.05`$ | 0.014 | 0.991 | 1.000 | 1.000 | 1.000 |
| max of $`\sigma`$ | 1.62 | 0.0744 | 0.0305 | 0.0181 | 0.0068 |
| rms error of $`h`$ against the true tone | 0.0175 | 0.0055 | 0.0064 | 0.0070 | 0.0075 |

The first sift removes almost all of the slow content. After the second, the mean
is already below $`10^{-3}`$ of the energy. Further sifts keep shrinking the mean
but make the iterate *slightly worse* (the last row rises from 0.0055 to 0.0075):
extra sifts do not buy accuracy, they begin to reshape the amplitude. Section 7
shows how harmful that becomes when the data are less clean.

---

## 3. Extrema and sampling

EMD works on discrete samples, and the paper makes the point that the extrema must
be *correctly identified*, which requires a fair amount of oversampling. With few
samples per period, the sampled peak values jitter around the true peak values, so
the envelopes acquire spurious wiggles and the mean is not zero even for a pure tone.

This repository's `find_extrema` takes strict local maxima and minima of the
samples, counts a plateau as one extremum located at its last sample, and never
treats the two endpoints as extrema. The paper does not discuss plateaus or
endpoints.

**A pure tone must come out as itself.** The paper measures how well EMD behaves
as the identity operator on a single tone through the relative error

```math
e(f)=\Bigl(\sum_n\bigl(x_f[n]-d_1[n]\bigr)^2\Big/\sum_n x_f[n]^2\Bigr)^{1/2},
```

where $`d_1`$ is the first mode extracted from the tone $`x_f`$ of normalised
frequency $`f`$ (cycles per sample), and reports that $`e(f)`$ is bounded by a
quadratic $`C f^2`$ with minima where the tone period is an even multiple of the
sampling period. Table (E4b; unit-amplitude cosine, phase 0.3, $`n=1000`$ samples,
error measured on the middle 90%; the paper uses 256-point tones, so the setups
differ):

| $`f`$ | 0.013 | 0.027 | 0.053 | 0.101 | 0.157 | 0.211 | 0.263 | 0.317 | 0.371 | 0.431 |
|---|---|---|---|---|---|---|---|---|---|---|
| samples per period | 76.9 | 37.0 | 18.9 | 9.90 | 6.37 | 4.74 | 3.80 | 3.15 | 2.70 | 2.32 |
| IMFs returned | 1 | 1 | 3 | 6 | 6 | 4 | 4 | 6 | 6 | 6 |
| $`e(f)`$ | 3.5e-04 | 1.5e-03 | 5.6e-03 | 9.7e-04 | 1.3e-02 | 8.5e-02 | 1.8e-02 | 0.198 | 0.270 | 6.5e-02 |
| $`e(f)/f^2`$ | 2.09 | 2.11 | 2.00 | 0.095 | 0.54 | 1.91 | 0.26 | 1.97 | 1.96 | 0.35 |

Whole-number periods:

| $`f`$ | 0.1 | 0.125 | 0.2 | 0.25 |
|---|---|---|---|---|
| samples per period | 10 | 8 | 5 | 4 |
| $`e(f)`$ | 3.6e-15 | 4.0e-15 | 6.2e-03 | 1.4e-14 |

Observed: in these ten rows $`e(f)/f^2`$ never exceeds 2.11, which is consistent
with a quadratic bound (the constant here is about 2.1), and $`e(f)`$ is at round-off
level for periods 10, 8 and 4 but 6.2e-3 for period 5. The reason is visible in the
sampled peaks (X3): for $`f=0.25`$ all sampled maxima equal 0.9553 and all minima
$`-0.9553`$, so both envelopes are constant and the mean vanishes; for $`f=0.2`$ the
maxima are 0.9553 but the minima $`-0.9466`$, because with an odd period the troughs
fall at a different offset from the sampling grid than the peaks, so the mean
envelope is a constant of about 0.004. A tone with a non-integer period has sampled
peaks that drift, and the error is much larger. A bound $`e<1\%`$ with the constant
2.11 from the table needs $`f\lesssim0.069`$, that is, about 15 or more samples per
period of the fastest IMF. That figure is this setup's empirical bound, not the
paper's.

Note also that the *number* of extrema is not the problem: for tones up to
$`f=0.49`$ the detected count is within 2 of $`2fn`$ (978 against 980 at
$`f=0.49`$). What goes wrong at high $`f`$ is the *values* at those extrema.

---

## 4. Envelopes and the local mean

**Interpolation.** The paper reports, in agreement with the original EMD paper
(Huang et al., 1998), that cubic splines are to be preferred; other kinds of
interpolation (it names linear and polynomial) tend to increase the number of
sifting iterations and to over-decompose the signal by spreading components over
adjacent modes. `emd()` uses the natural cubic spline of `hht.spline` (second
derivative zero at the first and last knot). The option
`interpolation="linear"` replaces it by piecewise-linear envelopes.

Measured (E4a, E4a'; default SD criterion with threshold 0.05, mirrored boundary;
$`\mathrm{IO}`$ is the signed orthogonality index of Section 8, closer to zero is better):

| signal | envelope | #IMF | total sifts | $`\mathrm{IO}`$ |
|---|---|---|---|---|
| $`X_3`$ | cubic | 3 | 8 | -5.69e-04 |
| $`X_3`$ | linear | 4 | 7 | 3.87e-02 |
| $`H`$ | cubic | 5 | 12 | -3.56e-01 |
| $`H`$ | linear | 8 | 22 | 7.55e-02 |

On $`X_3`$ the error of the 8 Hz IMF rises from 0.0055 (cubic) to 0.0274 (linear),
and that of the 1.3 Hz IMF from 0.0055 to 0.0282. Linear envelopes produce more IMFs
in both cases: 4 against 3, and 8 against 5. The *number of sifts* is not uniformly
higher: on $`X_3`$ the total is 7 for linear against 8 for cubic, so the paper's
remark about the number of iterations is borne out on the noisy signal but not on
the clean one under this criterion. With the stricter Rilling criterion of Section 6
the linear envelopes fail badly on $`H`$ (Section 7).

**Computing the mean.** Both envelopes are computed independently from the
maxima and minima, and $`m=\tfrac12(e_{\max}+e_{\min})`$. In `emd()` the iterate is
then replaced by $`h-m`$ *whether or not* the stopping test passes: the mean of the
last tested iterate is subtracted too.

---

## 5. Boundary handling

An envelope needs knots on both sides of every sample, but the first and last
samples are generally not extrema, so near the ends the spline has to extrapolate.
The paper identifies this as the third issue (after the interpolation type and the
sampling) and reports good results from **mirroring the extrema close to the edges**.
It does not say how many extrema are mirrored, about which point, or how the mirrored
knots are chosen.

`emd()` reflects the two outermost extrema on each side about the first and the last
*sample* ($`t_0`$ and $`t_{n-1}`$), then fits the spline through the extended knot
set (`_mirror_extend`, `n_mirror=2`). The option `boundary="none"` skips the
extension and lets the spline's end segments continue beyond the last knots. What
follows is therefore a test of **this repository's mirror rule**, which is one possible
reading of the paper's sentence, not a test of the authors' code.

Setup (E5): $`\sin(2\pi\,8t+\varphi_1)+1.5\sin(2\pi f_{\rm lo}t+\varphi_2)`$ on 600
samples, 40 random phase pairs; the error of IMF1 against the true 8 Hz tone is
the rms over the first 10 / first 50 / last 10 / last 50 samples. Median over the
40 phase pairs:

| $`f_{\rm lo}`$ | boundary | first 10 | first 50 | last 10 | last 50 | core |
|---|---|---|---|---|---|---|
| 1.3 Hz | mirror | 0.1565 | 0.0729 | 0.1519 | 0.0724 | 0.0062 |
| 1.3 Hz | none | 0.1077 | 0.0498 | 0.1167 | 0.0548 | 0.0062 |
| 0.35 Hz | mirror | 0.0367 | 0.0184 | 0.0398 | 0.0204 | 0.0072 |
| 0.35 Hz | none | 0.0159 | 0.0096 | 0.0149 | 0.0090 | 0.0072 |

("core" is samples 100 to 500.) Worst case over the 40 phases for $`f_{\rm lo}=1.3`$:
first 50 samples 0.1877 (mirror) against 0.1447 (none), last 50 samples 0.1891
against 0.1801. For $`f_{\rm lo}=0.35`$: 0.0454 against 0.0218 and 0.0471 against
0.0230. Mirroring beats no extension on the first 50 samples in only 19 of 40 phase
pairs (and on the last 50 in 12 of 40) for 1.3 Hz, and in 5 of 40 (first) and 6 of 40
(last) for 0.35 Hz.

![boundary](figures/emdalg_boundary.png)

*One of the 40 cases ($`f_{\rm lo}=1.3`$ Hz): the first and last 0.6 s of IMF1.*

Observed: **in this repository, on these signals, the mirror rule did not reduce the
end error; it increased it**, while the interior (core) error is identical for the two
options to four decimals. The result should not be read as "mirroring is useless":
it concerns the particular reflection used here (about the endpoint sample, two
extrema) on two particular signals, and the cause was not investigated. The
practical lesson is the one the paper implies, that end effects are real and the
treatment of the ends is a choice to test on your data: the largest errors in the
table are at the ends, up to 25 times the core error (0.1565 against 0.0062 for
$`f_{\rm lo}=1.3`$ Hz).

**With noise the picture reverses in one respect (E5b).** Adding white noise of
standard deviation 0.1 to the same 1.3 Hz case (60 phases, 500 samples) gives:

| boundary | first 40 (median) | last 40 (median) | core (median) | worst peak absolute error |
|---|---|---|---|---|
| mirror | 0.4887 | 0.4010 | 0.4389 | 3.08 |
| none | 0.5103 | 0.4570 | 0.4333 | 14.95 |

IMF1 is now mostly noise, so the rms errors against the 8 Hz tone are large and
similar for both options (the core value shows it). The difference is in the
worst case: without mirroring the end-point spline is extrapolated beyond the
outermost extrema, and in the worst of the 60 cases the error reaches 14.95, five
times the mirror value. This is why `emd()` keeps `boundary="mirror"` as the
default even though `"none"` was better on the clean signals: it can be
somewhat worse at the ends, but it did not produce the very large excursions
in these tests.

---

## 6. Stopping criteria for sifting

### 6.1 The conditions

The paper says a mode is acceptable when sifting stops under two conditions:

1. the numbers of extrema and of zero crossings differ by at most one;
2. the mean of the upper and lower envelopes is close to zero according to some
   criterion.

The second needs a scale: "small" must be judged against the amplitude of the mode,
but an over-tight threshold leads to over-iteration, which in turn leads to
over-decomposition (Section 7).

### 6.2 The SD criterion used by this repository

`emd()` by default uses an energy-ratio criterion in the spirit of the SD
criterion of Huang et al. (1998): sifting stops when

```math
\mathrm{SD}=\frac{\sum_t m(t)^2}{\sum_t h(t)^2}<\varepsilon ,
```

with $`\varepsilon=0.05`$ by default and a hard cap of 100 sifts. Because
$`h_{\rm new}=h-m`$, this equals $`\sum(h-h_{\rm new})^2/\sum h^2`$, the form based
on successive iterates. It is a *global* measure: one number for the whole record.
Condition 1 is not enforced.

It is **not** Huang et al.'s statistic. Their SD is a sum of pointwise ratios,

```math
\mathrm{SD}_{\rm Huang}=\sum_t\frac{\lvert h_{k-1}(t)-h_k(t)\rvert^2}{h_{k-1}^2(t)} ,
```

with a suggested threshold of 0.2–0.3. That form divides by $`h_{k-1}^2(t)`$ at
every sample and so blows up near the zero crossings of $`h_{k-1}`$; the ratio of
sums used here is better conditioned. The two statistics have different scales,
so their thresholds are not interchangeable: the values 0.2 and 0.3 in the tables
below are thresholds for the ratio of sums, not Huang's thresholds.

### 6.3 The criterion proposed in the paper

To guarantee that the fluctuations of the mean are small *globally* while allowing
large excursions *locally*, the paper introduces two thresholds $`\theta_1`$ and
$`\theta_2`$. It defines the mode amplitude $`a(t)=\bigl(e_{\max}(t)-e_{\min}(t)\bigr)/2`$
and the evaluation function

```math
\sigma(t)=\left|\frac{m(t)}{a(t)}\right|,
```

and iterates until $`\sigma(t)<\theta_1`$ on a prescribed fraction $`(1-\alpha)`$ of the
total duration while $`\sigma(t)<\theta_2`$ on the remaining fraction. The paper's
typical values are $`\alpha\approx0.05`$, $`\theta_1\approx0.05`$ and
$`\theta_2\approx10\,\theta_1`$ (the paper gives them as the defaults of its software). It replaces the second
condition above; the first one remains.

`emd(stopping="rilling", theta1=0.05, theta2=0.5, alpha=0.05)` implements this
as follows. On each iterate $`h`$ it builds both envelopes, computes $`\sigma`$
(taken as $`+\infty`$ where $`a\le0`$, that is, where the envelopes touch or
cross), and stops when (i) $`|\#\text{extrema}-\#\text{zero crossings}|\le1`$, (ii)
$`\sigma<\theta_1`$ on at least a fraction $`1-\alpha`$ of the samples and (iii)
$`\sigma<\theta_2`$ on every sample. As for SD, the mean of the tested iterate is
subtracted. A zero crossing is counted as a change of sign between successive nonzero
samples, so $`0,1,0,-1,0,1,\dots`$ crosses at every zero sample and a zero touched without
a change of sign is not a crossing. Other details (the treatment of ties, of $`a\le0`$) are this repository's
choices, because the paper does not specify them.

### 6.4 How the two criteria differ

For a pure tone of amplitude $`A`$ riding on a constant offset $`c`$ the mean is $`c`$
and the amplitude $`A`$, so $`\sigma=c/A`$ everywhere, while
$`\mathrm{SD}=c^2/(A^2/2+c^2)`$ (the energy of a tone is $`A^2/2`$ per sample). Measured
(X2):

| $`c/A`$ | 0.02 | 0.05 | 0.10 | 0.162 | 0.20 | 0.30 | 0.50 |
|---|---|---|---|---|---|---|---|
| SD measured | 0.00080 | 0.00498 | 0.01961 | 0.04987 | 0.07407 | 0.15254 | 0.33333 |
| SD formula | 0.00080 | 0.00498 | 0.01961 | 0.04987 | 0.07407 | 0.15254 | 0.33333 |
| $`\sigma`$ (median) | 0.0200 | 0.0500 | 0.1000 | 0.1620 | 0.2000 | 0.3000 | 0.5001 |

Hence $`\mathrm{SD}<0.05`$ accepts an offset up to $`c/A=\sqrt{0.025/0.95}=0.1622`$ of the
amplitude, whereas $`\sigma<0.05`$ accepts only $`c/A<0.05`$, which corresponds to
$`\mathrm{SD}=0.00498`$. In this simple case the Rilling thresholds are about 3.2 times
stricter than the SD default. The criteria also differ in *where* they look: a
localised failure has little effect on a global energy ratio but is caught by the
$`\theta_2`$ test (Exercise 1).

### 6.5 Measured behaviour

**Clean signal $`X_3`$** (E1, E2a). Both criteria stop at sift 2 for IMF1.
For the full decomposition:

| criterion | #IMF | sifts per IMF | $`\mathrm{IO}`$ | max $`\lvert\cos\rvert`$ |
|---|---|---|---|---|
| SD 0.3 | 3 | [2, 1, 4] | -5.72e-04 | 7.37e-02 |
| SD 0.2 | 3 | [2, 1, 4] | -5.72e-04 | 7.37e-02 |
| SD 0.05 (default) | 3 | [2, 1, 5] | -5.69e-04 | 6.87e-02 |
| SD 0.01 | 3 | [2, 1, 5] | -5.69e-04 | 6.87e-02 |
| SD 0.001 | 2 | [2, 2] | -5.67e-04 | 2.79e-02 |
| Rilling 0.05 / 0.5 / 0.05 | 2 | [2, 2] | -5.67e-04 | 2.79e-02 |
| Rilling 0.2 / 0.5 / 0.05 | 3 | [2, 1, 6] | -5.70e-04 | 6.95e-02 |
| Rilling 0.01 / 0.1 / 0.05 | 2 | [3, 2] | -6.85e-04 | 2.68e-02 |

The 8 Hz error is 0.0055 in every row except the last (0.0064); the 1.3 Hz error is
0.0055 or 0.0056 except in the last row (0.0065). On this signal the choice of
criterion barely matters: the number of IMFs is 3 for most thresholds and 2 for the
tightest ones, and the sifts of the first two IMFs move only between (2, 1) and (3, 2).

**Noisy signal $`H`$** (E2b). Here the criteria differ.

| criterion | #IMF | sifts per IMF | total | $`\mathrm{IO}`$ | max $`\lvert\cos\rvert`$ | IMFs meeting condition 1 |
|---|---|---|---|---|---|---|
| SD 0.3 | 5 | [2, 2, 1, 1, 1] | 7 | -2.13e-01 | 0.337 | 3/5 |
| SD 0.2 | 5 | [2, 2, 2, 1, 1] | 8 | -2.14e-01 | 0.321 | 3/5 |
| SD 0.05 (default) | 5 | [4, 2, 3, 1, 2] | 12 | -3.56e-01 | 0.625 | 3/5 |
| SD 0.01 | 5 | [5, 3, 4, 5, 5] | 22 | -2.64e-01 | 0.688 | 3/5 |
| SD 0.001 | 5 | [7, 4, 7, 13, 5] | 36 | -1.86e-01 | 0.727 | 4/5 |
| Rilling 0.05 / 0.5 / 0.05 | 5 | [20, 15, 18, 3, 2] | 58 | -5.04e-02 | 0.240 | 5/5 |
| Rilling 0.2 / 0.5 / 0.05 | 5 | [20, 6, 14, 2, 3] | 45 | -8.30e-02 | 0.298 | 5/5 |
| Rilling 0.01 / 0.1 / 0.05 | 8 | [73, 41, 59, 63, 100, 57, 100, 8] | 501 | -4.59e-02 | 0.425 | 7/8 |

Observed: the default SD stops IMF1 after 4 sifts, the default Rilling criterion
after 20; the Rilling default gives $`\lvert\mathrm{IO}\rvert=0.050`$ against 0.356 for the SD
default, and a smaller worst-case overlap between components (0.240 against 0.625),
at about five times the number of sifts. All five IMFs meet condition 1 under the two
default-like Rilling runs, because the repository's Rilling stopping test includes that
condition; under the SD default only 3 of 5 do. The last row shows the cost of tight thresholds: two IMFs
end at the 100-sift cap (Section 7).

---

## 7. Over-sifting and sensitivity to the thresholds

The paper warns that over-iterating to obtain a better local approximation
contaminates other parts of the signal, in particular by uniformising the amplitude
and over-decomposing it. Test signal (E3):
$`X_{AM}=(1+0.5\cos 2\pi\,2t)\cos2\pi\,10t+2\cos2\pi\,1.2t`$, so the 10 Hz tone has a
true modulation depth of 0.5 (depth = $`(a_{\max}-a_{\min})/(a_{\max}+a_{\min})`$ of the
analytic-signal amplitude, measured on the core). Forcing a fixed number of sifts on IMF1
(`sd_threshold=0`):

| forced sifts | 1 | 2 | 3 | 5 | 10 | 20 | 50 | 100 | 200 | 500 |
|---|---|---|---|---|---|---|---|---|---|---|
| depth of IMF1 | 0.521 | 0.500 | 0.496 | 0.489 | 0.477 | 0.457 | 0.401 | 0.324 | 0.218 | 0.083 |
| rms error vs the true 10 Hz AM tone | 0.0290 | 0.0055 | 0.0053 | 0.0073 | 0.0139 | 0.0270 | 0.0627 | 0.1121 | 0.1820 | 0.2697 |

The best result is at 2 or 3 sifts. Every further sift flattens a genuine modulation:
after 500 sifts only 0.083 of the 0.5 depth remains, and the IMF count grows from 4
to 7.

![threshold](figures/emdalg_threshold.png)

*Left: modulation depth against forced sifts. Right: sifts needed for IMF1 of $`H`$
as the SD threshold tightens (dashed: Rilling defaults).*

**Sensitivity to the thresholds.** SD thresholds from 0.5 down to 0.003 give
*identical* results on $`X_{AM}`$ (2 sifts, depth 0.500, error 0.0055), because SD
falls by orders of magnitude in a single sift; only at 0.001 and below do the numbers
change (3 sifts, depth 0.496) and at $`10^{-5}`$ it takes 6 sifts and depth drops to
0.486. On the noisy $`H`$ the same sweep is a steady staircase (sifts for IMF1 at
SD threshold 0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.003, 0.001, $`10^{-4}`$,
$`10^{-5}`$: 2, 2, 2, 3, 4, 4, 5, 6, 7, 38, 68). The Rilling default needs 20 sifts
for the same IMF. A threshold in the usual range is harmless on clean data and
quietly consequential on noisy data.

**Runs that end at the cap.** Rilling thresholds $`0.001/0.01/0.05`$ on $`X_{AM}`$ use
100 sifts and leave depth 0.324 (the same as forcing 100 sifts above). What happens
there (E3b) is a failure of the *criterion to be met*, and it is worth
looking at the last tested iterate rather than only the sift count:

| run (ends at the 100-sift cap) | samples with $`a\le0`$ | fraction $`\sigma<\theta_1`$ | median $`\sigma`$ | max $`\sigma`$ |
|---|---|---|---|---|
| $`X_{AM}`$, Rilling 0.001/0.01/0.05, IMF1 | 0 | 0.690 | 8.4e-04 | 5.5e-03 |
| $`H`$, Rilling 0.01/0.1/0.05, IMF5 | 240 | 0.692 | 8.9e-04 | 0.819 (finite part) |
| $`H`$, Rilling 0.01/0.1/0.05, IMF7 | 0 | 0.730 | 6.5e-03 | 1.6e-02 |
| $`H`$, Rilling defaults, linear envelopes, IMF22 | 0 | 0.945 | 2.2e-03 | 0.144 |

In the first, third and fourth rows the requirement that $`\sigma<\theta_1`$ on 95% of
the samples is not reached within 100 sifts (fractions 0.690, 0.730 and 0.945), while
for the first row we know that the amplitude modulation was eroded in the meantime
(depth 0.324). In the second row 240 samples have
$`a\le0`$ (the two envelopes touch or cross), where this implementation sets
$`\sigma=\infty`$; the condition "$`\sigma<\theta_2`$ everywhere" can then never hold,
so the run ends at the cap by construction. That is an artefact of how the test treats
crossing envelopes, not evidence about over-decomposition. Whenever an IMF stops at the
cap, say so.

The linear-envelope run on $`H`$ (Rilling defaults) returns 100 IMFs using 3109 sifts,
of which one IMF reached the cap; the energy $`\sum x^2`$ of IMF9 and beyond is 79.8
against 756.6 for IMF1 to IMF8 (the signal's $`\sum x^2`$ is 837.7). So linear
envelopes combined with a strict criterion produce an essentially endless sequence
of small modes: the paper's "over-decomposition" in its extreme form.

---

## 8. Quality measures: orthogonality and condition 1

The two measures used in the tables are cheap and need no ground truth.

**Orthogonality index.** The components $`c_k`$ (IMFs and the residue) sum to $`x`$,
so $`\|x\|^2=\sum_k\|c_k\|^2+2\sum_{j<k}\langle c_j,c_k\rangle`$. The index

```math
\mathrm{IO}=\frac{\|x\|^2-\sum_k\|c_k\|^2}{\|x\|^2}
```

equals the total cross-energy relative to $`\|x\|^2`$ (it is signed: negative when the
components are on balance anti-correlated, which is why the tables show negative
values). Zero would mean the decomposition is orthogonal. The second column,
$`\max_{j<k}\lvert\langle c_j,c_k\rangle\rvert/(\|c_j\|\|c_k\|)`$, is the largest normalised inner product between any two
components. On $`X_3`$ both are tiny; on the noisy $`H`$ they are not (Section 6.5).

**Condition 1.** Count, for each IMF, $`\lvert\#\text{extrema}-\#\text{zero crossings}\rvert\le1`$
(column "IMFs meeting condition 1"). It is cheap and detects iterates that still ride
on a slower oscillation.

---

## 9. Stopping the whole decomposition

The paper's statement is brief: by construction the number of extrema falls from
one residual to the next, so the decomposition ends after finitely many modes. The
rule of this repository is its own: stop when the residue has at most two extrema
(too few to build an upper and a lower envelope) or when `max_imfs` is reached. Two further guards
protect against numerical noise: stop if the residue's energy is below $`10^{-24}`$ of the signal's,
and stop if an extracted IMF has energy below $`10^{-20}`$ of the residue's ("no
progress").

Measured (E7a): the extrema counts of the successive residues of $`X_3`$ are
160 ($`x`$), 26 (after IMF1), 3 (after IMF2) and 2 (after IMF3), a strictly decreasing
sequence that ends below 3. For white noise (seed 2) the numbers of IMFs for
$`n=256,512,1024,2048,4096`$ are 5, 7, 7, 8, 9, with final residues of 2, 0, 1, 2, 2
extrema. The number of modes grows roughly like $`\log_2 n`$; see
[why_emd_gives_frequency.md](why_emd_gives_frequency.md), Section 6, for why EMD acts
like a dyadic filter bank.

---

## 10. Other algorithmic variations in the paper

The paper proposes two further variations. This repository implements neither; they
are described here only so that you know they exist.

* **Local EMD.** Classical sifting applies to the full signal and continues as long as
  *anywhere* the mean is too large, which contaminates the other regions. Local EMD
  introduces a weight $`w(t)`$, equal to 1 on the connected time supports where
  $`\sigma>\theta_1`$ and decaying softly to 0 outside, and replaces step 4 by
  $`d(t)=x(t)-w(t)\,m(t)`$ so that extra iterations are applied only where the error
  remains large.
* **On-line EMD.** Since an interpolation needs only a finite number of extrema around a
  point (5 minima and 5 maxima for cubic splines), a mode can be extracted block by
  block. To avoid discontinuities between blocks the same number of sifts is applied
  to each block, fixed in advance; the paper says fewer than 10, typically 4, usually
  suffice. A sliding window then gives a streaming algorithm; the paper notes that this
  avoids the computational burden that block algorithms incur on long records.

The paper also reports performance elements: EMD of two superimposed tones succeeds
only outside a "confusion" frequency band depending on the amplitude ratio, which the
authors interpret as a constant-Q filter bank. See
[why_emd_gives_frequency.md](why_emd_gives_frequency.md), Section 6.2, for the
experiment in this repository.

---

## 11. Design choices of `emd()` against the paper

| choice | `emd()` | the paper |
|---|---|---|
| extrema | strict local extrema; a plateau is one extremum at its last sample; endpoints are not extrema | extrema must be correctly identified, which needs oversampling; plateaus and endpoints not discussed |
| envelopes | natural cubic spline (`interpolation="cubic"`); `"linear"` optional | cubic splines preferred; linear and polynomial need more sifts and over-decompose |
| ends | reflect the 2 outermost extrema on each side about the end samples (`boundary="mirror"`); `"none"` optional | mirror the extrema near the edges; details not given |
| sifting stop (default) | global SD $`\sum m^2/\sum h^2<0.05`$, cap 100 sifts; condition 1 not enforced | SD is not discussed; conditions 1 and 2 stated |
| sifting stop (option) | `stopping="rilling"`: condition 1, $`\sigma<\theta_1`$ on $`1-\alpha`$, $`\sigma<\theta_2`$ everywhere; $`\theta_1=0.05`$, $`\theta_2=0.5`$, $`\alpha=0.05`$ | the same, "typically" $`\alpha\approx0.05`$, $`\theta_1\approx0.05`$, $`\theta_2\approx10\theta_1`$ |
| after the stop | the last mean is subtracted | not specified |
| decomposition stop | residue has fewer than 3 extrema, or `max_imfs`, plus two numerical guards | the number of extrema decreases, so finitely many modes |
| local, on-line variants | not implemented | proposed |

---

## 12. Practical advice

1. **Oversample.** The fastest IMF needs enough samples per period; with the
   quadratic error law of Section 3 (constant about 2.1 in the setup of this
   tutorial) about 15 samples per period keep the single-tone error under 1%.
2. **Use cubic envelopes.** Linear envelopes gave worse orthogonality and more
   IMFs on both test signals, and a nearly endless decomposition under the strict
   criterion.
3. **Do not tighten thresholds without a reason.** On clean data any reasonable
   threshold gives the same result; on noisy or amplitude-modulated data each tightening
   costs sifts and can erode real amplitude modulation (Section 7). Record
   the criterion and its thresholds with every result.
4. **Check the cap.** Count how many IMFs ended at `max_sifts`; those did not satisfy
   the criterion.
5. **Check the ends.** Compare `boundary="mirror"` and `"none"` on your data and discard
   or flag the first and last samples of each IMF, where the error was up to 25 times
   the core error in Section 5.
6. **Use the cheap diagnostics** of Section 8 (condition 1, $`\mathrm{IO}`$) as a sanity check.
7. **Think about long records.** The cost of one sift grows with the record length (see
   Exercise 5), and the paper's on-line variant exists for data flows.

---

## 13. Exercises

1. Construct an iterate $`h`$ on which the SD criterion with threshold 0.05 is
   satisfied but the Rilling criterion with its default parameters is not. Use a
   10 Hz oscillation of amplitude 1 over 10 s ($`f_s=100`$ Hz) that is replaced during
   $`4<t<5`$ s by $`0.2\cos(2\pi\,10t)+0.04`$. Report SD, the fraction of samples with
   $`\sigma<0.05`$ and the maximum of $`\sigma`$, and say which values of $`\alpha`$ and
   $`\theta_2`$ would make the Rilling test pass.
2. For $`h=A\cos(\omega t+\phi)+c`$ derive $`\sigma`$ and SD as functions of $`c/A`$, find
   the offsets accepted by SD $`<0.05`$ and by $`\sigma<0.05`$, and find the SD
   corresponding to $`\sigma=\theta_2=0.5`$.
3. Sample $`\cos(2\pi f k+0.3)`$ for $`f=0.25`$ and $`f=0.2`$. Explain from the sampled
   peak values why EMD returns the tone exactly for the first and with a 6e-3 error
   for the second. Count the detected extrema for $`f=0.05,0.2,0.4,0.45,0.49`$ and
   compare with $`2fn`$.
4. Run the decomposition of $`X_3`$ and $`H`$ with `interpolation="linear"` and
   compare with the default: number of IMFs, number of sifts, $`\mathrm{IO}`$. Does the
   paper's statement about the number of iterations hold?
5. Measure the time of one sift (`max_imfs=1`, `max_sifts=1`) for $`n=1000,\dots,32000`$
   white-noise samples and fit the exponent of $`n`$. How do the number of sifts and the
   number of IMFs of the full decomposition change with $`n`$?
6. Predict, before running it, what `stopping="rilling"` does on $`H`$ for IMF1 when
   (a) $`\alpha=1`$, (b) $`\alpha=0`$ with $`\theta_1=\theta_2=0.5`$, (c) $`\alpha=0`$ with
   $`\theta_1=0.05`$. Then run it.

---

## 14. Solutions

### Exercise 1

Code (the numbers are printed by X1; `sigma_of` is the helper in the demo, which builds
both mirrored cubic envelopes of $`h`$ and returns $`\lvert m\rvert/a`$):

```python
n = 1000; tt = np.arange(n) / 100.0
base = np.cos(2 * np.pi * 10.0 * tt)
weak = (tt > 4.0) & (tt < 5.0)
h = np.where(weak, 0.2 * base + 0.04, base)
```

Result: SD $`=0.0026<0.05`$, so SD accepts; $`\sigma<0.05`$ on a fraction 0.899 of the
samples, which is below $`1-\alpha=0.95`$; the maximum of $`\sigma`$ is 0.672, above
$`\theta_2=0.5`$. The Rilling criterion is therefore not satisfied, on both counts.

Why: the weak stretch occupies 10% of the record. There the amplitude is 0.2 while the
offset is 0.04, so $`\sigma`$ is of order 0.2 in the stretch and larger at its transitions
(maximum 0.672). That is poor locally, but its *energy* is a tiny part of $`\sum h^2`$, so
the global ratio SD is small. To make the Rilling test pass on this $`h`$ one would
need $`\alpha\ge1-0.899=0.101`$ for the fraction test, and $`\theta_2>0.672`$.

### Exercise 2

With constant mean $`c`$ and amplitude $`A`$, $`\sigma=\lvert c\rvert/A`$ at every sample.
The energy is $`\sum h^2\approx N(A^2/2+c^2)`$ (the cross term averages to zero) and
$`\sum m^2=Nc^2`$, so

```math
\mathrm{SD}=\frac{c^2}{A^2/2+c^2}.
```

The table of Section 6.4 confirms this to five digits (for instance 0.04987 at
$`c/A=0.162`$). Solving $`\mathrm{SD}<\varepsilon`$ gives
$`c/A<\sqrt{\varepsilon/\bigl(2(1-\varepsilon)\bigr)}`$, which is $`0.1622`$ for
$`\varepsilon=0.05`$. The condition $`\sigma<0.05`$ gives $`c/A<0.05`$, and at
$`c/A=0.05`$ the SD is $`0.00498`$. The Rilling default $`\theta_2=0.5`$ corresponds to
$`c/A=0.5`$, SD $`=0.33333`$ (measured 0.33333, with median $`\sigma=0.5001`$). The
ratio of the accepted offsets is $`0.1622/0.05=3.24`$.

### Exercise 3

For $`f=0.25`$ (period 4) every maximum is sampled at the same offset from its peak
and every minimum at the same offset from its trough, which is half a period later,
exactly two samples. All sampled maxima are therefore 0.9553 and all minima
$`-0.9553`$ (printed), the two envelopes are constants of equal magnitude, and the mean
is exactly zero: EMD returns the tone to round-off ($`1.4\times10^{-14}`$). For
$`f=0.2`$ (period 5), half a period is 2.5 samples: peaks and troughs are sampled at
different offsets from their true extrema. The printed values are maxima 0.9553 and
minima $`-0.9466`$, so the mean envelope is the constant
$`(0.9553-0.9466)/2\approx0.0044`$ and the first sift leaves an error: $`e=6.2\times10^{-3}`$.

Extrema counts (X3), $`n=1000`$:

| $`f`$ | 0.05 | 0.2 | 0.4 | 0.45 | 0.49 |
|---|---|---|---|---|---|
| samples per period | 20.00 | 5.00 | 2.50 | 2.22 | 2.04 |
| detected | 99 | 399 | 798 | 898 | 978 |
| $`2fn`$ | 100 | 400 | 800 | 900 | 980 |

The count is correct to within 2 even at $`f=0.49`$ (the first or last extremum can
be missing, since the endpoints are never extrema). So the failure of EMD on poorly
sampled tones is not a miscount of extrema; it is the jitter of the *values* at the
sampled extrema, which spoils the envelopes (compare $`e(f)`$ of 0.198 and 0.270 at
$`f=0.317`$ and $`0.371`$ in Section 3).

### Exercise 4

```python
for interp in ("cubic", "linear"):
    r = emd(x, t, interpolation=interp)
    print(r.imfs.shape[0], r.n_sifts, sum(r.n_sifts))
```

Measured (E4a, E4a'):

| signal | criterion | envelope | #IMF | sifts per IMF | total | $`\mathrm{IO}`$ |
|---|---|---|---|---|---|---|
| $`X_3`$ | SD 0.05 | cubic | 3 | [2, 1, 5] | 8 | -5.69e-04 |
| $`X_3`$ | SD 0.05 | linear | 4 | [2, 1, 2, 2] | 7 | 3.87e-02 |
| $`H`$ | SD 0.05 | cubic | 5 | [4, 2, 3, 1, 2] | 12 | -3.56e-01 |
| $`H`$ | SD 0.05 | linear | 8 | [3, 3, 5, 2, 3, 1, 2, 3] | 22 | 7.55e-02 |
| $`H`$ | Rilling | cubic | 5 | [20, 15, 18, 3, 2] | 58 | -5.04e-02 |
| $`H`$ | Rilling | linear | 100 | (first six: 33, 7, 11, 23, 12, 19) | 3109 | -1.28e-02 |

The paper's statements hold in part: linear envelopes lead to more IMFs in every
case (4 against 3, 8 against 5, 100 against 5) and to a larger number of sifts on
$`H`$ (22 against 12, and 3109 against 58); but on the clean $`X_3`$ the total number
of sifts is 7 for linear and 8 for cubic, so more *iterations* is not universal. The
accuracy on $`X_3`$ clearly degrades (8 Hz error 0.0274 against 0.0055).

### Exercise 5

One sift costs: finding the extrema ($`O(n)`$), two spline fits (a tridiagonal solve
of length equal to the number of knots, $`O(K)`$) and two spline evaluations
($`O(n+K)`$: the compiled core of [compiled_core.md](compiled_core.md) walks the knots along
the sorted sample times). With
$`K\propto n`$ the cost is expected to be close to linear in $`n`$.

Measured (E6, minimum of 15 runs; `max_imfs=1`, `max_sifts=1`, white noise):

| $`n`$ | 1000 | 2000 | 4000 | 8000 | 16000 | 32000 |
|---|---|---|---|---|---|---|
| time of one sift (ms) | 0.13 | 0.16 | 0.24 | 0.40 | 0.90 | 1.97 |
| full decomposition: #IMF | 7 | 7 | 9 | 9 | 11 | 11 |
| full decomposition: total sifts | 15 | 14 | 19 | 20 | 25 | 23 |

The fitted slope of $`\log(\text{time})`$ against $`\log n`$ is 0.80, with consecutive
ratios of 1.24, 1.55, 1.64, 2.27 and 2.20 when $`n`$ doubles: a fixed cost per call
dominates the smallest sizes, and at the largest sizes the time roughly doubles with
$`n`$ (ratios a little above 2), so the measurement is consistent with near-linear
growth but is not a clean line. Timings depend on the machine and vary between runs
(the default configuration on $`H`$ took 0.3 ms in this run). The number of IMFs
grows slowly (7 to 11 over a 32-fold increase in $`n`$) and the total number of sifts
from 15 to 23, so the total cost of the full decomposition grows only a little faster
than the cost of one sift.

### Exercise 6

Predictions. (a) With $`\alpha=1`$ the test "$`\sigma<\theta_1`$ on at least a fraction
$`1-\alpha=0`$ of the samples" is always true, so only condition 1 and
$`\sigma<\theta_2`$ everywhere remain, and $`\theta_1`$ is irrelevant: the run stops
no later than the default one. (b) With $`\alpha=0`$ and $`\theta_1=\theta_2=0.5`$ the
fraction test and the everywhere test are the same, $`\sigma<0.5`$ everywhere: again
no later than the default. (c) With $`\alpha=0`$ and $`\theta_1=0.05`$ one needs
$`\sigma<0.05`$ everywhere, much stricter, hence more sifts.

Measured (X6, IMF1 of $`H`$, $`\theta_1=0.05`$, $`\theta_2=0.5`$ unless stated):

| setting | sifts |
|---|---|
| default, $`\alpha=0.05`$ | 20 |
| $`\alpha=0.5`$ | 20 |
| $`\alpha=1`$ | 20 |
| $`\alpha=0`$ | 74 |
| $`\alpha=0`$, $`\theta_1=\theta_2=0.5`$ | 20 |
| $`\alpha=0`$, $`\theta_1=\theta_2=0.05`$ | 74 |

(a) 20, (b) 20, (c) 74. The same count (20) for (a), (b) and the default shows that on
$`H`$ the binding condition of the default test is $`\sigma<\theta_2`$ everywhere (together
with condition 1), not the 95% test at $`\theta_1`$; the fraction test only becomes
binding when $`\alpha`$ is pushed to 0, where it requires $`\sigma<0.05`$ at *every*
sample and costs 74 sifts.

---

## 15. References

* G. Rilling, P. Flandrin, P. Gonçalvès, "On empirical mode decomposition and its algorithms," *IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing (NSIP-03)*, Grado, Italy, June 2003.
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
