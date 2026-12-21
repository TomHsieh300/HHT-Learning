# What Is an IMF, and Why Can We Take Its Instantaneous Frequency?

*A from-scratch tutorial for the `hht` package, built around worked examples.*
*繁體中文版：[imf.zh-TW.md](imf.zh-TW.md)*
*Related: [why_emd_gives_frequency.md](why_emd_gives_frequency.md) · [hilbert_transform.md](hilbert_transform.md) · [instantaneous_frequency.md](instantaneous_frequency.md)*

*See also: [emd_algorithms.md](emd_algorithms.md) (sifting details, stopping criteria and boundary handling).*

Every number and figure comes from [`demo_imf.py`](demo_imf.py):

```powershell
python docs/demo_imf.py
```

This tutorial answers three questions, in this order:

1. **What is an IMF?** (Sections 1–2: the definition, then four signals you can check by eye.)
2. **Why can a signal be split into several IMFs, and what do they mean?** (Sections 3–5.)
3. **Why does an IMF usually give a trustworthy instantaneous frequency after a
   Hilbert transform, and what do the IMF conditions guarantee?** (Sections 2, 6 and 7.)

---

## 1. The definition, in plain words

An **intrinsic mode function (IMF)** is a signal that, at every moment, is doing
**exactly one oscillation, centred on zero**: it goes up, crosses zero, goes down,
crosses zero, and so on, with no extra wiggles and no drift of its centre.

It does **not** have to be a sinusoid. Its amplitude and its frequency may change
with time. What is forbidden is *two things happening at once* (a fast wiggle
sitting on a slow wave), or *a moving centre* (an offset or trend).

Formally, two conditions:

1. **Counting.** Over the whole signal, the number of extrema and the number of
   zero crossings are equal or differ by at most one.
2. **Local symmetry.** At every point, the mean of the upper envelope (through
   the maxima) and the lower envelope (through the minima) is zero.

Condition 1 says "one extremum between zero crossings", i.e. no riding waves.
Condition 2 says "centred on zero", i.e. no offset or trend.

---

## 2. Four signals you can check by eye

Each signal below is 8 s at 100 Hz. In the left column the black curve is the
signal, red/blue are its upper/lower envelopes, green is their mean (the "local
mean"). The right column is the Hilbert instantaneous frequency of the signal
itself.

![Four signals](figures/imf_four_signals.png)

| signal | extrema | zero crossings | difference | max local mean / amplitude | IF < 0 | IF range (Hz) |
|---|---|---|---|---|---|---|
| **A** pure 3 Hz tone | 47 | 48 | 1 | 0.001 | 0 % | 3.00 … 3.00 |
| **B** tone + offset 1.5 | 47 | **0** | **47** | **0.600** | **27 %** | −5.53 … 1.20 |
| **C** 1 Hz wave + small 9 Hz riding wave | 143 | **16** | **127** | **0.773** | **32 %** | −2.03 … 2.81 |
| **D** AM-FM tone | 48 | 48 | 0 | 0.002 | 0 % | 2.38 … 3.69 |

(IF statistics ignore 1 s at each end; see the end effect in the other tutorials.)

* **A and D are IMFs.** Both have extrema ≈ zero crossings and a flat green line
  at zero. **D is the important one**: its amplitude varies by a factor of two
  and its frequency swings between about 2.4 and 3.7 Hz, yet it is an IMF
  because at every instant it does one clean oscillation about zero.
  *An IMF is not a Fourier sinusoid.*
* **B is not an IMF.** It never crosses zero (0 crossings vs 47 extrema), and its local mean
  is 1.5 (60 % of the amplitude). The IF is negative 27 % of the time.
* **C is not an IMF.** Between consecutive zero crossings it has many extrema
  (143 vs 16): the small fast wave rides on the slow one. The local mean
  is the slow wave, not zero. The IF is negative 32 % of the time.

The IF column is the punchline. **For these four signals, the instantaneous
frequency is garbage where the two conditions fail and clean where they hold.**
Section 6 explains why, geometrically; Section 7 shows that the conditions are a
practical guide rather than an exact test.

---

## 3. Why can a signal be split into IMFs?

Be careful to separate two claims.

**Claim 1 (trivial): the pieces add back up.** The decomposition is *defined* by
subtraction. After extracting IMF₁, the remainder is $`x-\mathrm{IMF}_1`$; and so on.
So $`x=\sum_k \mathrm{IMF}_k+r`$ must hold, and it does to $`9\times10^{-16}`$. This says
nothing about whether the pieces are meaningful.

**Claim 2 (non-trivial): each piece is an IMF.** This is what the sifting
algorithm is built to deliver:

1. Look at the signal. Wherever a fast oscillation rides on slower behaviour,
   the *shortest* extrema spacing is the fast one's.
2. Estimate the slower behaviour as the **mean of the upper and lower envelopes**
   (the green curve in the figure above).
3. Subtract it. What is left has its centre moved to zero: condition 2.
   Repeat until the local mean is negligible: that is the stopping criterion.
4. The thing you subtracted (the slower behaviour) is now a new signal with
   fewer extrema. Do the same to it.

The key idea is that the algorithm defines "fast" and "slow" **locally, by
extrema spacing**, with no filter and no fixed cutoff. The decomposition adapts to
the data.

**Why it can't go on forever.** Each round removes the fastest oscillation, so the
remainder has a longer typical oscillation period and fewer extrema. Eventually
it has at most two extrema, too few to build an upper and a lower envelope: that is the **residue**, the trend.

*A caution about "can't go on forever":* this is a property you observe, not
a theorem. A smooth remainder whose envelopes coincide with itself can make the
sifting return ~0 every time; an implementation without a guard loops forever.
The `emd` function had this problem and it was fixed (the commit "stop decomposing when sifting
makes no progress").

---

## 4. A worked example with a known answer

Build a signal from three known parts (Exp E2; 40 s at 100 Hz):

* component 1: an **amplitude-modulated 8 Hz** tone, $`(1+0.3\cos2\pi\,0.25t)\cos 2\pi\,8t`$;
* component 2: a **chirp** sweeping from 1 Hz to 2.6 Hz, amplitude 1.5;
* component 3: a **linear trend** $`0.05\,t`$.

Their sum looks like a messy wave on a ramp. Run `emd`:

![Decomposition](figures/imf_decomposition.png)

| piece | extrema | mean period (s) | energy | match to the truth |
|---|---|---|---|---|
| IMF1 | 639 | 0.125 (= 8 Hz) | 18.3 % | corr 1.0000, RMS error 0.0081 |
| IMF2 | 144 | 0.555 | 39.4 % | corr 1.0000, RMS error 0.0092 |
| IMF3 | 68 | 1.18 | 0.0 % | spurious, see below |
| residue | | | 42.4 % | corr 1.0000, RMS error 0.0048 |

(Statistics in the interior, 4 s trimmed at each end.) What this shows:

1. **Each IMF found the component it was supposed to**: IMF1 is the AM tone
   (including its modulation), IMF2 is the chirp, the residue is the trend.
2. **The IMFs are almost orthogonal**: the largest normalised inner product
   between two different IMFs is 0.001. EMD does not impose orthogonality, but
   well-separated scales produce it.
3. **They come out fastest first**, with periods growing from 0.125 s to 0.555 s.
4. **There is a spurious IMF3** carrying 0.0 % of the energy (RMS 0.0035). It is
   leakage from the spline envelopes and the signal ends, not a real component.
   *Always look at the energy of each IMF; a component with ~0 energy is
   numerical debris.*
5. **It worked because the scales are well separated**: 8 Hz against 1–2.6 Hz is
   a frequency ratio of 0.13–0.33, well inside the separable region of the
   resolution map in [why_emd_gives_frequency.md](why_emd_gives_frequency.md).
   Exp E6 moves the chirp's upper end toward 8 Hz: with 1 → 4 Hz the match is
   still 0.998 (IMF1) and 0.999 (IMF2); with 1 → 5 Hz it falls to 0.92 and 0.96;
   with 1 → 6 Hz to 0.80 and 0.86. Separation degrades gradually as the scales approach.

**What you cannot conclude from this.** The truth is known only because the signal was
built for the test. With real data there is no truth, and the decomposition is *one valid answer
of an empirical procedure*, not the unique answer.

Is the answer sensitive to the stopping threshold? Exp E5 repeats the run with
`sd_threshold` = 0.5, 0.2, 0.05, 0.005: always 3 IMFs, 2 sifts for IMF1 and IMF2,
correlations 1.0000. On this clean, well-separated signal the knob is irrelevant.
The sensitivity the literature warns about appears when components are close or
noise is present, which is when you must report the setting.

---

## 5. What does an IMF mean?

* **Mathematically:** a *locally narrow-band, zero-centred oscillation with its own
  characteristic time scale.* The "time scale" is the extrema spacing, and the
  IMF index (1, 2, …) is its rank from fastest to slowest.
* **Not a Fourier component.** IMF1 above has amplitude modulation, so its
  Fourier spectrum is a carrier with sidebands rather than a single line.
  A Fourier component has constant amplitude and frequency; an IMF is allowed to
  change both. That is why one IMF can represent a *drifting* oscillation, such as a
  QPO whose frequency wanders, with one mode instead of a smear of Fourier bins.
* **Not automatically a physical mode.** EMD finds oscillations that are
  *separable by time scale in the data*. If two physical processes have nearly
  equal frequencies they land in one IMF (mode mixing); if one process has a
  broad frequency range it may split across two. An IMF is a hypothesis to be
  tested against the physics, not a conclusion.
* **The residue** is the part too slow or too monotone to oscillate: a trend.
* **The energy of each IMF** tells you how much of the variance sits at that
  time scale. It is not guaranteed to decrease with the index (here: 18 %, 39 %).

---

## 6. Why an IMF can be Hilbert-transformed into a frequency

[The instantaneous-frequency tutorial](instantaneous_frequency.md) defines
frequency as the rotation rate of the analytic signal $`z=x+i\mathcal H[x]`$:
$`f=\dot\theta/2\pi`$. That definition only produces a sensible number if the
point $`z(t)`$ does the right thing in the complex plane. Plot $`z`$ for three of the
signals of Section 2 (Exp E3), with the red plus marking the origin:

![Complex plane](figures/imf_complex_plane.png)

* **A (IMF): a circle around the origin.** The point rotates once per cycle,
  always counter-clockwise. Its angle $`\theta`$ increases steadily, so
  $`\dot\theta>0`$ is a real frequency. Net phase advance: 17.97 cycles in 6 s,
  i.e. 3.00 Hz, which is the right answer.
* **B (offset): a circle that does not contain the origin.** The point still
  moves around a circle, but the circle is centred at +1.5, so the *angle seen
  from the origin* just rocks back and forth and never winds. Net phase advance:
  **−0.01 cycles in 6 s**, i.e. 0.00 Hz, while the signal oscillates at 3 Hz. The
  IF is negative whenever the point moves "backwards" around the origin.
  This is why IMF condition 2 (centred on zero) matters: **it puts the origin
  inside the loop.**
* **C (riding wave): a big circle with extra small loops.** Each small
  fast wiggle adds a little loop that turns the *wrong way* at its far side. The
  angle goes backwards there and the IF is negative. This is IMF condition 1
  (one extremum between zero crossings): **it forbids the small loops.**

So the two IMF conditions are not bookkeeping; they are a practical way to
enforce the **geometric requirement that $`z(t)`$ circles the origin once per
oscillation without back-tracking**. They are not that requirement itself
(Section 7). When the requirement holds, the phase is monotone, and its derivative is a legitimate
instantaneous frequency. It also gives a clean consistency check: the number of
cycles the phase advances equals the number of zero crossings divided by two
(A: 48 crossings = 24 cycles = 3 Hz × 8 s).

**The full pipeline on the Section 4 example** (Exp E4):

```python
from hht import emd, instantaneous_frequency
res = emd(x, t=t)
f1 = instantaneous_frequency(res.imfs[0], fs=100.0)   # .frequency, .amplitude
```

![IF of the IMFs](figures/imf_if_result.png)

| Hilbert applied to | result (interior, 4 s trimmed at each end) |
|---|---|
| the raw sum $`x`$ | IF between −20.0 and +28.8 Hz, **negative 21 % of the time**: nonsense |
| IMF1 | median **8.006 Hz** (truth 8), IQR 7.98 to 8.03, never negative; amplitude matches the true envelope $`1+0.3\cos`$ to RMS 0.008 |
| IMF2 | tracks the true chirp $`1+0.04t`$ with RMS error **0.015 Hz** (max 0.070), corr 0.9992 |

Same data, same transform. The only difference is that the IMFs satisfy the two
conditions. **That is the practical reason HHT is "EMD, then Hilbert".**

---

## 7. Where this reasoning stops holding

* **The conditions are neither necessary nor sufficient** for a monotone phase.
  *Not sufficient:* an IMF can still have a bad IF if its frequency modulation is
  so strong that part of its spectrum lies at negative frequency (error floor
  measured in the instantaneous-frequency tutorial), or if the amplitude gets
  close to zero (spikes). *Not necessary:* $`x=\cos t+0.3\cos 2t`$ has analytic
  signal $`e^{it}+0.3\,e^{2it}=e^{it}(1+0.3\,e^{it})`$, whose phase rate
  $`1+r(r+\cos t)/(1+r^2+2r\cos t)`$ with $`r=0.3`$ is at least
  $`1-r/(1-r)>0`$ (positive for any second-harmonic amplitude $`r<1/2`$), yet it
  has four extrema and two zero crossings per period, so it is not an IMF. The
  exact statement is that the Hilbert transform of $`x=a\cos\varphi`$ returns
  that amplitude $`a`$ and phase $`\varphi`$ (so the IF is $`\dot\varphi/2\pi`$)
  exactly when $`a\,e^{i\varphi}`$ has no negative-frequency content
  ([Bedrosian, Section 3.2](bedrosian.md); [Nuttall](nuttall.md)), and the IF is
  positive when that $`\varphi`$ increases. The IMF conditions are a heuristic
  that usually brings a signal close to both.
* **Mode mixing, end effects, noise** each produce IMFs that look like IMFs
  but do not correspond to one oscillation. In panel D of the figure in Section 2 the last
  sample of the IF is already visibly off (about −6 Hz) from the end effect.
* **The IMF conditions are checked on the whole record** (counting) and
  **approximated pointwise** (local mean). Real implementations use tolerances.

## 8. A practical checklist for any IMF you intend to use

1. **Energy:** is it a meaningful fraction of the variance, or debris (≈ 0 %)?
2. **Counting:** |extrema − zero crossings| ≤ 1 (or small).
3. **Local mean** ≈ 0 relative to the amplitude (ratio near 0.00x).
4. **Instantaneous frequency**: no negative values, within $`[0,f_s/2]`$.
5. **Agreement** with the zero-crossing frequency (half-cycle spacing).
6. **Trim the ends** by several cycles.
7. **Report settings** (stopping threshold, end treatment).

## 9. Exercises

1. Extend Exp E6 and find the upper chirp frequency at which the correlation of
   IMF1 with component 1 first drops below 0.99. How does it depend on the amplitudes?
2. Construct a signal that satisfies condition 1 but not condition 2, and one that
   satisfies condition 2 on average but not condition 1. Plot $`z`$ for each.
3. Take IMF1 from Section 4 and compute the Fourier spectrum. How many
   significant lines does an amplitude-modulated IMF have?
4. Add white noise ($`\sigma=0.3`$) to the Section 4 signal. How do the energies of
   the IMFs and the IF of the IMF that carries the chirp change? (This previews the noise-assisted methods.)
5. Prove that for an IMF with a monotone phase, the number of cycles equals
   half the number of zero crossings, to within half a cycle.

## 10. Solutions

All numbers below were produced with the `hht` package and the signals of
[`demo_imf.py`](demo_imf.py) (`make_three_components`, 100 Hz sampling; statistics in
the interior, 4 s trimmed at each end for the 40 s signal and 1 s for the 8 s ones).

### Exercise 1

*Interpretation.* Let $`a_1`$ and $`a_2`$ be the amplitudes of component 1 (the AM
8 Hz tone) and of the chirp, which starts at 1 Hz and ends at $`f_{\mathrm{top}}`$.
Scan $`f_{\mathrm{top}}`$ in steps of 0.05 Hz and report the first value at which
`corr(IMF1, component 1)` is below 0.99.

```python
import numpy as np
from demo_imf import make_three_components
from hht import emd

t, c1, _, _ = make_three_components()
core = slice(400, -400)

def corr_imf1(top, a1=1.0, a2=1.5):
    rate = (top - 1.0) / 40 / 2
    c2 = a2 * np.cos(2 * np.pi * (t + rate * t**2))
    res = emd(a1 * c1 + c2 + 0.05 * t, t=t)
    return np.corrcoef(res.imfs[0][core], a1 * c1[core])[0, 1]

first = next(f for f in np.arange(2.6, 7.0, 0.05) if corr_imf1(f) < 0.99)
```

With the tutorial's amplitudes ($`a_1=1`$, $`a_2=1.5`$) the first value below 0.99 is
**4.35 Hz** (correlation 0.976; it is still 0.995 at 4.25 Hz and 0.969 at 4.5 Hz).

Dependence on the amplitudes, with $`a_1=1`$:

| chirp amplitude $`a_2`$ | 0.5 | 1.0 | 1.5 | 2.0 | 3.0 |
|---|---|---|---|---|---|
| first $`f_{\mathrm{top}}`$ with corr < 0.99 (Hz) | 5.40 | 4.75 | 4.35 | 3.45 | 2.80 |

A stronger chirp breaks the separation earlier: the larger the chirp amplitude
relative to the 8 Hz tone, the lower the frequency at which the two start to mix,
because the chirp's leakage into IMF1 grows with its amplitude. Only the ratio
$`a_2/a_1`$ matters: $`a_1=2`$, $`a_2=3`$ gives the same 4.35 Hz as $`a_1=1`$, $`a_2=1.5`$.
Caution: the curve is not monotone for large $`a_2`$ (with $`a_2=3`$ the correlation
is 0.819 at 3.25 Hz but 1.000 at 3.0 Hz), which is why the exercise asks for the
*first* crossing and not "the" crossing.

### Exercise 2

*Interpretation.* "Condition 2 on average" is read as: the time average of the local
mean is zero while the local mean is not zero pointwise.

**Condition 1 but not condition 2.** $`x=\cos 2\pi 3t+0.5`$ (8 s, 100 Hz): 47 extrema
and 48 zero crossings (difference 1, so condition 1 holds), but the maximum local
mean is 0.334 of the amplitude, so condition 2 fails. In the plane, $`z=0.5+e^{i2\pi 3t}`$
is a circle of radius 1 centred at 0.5. It still contains the origin, so the phase
winds (17.98 cycles in 6 s, correct), the IF is never negative, but it is distorted:
it ranges from 2.00 to 5.90 Hz instead of staying at 3 Hz. With offset 0.9 the circle
nearly touches the origin and the IF range becomes 1.58 to 18.41 Hz. With offset 1.5
(signal B) the circle leaves the origin outside and the IF goes negative. So a nonzero local
mean is harmless only as long as the origin stays inside the loop; the amount of
distortion grows as the origin approaches the circle.

**Condition 2 on average but not condition 1.** Signal C of Section 2,
$`x=\cos 2\pi t+0.3\cos 2\pi 9t`$: the local mean is the slow wave, whose interior
average is $`6.6\times10^{-10}`$ (zero on average), yet it reaches 1.0 pointwise, and the
counting fails (143 extrema against 16 zero crossings). Its $`z`$ is a big circle with
small backward loops; the IF is negative 32 % of the time and ranges from −2.03 to 2.81 Hz.

```python
import matplotlib.pyplot as plt
from hht import analytic_signal

for x in (np.cos(2*np.pi*3*t8) + 0.5,
          np.cos(2*np.pi*t8) + 0.3*np.cos(2*np.pi*9*t8)):   # t8 = np.arange(0, 8, 0.01)
    z = analytic_signal(x)[100:-100]
    plt.figure(); plt.plot(z.real, z.imag); plt.plot(0, 0, "r+")
```

### Exercise 3

Write the IMF as $`(1+m\cos\Omega t)\cos\omega t`$ with $`m=0.3`$, $`\Omega=2\pi\,0.25`$,
$`\omega=2\pi\,8`$. The product-to-sum identity gives

```math
(1+m\cos\Omega t)\cos\omega t=\cos\omega t+\tfrac{m}{2}\cos(\omega+\Omega)t+\tfrac{m}{2}\cos(\omega-\Omega)t ,
```

so an amplitude-modulated IMF has **three** lines: the carrier at 8 Hz and two
sidebands at $`8\pm0.25`$ Hz with amplitude $`m/2=0.15`$ each.

```python
res = emd(x, t=t)
X = np.abs(np.fft.rfft(res.imfs[0])) * 2 / t.size
f = np.fft.rfftfreq(t.size, 1 / 100.0)
```

Measured on IMF1: 8.00 Hz with amplitude 0.9997, 7.75 Hz with 0.1499, 8.25 Hz with
0.1498. Every other bin is below 0.01 (1 % of the carrier); the largest is the DC bin
at 0.0092. If the threshold is lowered to 0.1 % of the carrier, 305 bins count, which
shows that "significant" always needs a stated threshold.

### Exercise 4

```python
rng = np.random.default_rng(0)
xn = x + 0.3 * rng.standard_normal(x.size)
res = emd(xn, t=t)
```

Result (seed 0; seeds 1 to 4 give the same picture): the clean signal had 3 IMFs
(18.3 %, 39.4 %, 0.0 % of the energy) and a residue of 42.4 %. With noise there are
**7 IMFs** (6 for seeds 1 to 4), with energies 2.1, 19.1, 40.1, 8.4, 0.3, 0.2, 0.2 %
and a residue of 39.3 %.

* IMF1 is now pure noise: median IF 31 Hz, negative 12 % of the time.
* The 8 Hz tone has moved to **IMF2** (correlation 0.952 with component 1), and the
  chirp has moved to **IMF3** (correlation 0.892). The indices shifted, so the IF of
  "IMF2" must not be compared with the chirp (its RMS error against $`1+0.04t`$ would
  be 7.1 Hz); the exercise text refers to the IMF that carries the chirp.
* Part of the chirp leaks into IMF4 (correlation 0.233 with the chirp): mode mixing.
  The IF of IMF3 against the true chirp has RMS error 1.37 Hz (1.5 to 1.6 Hz for
  seeds 1 to 4), against 0.015 Hz without noise.
* The residue still matches the trend (correlation 0.991).

So noise adds extra IMFs, moves the real components to higher indices, and makes the
IF of the chirp IMF about 90 times worse in RMS error. This is the problem that
EEMD and CEEMDAN address.

### Exercise 5

*Interpretation.* The IMF is $`x=A\cos\theta`$ with amplitude $`A>0`$ and a strictly
increasing continuous phase $`\theta`$ (the angle of the analytic signal). Over
$`[0,T]`$ the number of cycles is $`\Delta\theta/2\pi`$ with $`\Delta\theta=\theta(T)-\theta(0)`$.
Let $`N`$ be the number of zero crossings. The claim holds *to within half a cycle*; it
is exact when the record starts and ends at extrema (for example 48 crossings
and 24 cycles in signal A).

*Proof.* Since $`A>0`$, $`x(t)=0`$ exactly when $`\cos\theta(t)=0`$, that is when
$`\theta(t)\in\{\pi/2+k\pi:k\in\mathbb Z\}`$. Because $`\theta`$ is continuous and strictly
increasing, it takes each value of this lattice at most once, and each such value is
taken exactly once if it lies inside $`(\theta(0),\theta(T))`$. At such a time $`\cos\theta`$
changes sign (it has a simple zero there and $`\theta`$ passes through it), so every one
is a genuine crossing. Hence $`N`$ equals the number of lattice points of
$`\pi/2+\pi\mathbb Z`$ in the interval $`(\theta(0),\theta(T))`$ of length $`\Delta\theta`$.
Consecutive lattice points are $`\pi`$ apart, so an open interval of length $`\Delta\theta`$
contains at least $`\lceil\Delta\theta/\pi\rceil-1`$ and at most $`\lfloor\Delta\theta/\pi\rfloor+1`$ of them, so

```math
\left|N-\frac{\Delta\theta}{\pi}\right|\le1
\quad\Longrightarrow\quad
\left|\frac{\Delta\theta}{2\pi}-\frac{N}{2}\right|\le\frac12 .
```

The number of cycles therefore equals $`N/2`$ up to at most half a cycle. The bound is
attained when $`\Delta\theta=k\pi`$ and both endpoints are zero crossings: the open
interval then contains $`k-1`$ lattice points. $`N/2`$ equals the number of cycles exactly
when $`\Delta\theta`$ is a multiple of $`\pi`$ and neither endpoint is a zero crossing
(for example both endpoints are extrema, $`\theta(0)=k\pi`$, $`\theta(T)=k'\pi`$): the open
interval then contains exactly $`\Delta\theta/\pi`$ lattice points, so $`N=\Delta\theta/\pi`$. $`\blacksquare`$

Without monotone phase the argument fails: a backward loop makes $`\theta`$ revisit
lattice values, so zero crossings are counted more than once per net cycle (signal C).

## 11. References

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* G. Rilling, P. Flandrin, P. Gonçalvès, "On empirical mode decomposition and its algorithms," *IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing (NSIP-03)*, Grado, Italy, June 2003.
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
