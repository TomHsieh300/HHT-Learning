# What Is an IMF, and Why Can We Take Its Instantaneous Frequency?

*A from-scratch tutorial for the `hht` package, built around worked examples.*
*繁體中文版：[imf.zh-TW.md](imf.zh-TW.md)*
*Related: [why_emd_gives_frequency.md](why_emd_gives_frequency.md) · [hilbert_transform.md](hilbert_transform.md) · [instantaneous_frequency.md](instantaneous_frequency.md)*

Every number and figure comes from [`demo_imf.py`](demo_imf.py):

```powershell
python docs/demo_imf.py
```

This tutorial answers three questions, in this order:

1. **What is an IMF?** (Sections 1–2: the definition, then four signals you can check by eye.)
2. **Why can a signal be split into several IMFs, and what do they mean?** (Sections 3–5.)
3. **Why does an IMF, and only an IMF, give a trustworthy instantaneous frequency
   after a Hilbert transform?** (Sections 2 and 6.)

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

The IF column is the punchline. **When the two conditions fail, the instantaneous
frequency is garbage; when they hold, it is clean.** Section 6 explains why,
geometrically.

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
it has fewer than 3 extrema (it is monotone): that is the **residue**, the trend.

*A caution about "can't go on forever":* this is a property you observe, not
a theorem. A smooth remainder whose envelopes coincide with itself can make the
sifting return ~0 every time; an implementation without a guard loops forever.
We hit exactly this and fixed it (the `emd` commit "stop decomposing when sifting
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

**What you cannot conclude from this.** We know the truth only because we built
it. With real data there is no truth, and the decomposition is *one valid answer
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

## 6. Why an IMF, and only an IMF, can be Hilbert-transformed into a frequency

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

So the two IMF conditions are not bookkeeping; they are the **geometric
requirement that $`z(t)`$ circles the origin once per oscillation without back-tracking**.
When that holds, the phase is monotone, and its derivative is a legitimate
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
conditions. **That is the entire reason HHT is "EMD, then Hilbert".**

---

## 7. Where this reasoning stops holding

* **The conditions are necessary, not sufficient.** An IMF can still have a bad
  IF if its frequency modulation is so strong that part of its spectrum lies at
  negative frequency (error floor measured in the instantaneous-frequency
  tutorial), or if the amplitude gets close to zero (spikes).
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
   the IMFs and the IF of IMF2 change? (This previews the noise-assisted methods.)
5. Prove that for an IMF with a monotone phase, the number of cycles equals
   half the number of zero crossings.

## 10. References (checked against published records)

Every entry below was checked against a publisher, index or library record; the notes say where a detail could not be confirmed.

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* G. Rilling, P. Flandrin, P. Gonçalvès, "On empirical mode decomposition and its algorithms," *IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing (NSIP-03)*, Grado, Italy, June 2003.
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
