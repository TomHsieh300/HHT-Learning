# HHT on Real Data: the mHz QPO of 4U 1636-53

> *Does the method survive contact with photons?* The other tutorials decompose signals whose answer is known. This one
> takes four XMM-Newton observations of the neutron star 4U 1636-53, goes from the arrival times of the photons to the
> instantaneous frequency and the folded profile of its ~8 mHz oscillation, and measures which parts of the result can be trusted.

Companion code: [`docs/_mhz_qpo.py`](_mhz_qpo.py) (the analysis), [`docs/demo_real_qpo.py`](demo_real_qpo.py) (every number and
figure of Sections 1 to 9), [`docs/xmm_lightcurves.py`](xmm_lightcurves.py) (event files to light curves),
[`docs/solutions/real_qpo.py`](solutions/real_qpo.py) (the solutions) and [`tests/test_mhz_qpo.py`](../tests/test_mhz_qpo.py).
The light curves are in the repository ([docs/data](data/README.md)), so nothing has to be downloaded.
Prerequisites: [Ensemble EMD](ensemble_emd.md), [IF in the HHT literature](huang_instantaneous_frequency.md) (the normalised Hilbert
transform) and [Fourier analysis](fourier_analysis.md).
Translation: [繁體中文](real_mhz_qpo.zh-TW.md).

---

## 1. The source, the data and the question

4U 1636-53 is a neutron star that accretes from a companion. The accreted fuel burns on its surface, now and then in a
type-I X-ray burst that lasts about a minute. Before some bursts the count rate oscillates with a period near 125 s, a
**quasi-periodic oscillation (QPO)** at about 8 mHz, which is attributed to marginally stable burning. Its frequency is not
constant, so a phase cannot be assigned by folding on a period. Hsieh & Chou (2020) used the HHT to follow the frequency and to
define a phase, and the steps below follow that paper.

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| observation | 0500350301 | 0500350401 | 0606070101 | 0606070301 |
| length | 30 638 s | 38 643 s | 23 735 s | 40 837 s |
| burst at | 5422 s | 34 639 s | 17 319 s | 11 953 s |
| segment analysed | 0-5420 s | 18 288-34 628 s | 3996-17 313 s | 0-11 949 s |
| mean rate (counts/s) | 414.9 | 547.3 | 470.8 | 428.4 |
| Poisson standard deviation of a bin | 17.6 | 20.3 | 18.8 | 17.9 |

Times are measured from the first photon. Every segment ends just before the burst, and in Obs2 and Obs3 it starts after a gap in
the data, because the EMD wants a continuous light curve. The segments have the lengths given in Table 1 of the paper.

## 2. From photons to a light curve

The light curves are in the repository, so this section can be read without running anything. It shows how to make them from the photons.

### Download the event files

An **event file** is a table with one row per detected photon. Those of XMM-Newton are public in the HEASARC archive, without a login. The four files
take 1.7 GB, too much for the repository. From the root of the repository:

```powershell
mkdir events
cd events
$base = "https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0"
curl.exe -O "$base/0500350301/PPS/P0500350301PNS003TIEVLI0000.FTZ"
curl.exe -O "$base/0500350401/PPS/P0500350401PNS003TIEVLI0000.FTZ"
curl.exe -O "$base/0606070101/PPS/P0606070101PNS001TIEVLI0000.FTZ"
curl.exe -O "$base/0606070301/PPS/P0606070301PNS001TIEVLI0000.FTZ"
Get-FileHash *.FTZ -Algorithm SHA256
cd ..
```

On Linux and macOS use `curl` instead of `curl.exe`, `base=...` without the `$` and the spaces, and `sha256sum *.FTZ` (macOS: `shasum -a 256 *.FTZ`). The checksums must
be those in [docs/data/README.md](data/README.md); the archive reprocesses its data from time to time, and another version gives slightly different counts.

The name says what is inside: `P`, the ten digits of the observation, `PN` for the EPIC-pn camera, `S003` for the exposure, `TIEVLI` for the event list of the
timing mode. `.FTZ` is a gzipped FITS file, which astropy reads as it is:

```python
from astropy.io import fits

with fits.open("events/P0500350301PNS003TIEVLI0000.FTZ") as h:
    print(h["EVENTS"].columns.names)
    print(h["EVENTS"].header["MJDREF"], h["EVENTS"].header["TIMESYS"])    # 50814.0 TT
```

Four columns are used: `TIME` (seconds from MJDREF), `RAWX` (detector column), `PI` (photon energy in eV) and `PATTERN` (how many pixels
the photon hit, and in what arrangement). The files are the pipeline products of the archive, so the calibration is already applied, and the XMM-Newton software (SAS) is not needed.

### Process them

```powershell
pip install astropy
python docs/xmm_lightcurves.py events
```

It takes about a minute, writes `docs/data/4u1636_lightcurves.npz` and prints

```text
obs1: 22979 bins, start MJD(TDB) 54371.65535, delay -138.16 s to -140.60 s
obs2: 28983 bins, start MJD(TDB) 54523.17750, delay -65.48 s to -62.21 s
obs3: 17802 bins, start MJD(TDB) 54904.63383, delay 54.39 s to 56.40 s
obs4: 30628 bins, start MJD(TDB) 55079.08237, delay 28.50 s to 25.07 s
```

[`xmm_lightcurves.py`](xmm_lightcurves.py) does four things.

1. **Select.** Single and double events (PATTERN ≤ 4) of 0.8 to 11 keV, in the ten neighbouring detector columns with the most counts.
2. **Correct to the barycentre.** The Earth moves around the Sun, so the light arrives up to 499 s earlier or later
   than at the solar-system barycentre. With $`\mathbf r`$ the position of the Earth relative to the barycentre and
   $`\hat{\mathbf n}`$ the direction of the source,

```math
t_{\rm b} = t + \frac{\mathbf r(t)\cdot\hat{\mathbf n}}{c} + (\mathrm{TDB}-\mathrm{TT}).
```

3. **Bin** the corrected times to 4/3 s.
4. **Bin again** from starts 1/6, 2/6, ... 5/6 of a bin later. Section 8 needs these.

The order matters: the correction is applied to every photon *before* the binning. Correcting the times of finished bins instead would leave them unevenly
spaced. For another source, change `FILES` in the script; the position is read from the header of the file.

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| correction at the start | −138.2 s | −65.5 s | +54.4 s | +28.5 s |
| its change over the observation | −2.4 s | +3.3 s | +2.0 s | −3.4 s |

The offset matters when the time of an event is compared with another observatory. For the frequency only the *change* matters, and
it is a part in 10⁴ (Exercise 1). The correction here is that of the Earth's centre. The satellite is up to
about 0.4 light seconds away from it, which only its orbit file can correct.

Bins with less than 0.7 of the median rate are telemetry dropouts. The segments have a handful, and they are filled by linear interpolation.

## 3. Where is the oscillation? The dynamic periodogram

The HHT has no significance test of its own, so the search is done with a periodogram: Lomb-Scargle in windows of 1130 s, about
nine cycles, moved by 100 s. Normalised by the variance, white noise exceeds a power $`P`$ at a given frequency with probability
$`e^{-P}`$.

![Dynamic Lomb-Scargle periodograms of the four observations](figures/real_qpo_dynamic.png)

The dashed line is the burst, the white bars are the segments.

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| frequency, first / last 1000 s (mHz) | 9.9 / 8.5 | 8.3 / 7.1 | 6.9 / 7.3 | 8.7 / 6.6 |
| power, median / highest | 41 / 60 | 24 / 57 | 24 / 51 | 46 / 72 |
| after the burst, median / highest | 4 / 8 | 3 / 7 | 4 / 8 | 4 / 9 |

* The oscillation is there before the burst and gone after it.
* Its frequency falls towards the burst in Obs1, Obs2 and Obs4 and does not in Obs3, as the paper reports.
* A weaker track runs at twice the frequency, clearest in Obs4: the oscillation is **not a sinusoid**.
* In Obs1 and Obs4 an oscillation comes back at the end of the observation. Section 9 looks at it.

## 4. The decomposition

A window of 1130 s cannot resolve a change within it. The HHT gives a frequency at every sample. The recipe of the paper:

1. Decompose the segment by CEEMD, then apply the post-processing EMD ([Ensemble EMD](ensemble_emd.md), Section 8).
2. Take the IMF that holds the QPO.
3. Apply the **normalised** Hilbert transform: divide the IMF by the envelope of the maxima of its absolute value, and take the
   phase of the analytic signal of the quotient. The envelope is the amplitude, the derivative of the phase the frequency.
4. Repeat 1000 times with different added noise. The mean over the repeats is the result, the standard deviation is its scatter.
5. Keep the samples whose amplitude is above the time average of the 3σ lower limit (mean minus three scatters).

### Which IMF?

On noise, EMD acts as a bank of filters an octave apart, and the paper estimates the time scale of the $`k`$-th IMF as
$`3\cdot2^{k-1}`$ bins. That gives 128 s for the sixth, the period of the QPO. Whether this happens depends on the **stopping rule**, which the paper does
not state:

| | sifts per IMF | the QPO is in |
|---|---|---|
| fixed number | 10 | c6 |
| default of this package | until the change is small | c5 |

More sifts make the band of an IMF narrower, neighbouring IMFs lie closer together in frequency, and one more is needed to get down to the QPO (Exercise 3). Ten sifts are used in Sections 5 to 8, with
added noise of 0.2 of the standard deviation and 10 noise draws per CEEMD. This is an assumption chosen because it gives c6.
It follows that finding the QPO in c6 is not evidence for anything. The number of the IMF is a label; its frequency is what identifies it.

## 5. Result

![Instantaneous frequency and folded profile of the four observations](figures/real_qpo_hht.png)

Top: the instantaneous frequency of the samples above the threshold, coloured by amplitude, with the periodogram in red. Bottom: the light curve folded on the phase
of the IMF, in 20 bins, two cycles drawn.

| 1000 repeats | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| QPO in c6 | 1000 | 1000 | 993 | 1000 |
| mean amplitude (counts/s) | 8.7 | 8.5 | 8.2 | 9.5 |
| mean 3σ lower limit | 5.6 | 5.5 | 3.6 | 5.8 |
| time above it | 86% | 82% | 91% | 87% |
| median frequency, HHT / periodogram (mHz) | 8.70 / 9.05 | 7.82 / 7.67 | 7.78 / 6.95 | 7.40 / 7.00 |
| rms difference per sample (mHz) | 1.81 | 1.31 | 2.40 | 1.54 |
| folded profile, peak to peak (counts/s) | 23.2 | 22.6 | 21.6 | 25.0 |

The noise of one bin is about twice the amplitude of the QPO, so in the units of the
[real-time tutorial](realtime_hht.md) these data have $`\sigma/a\approx2`$.

The profile rises faster than it decays, in all four observations. This is not visible in the IMF, which is nearly a sinusoid: the
*original* light curve is folded, and the IMF only supplies the phase. The harmonic that makes the profile asymmetric is in another IMF.

The three questions that follow decide how much of this can be used: what would noise give, how large is the error, and what else changes the answer?

## 6. What does noise alone give?

EMD always returns IMFs, so an IMF in the band is not a detection. The same pipeline is run on 20 records of Poisson counts with the mean rate of
each segment, and on the quiet data after the burst.

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| amplitude of the QPO | 8.7 | 8.5 | 8.2 | 9.5 |
| Poisson noise, mean / highest record | 3.0 / 3.4 | 2.9 / 3.7 | 2.3 / 2.6 | 2.2 / 2.4 |
| quiet data | 3.0 | 3.6 | 2.7 | 2.3 |
| noise time above **its own** 3σ limit | 94% | 100% | 98% | 99% |
| noise time above the limit of the QPO | 5% | 4% | 11% | 0% |
| quiet time above the limit of the QPO | 4% | 7% | 21% | 0% |

The QPO is more than twice as large as the largest of the 20 noise records in every observation. The fourth row is the important one: **the 3σ
lower limit does not reject noise**. It asks whether an amplitude is reproducible when more noise is added, and the amplitude of an IMF of pure noise is.
A threshold with a known false-alarm rate has to come from simulated noise.

Folding noise on its own HHT phase also gives a profile, 6 to 8 counts/s from peak to peak on average, because the phase was chosen to follow the data. The
profiles of Section 5 are about three to four times larger.

## 7. How large is the error?

The true frequency of the star is not known, that of a simulation is. QPOs with the measured frequency track and profile and a random phase are
put into Poisson counts and analysed the same way.

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| bias (mHz) | −0.37 | +0.03 | +0.36 | +0.11 |
| rms error per sample (mHz) | 1.16 | 1.27 | 1.57 | 1.19 |
| truth within 1 / 3 scatters | 48% / 83% | 41% / 78% | 41% / 78% | 42% / 78% |
| folded peak to peak, found / injected | 22.0 / 23.2 | 22.3 / 22.6 | 20.7 / 21.6 | 24.5 / 25.0 |

* The error of a single sample is 1.2 to 1.6 mHz. That is most of the rms difference from the periodogram in Section 5 (1.3 to 2.4 mHz), so
  the fast swings in the figure are mainly what noise produces, and must not be read as changes in the star.
* **The scatter over the repeats is not an error bar.** A Gaussian error would lie within one scatter 68% and within three 99.7% of the time.
  The repeats all start from the same photons, so what the photon noise did to the light curve is common to all of them.
* The profile is the robust product: its height comes out within 6%.

## 8. A test that needs no simulation: move the bins

The light curve is the photons *and* a choice of where the first bin starts. Moving the bins by a fraction of 4/3 s changes nothing about the star.

| six starts, 60 repeats each | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| mean 3σ lower limit | 4.5-5.9 | 4.5-5.6 | 3.4-5.0 | 4.3-6.0 |
| median frequency (mHz) | 8.46-8.90 | 7.75-7.86 | 7.35-7.61 | 7.33-7.58 |
| frequency of one sample, spread between starts (mHz) | 0.96 | 0.94 | 1.29 | 1.17 |
| the same, scatter over the repeats | 0.96 | 0.77 | 1.03 | 0.87 |
| profile, peak to peak | 23.5-24.8 | 20.8-22.9 | 20.4-23.4 | 23.2-25.1 |
| rms difference from the periodogram, one start (mHz) | 1.44 | 1.28 | 1.94 | 1.48 |
| the same, mean of the six | 1.14 | 0.95 | 1.54 | 1.03 |

The frequency of a sample changes by as much as the repeats scatter, or more, and the 3σ limit moves by up to 1.7 counts/s. The paper
quotes about 6 counts/s, at the top of these ranges, so a different limit does not by itself mean a different method. The reason is the
photon noise: half a bin of shift replaces half of the photons in every bin (Exercise 4), and the EMD, which is not linear, follows the
new extrema.

Two practical consequences: quote the threshold with the binning that produced it, and average over the starts, which brings the frequency 21 to 30% closer to the periodogram at no cost
in data.

## 9. The oscillation that comes back

In Obs1 the power rises again 20.6 ks after the burst, in Obs4 about 25 ks after it, and both observations end with the QPO still on. The paper does not list these intervals.
In Obs4 the telemetry has many dropouts before 37.3 ks, so the segment starts there and the QPO may have come back earlier.

The frequency is 9 to 10 mHz, higher than most of the time before the burst, and this breaks the recipe: with ten sifts it lies between c5 and c6,
and the QPO is split. The setting is therefore chosen again, on **injections**, not on the agreement with the data:

| bias / rms error (mHz) | Obs1 late | Obs4 late |
|---|---|---|
| 10 sifts, noise 0.2 | −1.17 / 2.05 | −0.79 / 1.71 |
| default rule, noise 0.2 | −0.57 / 1.86 | −0.29 / 1.34 |
| default rule, noise 1.0 | −0.05 / 1.04 | +0.05 / 0.99 |

The last one is used for the late segments and, to compare like with like, again for the segments before the burst.

| default rule, noise 1.0, 1000 repeats | Obs1 | Obs1 late | Obs4 | Obs4 late |
|---|---|---|---|---|
| segment (s) | 0-5420 | 26 065-30 635 | 0-11 949 | 37 305-40 834 |
| highest periodogram power | 60 | 85 | 72 | 37 |
| median frequency, HHT / periodogram (mHz) | 9.15 / 9.05 | 9.72 / 10.06 | 7.61 / 7.00 | 9.27 / 9.40 |
| amplitude (counts/s) | 8.7 | 8.0 | 9.6 | 7.1 |
| Poisson noise: mean amplitude, 95% level | 3.0, 6.0 | 3.1, 5.7 | 2.5, 4.5 | 3.3, 6.0 |
| QPO time above the 95% level | 85% | 71% | 96% | 66% |
| folded profile, peak to peak | 23.7 | 23.2 | 26.0 | 20.3 |

![Folded profiles before the burst and after the quiet interval](figures/real_qpo_late.png)

The late oscillation has the same asymmetric profile and a similar amplitude, so it is the same kind of QPO. A return some 20 ks after a burst would fit a layer of fuel that
has to be built up again before the next one. Two cases, neither followed to a burst, do not show that.

## 10. What to take from this

| result | verdict |
|---|---|
| there is an oscillation, and when | from the periodogram, beyond doubt |
| the drift of its frequency over thousands of seconds | from the periodogram, and from the HHT after averaging |
| the frequency at one sample | ±1.2 to 1.6 mHz, whatever the scatter over the repeats says |
| the phase and the folded profile | reliable; this is what the HHT adds |
| the number of the IMF, the 3σ limit | depend on the stopping rule and on the binning |

A checklist for another source: find the signal with a periodogram; check that it lies well inside one IMF, on injections; take the threshold from
simulated noise; take the error from injections; move the bins.

### Limits

The added noise, the number of draws and the stopping rule of the paper are not known, and its code is not the code used here. The null is Poisson
noise and one stretch of quiet data per observation, not a red-noise model. The barycentric correction leaves out the orbit of the satellite. The paper
goes on to fit the X-ray spectrum in each phase bin; that needs the XMM-Newton software and a background observation, and is not done here.

## 11. Exercises

1. The correction of Obs4 changes by −3.4 s over 40.8 ks. By how much does that change a frequency of 8 mHz? What part of a cycle are the 0.4 s of the
   satellite's orbit?
2. For a sinusoid of amplitude $`A`$ in $`n`$ samples of variance $`s^2`$ the Lomb-Scargle power is about $`nA^2/(4s^2)`$. Use the median power of Obs1 (41) and
   Obs4 (46) to estimate the amplitude, and compare with Section 5.
3. The rule $`3\cdot2^{k-1}`$ bins puts c5 at 15.6 mHz and c6 at 7.8 mHz. Between which two components does a QPO at 10 mHz
   fall? Why does the default stopping rule put the QPO of Obs1 in c5?
4. The bins are moved by a fraction $`s`$ of a bin. For Poisson noise, what is the correlation between the two light curves, and the rms of their difference?
5. Estimate the error of a phase bin of Obs1 and Obs2 from the number of samples. Why are the errors in the figure a little larger?
6. The limit of Section 4 passes 94 to 100% of pure noise. Why do 1000 repeats instead of 100 not help?

## 12. Solutions

**Exercise 1.** The relative change of the period is $`-3.4/40837=-8.4\times10^{-5}`$, so 8 mHz becomes 8.0007 mHz, less than a thousandth of the error
of a sample. 0.4 s is 0.32% of a cycle of 125 s; a phase bin is 5%.

**Exercise 2.** $`A=\sqrt{4s^2P/n}`$ with $`n=847`$. Obs1: $`s^2=390`$ gives 8.7 counts/s. Obs4: $`s^2=412`$ gives 9.5 counts/s. Both agree with the mean amplitude of
the IMF, 8.7 and 9.5. Noise reaches a power of 9 at a given frequency with a probability of $`1.2\times10^{-4}`$, and the quiet data, 26 to 179 overlapping windows each, reach 7 to 9.

**Exercise 3.** Between c5 (15.6) and c6 (7.8 mHz), nearer to c6. In one CEEMD of Obs1 with 10 sifts the zero-crossing rates of c4 to c7 are 35.9, 18.2, 8.2 and 4.6 mHz; with
the default rule 19.6, 8.8, 4.2 and 1.9 mHz. In one EMD of Obs1 the default
rule sifts an IMF only 2 to 4 times, and neighbouring IMFs are further apart (a factor of 2.1 to 2.5 against 1.8 to 2.2), so the fifth is already at the QPO.

**Exercise 4.** The two bins share the fraction $`1-s`$ of their photons, so the correlation of the noise is $`1-s`$, and with $`\sigma`$ the standard deviation of a bin the
difference has an rms of $`\sigma\sqrt{2s}`$. On the quiet data of Obs1 the rms is 10.2, 17.8 and 22.9 counts/s for $`s`$ of 1/6, 3/6 and 5/6 (expected 10.1, 17.5, 22.6). The
correlations are 0.88, 0.65 and 0.42, above the expected 0.83, 0.50 and 0.17, because slow changes of the source are the same in both light curves.

**Exercise 5.** Obs1 has 203 samples per bin and Obs2 613, so Poisson noise gives $`17.6/\sqrt{203}=1.24`$ and $`20.3/\sqrt{613}=0.82`$ counts/s. The figure has
1.4 and 1.0: some samples are below the threshold and not used, and the oscillation differs from cycle to cycle, which adds to the scatter in a bin.

**Exercise 6.** More repeats give a better estimate of the mean and of the scatter, not a smaller scatter. For noise as for signal the added noise changes the IMF only a little, because it
is averaged over the draws. The limit is therefore always just below the typical amplitude, whatever that is.

## 13. References

* Hsieh, H.-E. & Chou, Y. (2020), *Phase-resolved analyses of mHz quasi-periodic oscillations in 4U 1636-53 using Hilbert-Huang transform*, ApJ,
  [arXiv:2008.09321](https://arxiv.org/abs/2008.09321). The recipe of Section 4.
* Huang, N. E. et al. (2009), *On instantaneous frequency*, Adv. Adapt. Data Anal. 1, 177. The normalised Hilbert transform.
* Scargle, J. D. (1982), *Studies in astronomical time series analysis. II*, ApJ 263, 835. The periodogram of Section 3.
* Su, Y.-H., Chou, Y., Hu, C.-P. & Yang, T.-C. (2015), *Characterizing intermittency of 4-Hz quasi-periodic oscillation in XTE J1550-564 using
  Hilbert-Huang transform*, ApJ 815, 74, [arXiv:1510.09122](https://arxiv.org/abs/1510.09122). The confidence limits.
* Yeh, J.-R., Shieh, J.-S. & Huang, N. E. (2010), *Complementary ensemble empirical mode decomposition*, Adv. Adapt. Data Anal. 2, 135.
