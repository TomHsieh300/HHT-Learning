"""Numerical experiments for the Hilbert-transform and instantaneous-frequency
tutorials (docs/hilbert_transform*.md, docs/instantaneous_frequency*.md).

Run:  python docs/demo_hilbert_if.py
Writes figures to docs/figures/ and prints the numbers quoted in the text.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, hilbert, instantaneous_frequency  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


# ----------------------------------------------------------------- helpers
def fir_hilbert(x: np.ndarray, taps: int) -> np.ndarray:
    """Windowed type-III FIR Hilbert transformer (odd length, zero phase after
    compensating the (taps-1)/2 sample delay via 'same' convolution)."""
    m = (taps - 1) // 2
    n = np.arange(-m, m + 1)
    h = np.zeros(taps)
    odd = n % 2 != 0
    h[odd] = 2.0 / (np.pi * n[odd])
    h *= np.hamming(taps)
    return np.convolve(x, h, mode="same")


def desa2(x: np.ndarray, fs: float) -> np.ndarray:
    """Teager-Kaiser energy operator, DESA-2 frequency estimate (Hz)."""
    def psi(v):
        return v[1:-1] ** 2 - v[:-2] * v[2:]

    y = x[2:] - x[:-2]  # y[k] = x[k+2] - x[k], centred on n = k+1
    px = psi(x)  # centred on n = 1..N-2  (index k <-> n = k+1)
    py = psi(y)  # centred on y index 1..  (k <-> n = k+2)
    # align: px at n  <->  py at n  : px[k] is n=k+1 ; py[j] is n=j+2
    px_al = px[1 : 1 + py.size]
    with np.errstate(divide="ignore", invalid="ignore"):
        arg = 1.0 - py / (2.0 * px_al)
    out = np.full(x.size, np.nan)
    om = 0.5 * np.arccos(np.clip(arg, -1.0, 1.0))
    out[2 : 2 + om.size] = om * fs / (2 * np.pi)
    return out


def lag_if(x: np.ndarray, fs: float, lag: int) -> np.ndarray:
    """Phase difference over +-lag samples."""
    ph = np.unwrap(np.angle(analytic_signal(x)))
    out = np.full(x.size, np.nan)
    out[lag:-lag] = (ph[2 * lag :] - ph[: -2 * lag]) / (2 * lag) * fs / (2 * np.pi)
    return out


# =============================================================== H1
def h1_basic_properties():
    rng = np.random.default_rng(0)
    x = rng.standard_normal(1024)
    x -= x.mean()  # H kills DC, so H^2 = -I only on zero-mean signals
    err_h2 = np.max(np.abs(hilbert(hilbert(x)) + x))
    n = 1000
    t = np.arange(n) / n
    err_cs = np.max(np.abs(hilbert(np.cos(2 * np.pi * 5 * t)) - np.sin(2 * np.pi * 5 * t)))
    err_sc = np.max(np.abs(hilbert(np.sin(2 * np.pi * 5 * t)) + np.cos(2 * np.pi * 5 * t)))
    nyq = np.max(np.abs(hilbert((-1.0) ** np.arange(64))))
    dc = np.max(np.abs(hilbert(np.full(64, 3.0))))
    print("== H1: basic properties")
    print(f"   max|H[H[x]] + x|  (zero-mean noise) = {err_h2:.2e}")
    print(f"   max|H[cos]-sin| = {err_cs:.2e}, max|H[sin]+cos| = {err_sc:.2e}")
    print(f"   H[(-1)^n] max = {nyq:.2e} (Nyquist), H[const] max = {dc:.2e} (DC)")


# =============================================================== H2
def h2_edge_and_fir():
    fs, n = 100.0, 1000
    t = np.arange(n) / fs
    f0 = 5.25  # NOT an integer number of cycles in the record
    x = np.cos(2 * np.pi * f0 * t)
    err = np.abs(hilbert(x) - np.sin(2 * np.pi * f0 * t))
    edges = [0, 10, 25, 50, 100, 250, 500]
    e_win = []
    print("== H2a: edge effect, 5.25 Hz tone (52.5 cycles), FFT Hilbert; max |error| in windows")
    print("        (x[0]=1, x[-1]=-0.95: the periodic wrap has a jump of 1.95)")
    for lo, hi in zip(edges[:-1], edges[1:]):
        e = max(err[lo:hi].max(), err[n - hi : n - lo].max())  # either end
        e_win.append(e)
        print(f"   samples {lo:3d}..{hi:3d} from an end: max |error| = {e:.4f}")
    dists = np.array(edges[1:])
    e_start = np.array(e_win)

    freqs = np.array([1.0, 2.0, 5.0, 10.0, 20.0, 35.0, 45.0, 48.0])
    taps_list = [31, 101, 301]
    n2 = 2000
    t2 = np.arange(n2) / fs
    table = {}
    print("== H2b: windowed FIR Hilbert vs ideal, max error in the interior (fs=100)")
    print("   taps  delay(samples) | " + " ".join(f"{f:6.1f}Hz" for f in freqs))
    for taps in taps_list:
        m = (taps - 1) // 2
        row = []
        for f in freqs:
            x2 = np.cos(2 * np.pi * f * t2)
            y = fir_hilbert(x2, taps)
            core = slice(m + 50, -(m + 50))
            row.append(np.max(np.abs(y[core] - np.sin(2 * np.pi * f * t2)[core])))
        table[taps] = row
        print(f"   {taps:4d}  {m:6d}         | " + " ".join(f"{e:8.4f}" for e in row))

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    ax[0].loglog(dists, e_start, "o-")
    ax[0].set_xlabel("distance from the nearer end of the record (samples)")
    ax[0].set_ylabel("|H[x] - sin|")
    ax[0].set_title("FFT Hilbert end effect (non-integer cycles)")
    for taps in taps_list:
        ax[1].semilogy(freqs, table[taps], "o-", label=f"{taps} taps")
    ax[1].set_xlabel("tone frequency (Hz), Nyquist = 50")
    ax[1].set_ylabel("max error")
    ax[1].set_title("FIR Hilbert: accurate only mid-band")
    ax[1].legend()
    fig.savefig(OUT / "hilbert_edge_and_fir.png", dpi=130)
    plt.close(fig)


# =============================================================== H3
def h3_bedrosian():
    fs, T = 100.0, 10.0
    t = np.arange(0, T, 1 / fs)
    f0 = 20.0
    omegas = np.array([2, 5, 10, 15, 19, 20, 22, 25, 30, 40])
    errs = []
    for om in omegas:
        a = 1.0 + 0.5 * np.cos(2 * np.pi * om * t)
        x = a * np.cos(2 * np.pi * f0 * t)
        errs.append(np.max(np.abs(hilbert(x) - a * np.sin(2 * np.pi * f0 * t))))
    print("== H3: Bedrosian, x=(1+0.5cos(2 pi W t))cos(2 pi 20 t); max|H[x] - a sin|")
    for om, e in zip(omegas, errs):
        print(f"   W={om:4.0f} Hz  error = {e:.3e}")
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    ax.semilogy(omegas / f0, np.maximum(errs, 1e-17), "o-")
    ax.axvline(1.0, color="r", ls="--", lw=1, label="W = carrier")
    ax.set_xlabel("envelope frequency W / carrier frequency")
    ax.set_ylabel("max |H[a cos] - a sin|")
    ax.set_title("Bedrosian: exact only if spectra do not overlap")
    ax.legend()
    fig.savefig(OUT / "hilbert_bedrosian.png", dpi=130)
    plt.close(fig)


# =============================================================== I1
def i1_two_component_exact():
    fs, T = 100.0, 10.0
    t = np.arange(0, T, 1 / fs)
    w1, w2 = 2 * np.pi * 10, 2 * np.pi * 1
    a1, a2 = 1.0, 2.0
    x = a1 * np.cos(w1 * t) + a2 * np.cos(w2 * t)
    f_num = instantaneous_frequency(x, fs).frequency
    z = analytic_signal(x)
    w = 2 * np.pi * np.fft.fftfreq(x.size, 1 / fs)
    zdot = np.fft.ifft(1j * w * np.fft.fft(z))
    f_spec = np.imag(np.conj(z) * zdot) / np.abs(z) ** 2 / (2 * np.pi)
    d = (w1 - w2) * t
    mod2 = a1**2 + a2**2 + 2 * a1 * a2 * np.cos(d)
    f_th = (a1**2 * w1 + a2**2 * w2 + a1 * a2 * (w1 + w2) * np.cos(d)) / mod2 / (2 * np.pi)
    core = slice(100, -100)
    print("== I1: exact IF of two tones, a1=1 a2=2 f1=10 f2=1")
    print(f"   closed form range {f_th.min():.2f}..{f_th.max():.2f} Hz; "
          f"phase-gradient estimate range {f_num[core].min():.2f}..{f_num[core].max():.2f}")
    print(f"   max|closed form - spectral derivative| = {np.max(np.abs(f_spec[core] - f_th[core])):.2e} Hz")
    print(f"   max|closed form - phase gradient|      = {np.max(np.abs(f_num[core] - f_th[core])):.3f} Hz")


# =============================================================== I2
def i2_equal_amplitude():
    fs, T = 100.0, 10.0
    t = np.arange(0, T, 1 / fs)
    f1, f2 = 12.0, 8.0
    x = np.cos(2 * np.pi * f1 * t) + np.cos(2 * np.pi * f2 * t)
    r = instantaneous_frequency(x, fs)
    core = slice(100, -100)
    f, a = r.frequency[core], r.amplitude[core]
    far = np.abs(f - 10.0) > 1.0
    print("== I2: equal amplitudes, 12 Hz + 8 Hz (beat), expected IF = mean 10 Hz")
    print(f"   median IF = {np.median(f):.3f}, plain mean = {f.mean():.3f}, "
          f"amplitude^2-weighted mean = {np.sum(a**2 * f) / np.sum(a**2):.3f}")
    print(f"   samples with |IF-10| > 1 Hz: {far.sum()} of {f.size}; "
          f"their mean amplitude = {a[far].mean():.3f} vs overall {a.mean():.3f}; "
          f"min IF {f.min():.1f}, max IF {f.max():.1f}")

    fig, ax = plt.subplots(3, 1, figsize=(9, 7), sharex=True, constrained_layout=True)
    ax[0].plot(t, x, lw=0.8)
    ax[0].set_ylabel("x")
    ax[1].plot(t, r.amplitude, lw=0.8)
    ax[1].set_ylabel("amplitude |z|")
    ax[2].plot(t, r.frequency, lw=0.8)
    ax[2].axhline(10.0, color="r", ls="--", lw=1)
    ax[2].set_ylim(-20, 40)
    ax[2].set_ylabel("IF (Hz)")
    ax[2].set_xlabel("time (s)")
    ax[2].set_xlim(0, 3)
    ax[0].set_title("Equal amplitudes: IF = 10 Hz, with spikes where |z| -> 0 (phase jumps by pi)")
    fig.savefig(OUT / "if_equal_amplitude.png", dpi=130)
    plt.close(fig)


# =============================================================== I3
def i3_estimators_vs_sampling():
    ppcs = np.array([4, 6, 8, 12, 16, 32, 64])
    f0 = 1.0
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True, sharey=True)
    for ax, eps in zip(axs, [0.4, 0.1]):
        res = {"phase gradient (module)": [], "analytic + spectral derivative": [],
               "DESA-2 (Teager)": []}
        for ppc in ppcs:
            fs = float(ppc)
            n = int(ppc * 64)
            t = np.arange(n) / fs
            x = np.cos(2 * np.pi * f0 * t + eps * np.sin(2 * np.pi * f0 * t))
            truth = f0 * (1 + eps * np.cos(2 * np.pi * f0 * t))
            core = slice(n // 8, -n // 8)
            f_grad = instantaneous_frequency(x, fs).frequency
            z = analytic_signal(x)
            w = 2 * np.pi * np.fft.fftfreq(n, 1 / fs)
            zdot = np.fft.ifft(1j * w * np.fft.fft(z))
            f_spec = np.imag(np.conj(z) * zdot) / np.abs(z) ** 2 / (2 * np.pi)
            f_teo = desa2(x, fs)
            res["phase gradient (module)"].append(np.nanmax(np.abs(f_grad[core] - truth[core])))
            res["analytic + spectral derivative"].append(np.nanmax(np.abs(f_spec[core] - truth[core])))
            res["DESA-2 (Teager)"].append(np.nanmax(np.abs(f_teo[core] - truth[core])))
        print(f"== I3: max IF error (Hz, f0=1) for cos(2 pi t + {eps} sin 2 pi t) vs samples/cycle")
        print("   samples/cycle: " + " ".join(f"{p:8d}" for p in ppcs))
        for k, v in res.items():
            print(f"   {k:34s}: " + " ".join(f"{e:8.4f}" for e in v))
        for k, v in res.items():
            ax.loglog(ppcs, v, "o-", label=k)
        ax.set_xlabel("samples per cycle")
        ax.set_title(f"modulation depth eps = {eps}")
    axs[0].set_ylabel("max |IF error| (units of f0)")
    axs[0].legend(fontsize=8)
    fig.savefig(OUT / "if_estimators.png", dpi=130)
    plt.close(fig)


# =============================================================== I4
def i4_noise_and_lag():
    rng = np.random.default_rng(3)
    fs, n = 1.0, 6000
    f0 = 1 / 125.0  # QPO-like: 125 samples per cycle (8 mHz at 1 sample/s)
    t = np.arange(n) / fs
    lags = [1, 5, 10, 20, 40]
    sigmas = [0.05, 0.1, 0.2, 0.3]
    seeds = range(20)
    print("== I4: std of IF (mHz) for a 8 mHz tone, 125 samples/cycle, white noise sigma; amp=1;"
          f" mean over {len(seeds)} noise realisations (seeds 0-{len(seeds) - 1})")
    print("   sigma | lag: " + " ".join(f"{L:7d}" for L in lags))
    store, means = {}, {}
    for s in sigmas:
        sd, mu = [], []
        for k in seeds:
            x = np.cos(2 * np.pi * f0 * t) + s * np.random.default_rng(k).standard_normal(n)
            fl = [lag_if(x, fs, L)[200:-200] for L in lags]
            sd.append([1e3 * np.nanstd(f) for f in fl])
            mu.append([1e3 * np.nanmean(f) for f in fl])
        store[s] = np.mean(sd, axis=0)
        means[s] = np.mean(mu, axis=0)
        print(f"   {s:5.2f} |      " + " ".join(f"{v:7.2f}" for v in store[s]))
    print("   formula fs sigma sqrt2 / (4 pi a L), mHz:")
    for s in sigmas:
        print(f"   {s:5.2f} |      " + " ".join(f"{1e3 * fs * s * np.sqrt(2) / (4 * np.pi * L):7.2f}" for L in lags))
    print("   mean IF (mHz, true 8.00):")
    for s in sigmas:
        print(f"   {s:5.2f} |      " + " ".join(f"{v:7.2f}" for v in means[s]))

    x = np.cos(2 * np.pi * f0 * t) + 0.1 * rng.standard_normal(n)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    ax[0].plot(t, 1e3 * lag_if(x, fs, 1), lw=0.5, label="lag 1 (np.gradient-like)")
    ax[0].plot(t, 1e3 * lag_if(x, fs, 40), lw=1.2, label="lag 40")
    ax[0].axhline(8.0, color="k", ls="--", lw=0.8)
    ax[0].set_ylim(-20, 40)
    ax[0].set_xlim(0, 3000)
    ax[0].set_xlabel("time (s)")
    ax[0].set_ylabel("IF (mHz)")
    ax[0].legend()
    ax[0].set_title("sigma = 0.1: noise vs lag")
    for s in sigmas:
        ax[1].loglog(lags, store[s], "o-", label=f"sigma {s}")
    ax[1].set_xlabel("lag L (samples)")
    ax[1].set_ylabel("std of IF (mHz)")
    ax[1].legend()
    ax[1].set_title("noise falls ~1/L; time resolution is ~2L samples")
    fig.savefig(OUT / "if_noise_lag.png", dpi=130)
    plt.close(fig)


# =============================================================== I5
def i5_zero_crossing_vs_hilbert():
    fs, T = 200.0, 20.0
    t = np.arange(0, T, 1 / fs)
    f_true = 2.0 + 0.2 * t
    x = np.cos(2 * np.pi * (2.0 * t + 0.1 * t**2))
    f_h = instantaneous_frequency(x, fs).frequency

    s = np.sign(x)
    idx = np.nonzero(s[:-1] * s[1:] < 0)[0]
    tz = t[idx] - x[idx] * (t[idx + 1] - t[idx]) / (x[idx + 1] - x[idx])  # linear interp
    f_zc = 1.0 / (2.0 * np.diff(tz))
    tm = 0.5 * (tz[1:] + tz[:-1])
    ftrue_m = 2.0 + 0.2 * tm
    ok = (tm > 1.0) & (tm < T - 1.0)
    core = slice(200, -200)
    print("== I5: linear chirp 2->6 Hz: Hilbert IF vs zero-crossing (half-cycle) frequency")
    print(f"   clean  Hilbert: {x.size - 400} values, max error {np.max(np.abs(f_h[core] - f_true[core])):.4f} Hz")
    print(f"   clean  zero-crossing: {ok.sum()} values, max error {np.max(np.abs(f_zc[ok] - ftrue_m[ok])):.4f} Hz")

    rng = np.random.default_rng(5)
    xn = x + 0.1 * rng.standard_normal(x.size)
    f_hn = instantaneous_frequency(xn, fs).frequency
    sn = np.sign(xn)
    idn = np.nonzero(sn[:-1] * sn[1:] < 0)[0]
    tzn = t[idn] - xn[idn] * (t[idn + 1] - t[idn]) / (xn[idn + 1] - xn[idn])
    fzn = 1.0 / (2.0 * np.diff(tzn))
    tmn = 0.5 * (tzn[1:] + tzn[:-1])
    okn = (tmn > 1.0) & (tmn < T - 1.0)
    rms_h = np.sqrt(np.mean((f_hn[core] - f_true[core]) ** 2))
    rms_z = np.sqrt(np.mean((fzn[okn] - (2.0 + 0.2 * tmn[okn])) ** 2))
    print(f"   noisy (sigma 0.1): crossings found {idn.size} vs {idx.size} clean; "
          f"RMS error Hilbert {rms_h:.3f} Hz, zero-crossing {rms_z:.3f} Hz, "
          f"median-filtered(11) Hilbert {np.sqrt(np.mean((np.array([np.median(f_hn[i-5:i+6]) for i in range(205, f_hn.size-205)]) - f_true[205:-205])**2)):.3f} Hz")


# =============================================================== I6
def i6_edge_effect_if():
    fs, n = 100.0, 1000
    t = np.arange(n) / fs
    f0 = 5.25
    x = np.cos(2 * np.pi * f0 * t)
    f = instantaneous_frequency(x, fs).frequency
    print("== I6: IF edge effect, 5.25 Hz tone (non-integer cycles); max |IF - 5.25| in windows")
    edges = [0, 5, 10, 25, 50, 100, 250, 500]
    for lo, hi in zip(edges[:-1], edges[1:]):
        e = max(np.abs(f[lo:hi] - f0).max(), np.abs(f[n - hi : n - lo] - f0).max())
        print(f"   samples {lo:3d}..{hi:3d} from an end: max |error| = {e:.3f} Hz")


if __name__ == "__main__":
    h1_basic_properties()
    h2_edge_and_fir()
    h3_bedrosian()
    i1_two_component_exact()
    i2_equal_amplitude()
    i3_estimators_vs_sampling()
    i4_noise_and_lag()
    i5_zero_crossing_vs_hilbert()
    i6_edge_effect_if()
    print("figures ->", OUT)
