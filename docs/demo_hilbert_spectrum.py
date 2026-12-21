"""Numerical experiments for docs/hilbert_spectrum.md and docs/hilbert_spectrum.zh-TW.md.

Run:  python docs/demo_hilbert_spectrum.py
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

from hht import emd, hilbert_spectrum, instantaneous_frequency, marginal_spectrum  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FS = 100.0


def three_components():
    t = np.arange(0, 40, 1 / FS)
    c1 = (1 + 0.3 * np.cos(2 * np.pi * 0.25 * t)) * np.cos(2 * np.pi * 8 * t)
    c2 = 1.5 * np.cos(2 * np.pi * (1.0 * t + 0.02 * t**2))  # 1 -> 2.6 Hz
    return t, c1, c2, 0.05 * t


def periodogram(x, fs):
    n = x.size
    X = np.fft.rfft(x * np.hanning(n))
    p = np.abs(X) ** 2
    p[1:(n + 1) // 2] *= 2  # one-sided: fold in the negative frequencies (not DC, not Nyquist)
    return np.fft.rfftfreq(n, 1 / fs), p


# ------------------------------------------------------------------ S1
def s1_three_component():
    t, c1, c2, tr = three_components()
    x = c1 + c2 + tr
    res = emd(x, t=t)
    print(f"== S1: AM 8 Hz + chirp 1->2.6 Hz + trend; EMD gives {res.imfs.shape[0]} IMFs")
    e = np.sum(res.imfs**2, axis=1)
    print("   IMF energies (fraction of sum):", np.round(e / e.sum(), 4))
    hs = hilbert_spectrum(res.imfs[:2], FS, n_freq=200, fmax=20.0, n_time=200, trim=300)
    h = marginal_spectrum(hs)
    print(f"   dropped weight (IMF1+2, trim=300): {hs.dropped:.2e}")
    i8 = np.argmax(h * (hs.freq > 6))
    print(f"   marginal peak above 6 Hz at {hs.freq[i8]:.2f} Hz (true carrier 8.00)")
    # ridge of the low-frequency part follows the chirp
    low = hs.freq < 5
    ridge = hs.freq[low][np.argmax(hs.spectrum[low], axis=0)]
    truth = 1.0 + 0.04 * hs.time
    inner = slice(16, -16)  # trim=300 samples = 3 s = 15 time bins
    err = ridge[inner] - truth[inner]
    print(f"   chirp ridge error: RMS {np.sqrt(np.mean(err**2)):.3f} Hz, max {np.max(np.abs(err)):.3f} Hz"
          f"  (bin width df = {hs.df:.2f} Hz)")
    # energy bookkeeping
    a2 = sum((instantaneous_frequency(res.imfs[k], FS).amplitude ** 2)[300:-300].sum() / FS for k in range(2))
    print(f"   integral of marginal = {h.sum() * hs.df:.4f}; sum of a^2 dt = {a2:.4f}")

    fig = plt.figure(figsize=(11, 6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[3, 1.1])
    ax = fig.add_subplot(gs[:, 0])
    im = ax.pcolormesh(hs.time, hs.freq, hs.spectrum, shading="auto", cmap="magma")
    ax.plot(hs.time, truth, "c--", lw=0.8, label="true chirp")
    ax.set_xlabel("time (s)"); ax.set_ylabel("frequency (Hz)")
    ax.set_title("Hilbert spectrum H(f,t)  (energy density)")
    ax.legend(loc="upper left")
    fig.colorbar(im, ax=ax, label="a^2 per Hz per s")
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(h, hs.freq); ax2.set_title("marginal spectrum h(f)", fontsize=9); ax2.set_ylabel("Hz")
    f, p = periodogram(x - tr, FS)
    ax3 = fig.add_subplot(gs[1, 1])
    ax3.plot(p[f < 20], f[f < 20], color="C1"); ax3.set_title("Fourier periodogram", fontsize=9); ax3.set_ylabel("Hz")
    fig.savefig(OUT / "hilbert_spectrum_3comp.png", dpi=130)
    plt.close(fig)


# ------------------------------------------------------------------ S2
def s2_marginal_vs_fourier():
    fs = 100.0
    t = np.arange(0, 100, 1 / fs)
    x = np.cos(2 * np.pi * (3.0 * t + 0.02 * t**2))  # 3 -> 7 Hz chirp
    res = emd(x, t=t)
    print(f"== S2: chirp 3->7 Hz over 100 s: {res.imfs.shape[0]} IMF(s)")
    hs = hilbert_spectrum(res.imfs[0], fs, n_freq=200, fmax=20.0, n_time=100, trim=300)
    h = marginal_spectrum(hs)
    f, p = periodogram(x, fs)
    band = (f >= 3) & (f <= 7.2)
    inband_h = h[(hs.freq >= 3) & (hs.freq <= 7.2)].sum() / h.sum()
    inband_p = p[band].sum() / p.sum()
    print(f"   energy fraction in [3, 7.2] Hz: Hilbert marginal {inband_h:.4f}, Fourier {inband_p:.4f}")
    print(f"   marginal is flat in the swept band (chirp rate is constant): "
          f"std/mean over 3.5-6.5 Hz = {np.std(h[(hs.freq > 3.5) & (hs.freq < 6.5)]) / np.mean(h[(hs.freq > 3.5) & (hs.freq < 6.5)]):.3f}")
    print(f"   ridge error RMS vs 3+0.04 t: ", end="")
    ridge = hs.freq[np.argmax(hs.spectrum, axis=0)]
    inner = slice(5, -5)
    print(f"{np.sqrt(np.mean((ridge[inner] - (3 + 0.04 * hs.time[inner])) ** 2)):.3f} Hz")


# ------------------------------------------------------------------ S3
def s3_power():
    fs = 100.0
    t = np.arange(0, 20, 1 / fs)
    c = np.stack([np.cos(2 * np.pi * 10 * t), 3 * np.cos(2 * np.pi * 1 * t)])  # given directly as IMFs
    print("== S3: two IMFs of amplitude 1 (10 Hz) and 3 (1 Hz); weight share of the 10 Hz one")
    for p in (1.0, 2.0):
        hs = hilbert_spectrum(c, fs, n_freq=100, fmax=20.0, trim=200, power=p)
        h = marginal_spectrum(hs)
        share = h[hs.freq > 5].sum() / h.sum()
        print(f"   power={p:.0f}: share = {share:.4f}   (ideal amplitude^p ratio: {1 / (1 + 3**p):.4f})")


# ------------------------------------------------------------------ S4
def s4_grid():
    fs = 100.0
    t = np.arange(0, 20, 1 / fs)
    x = np.cos(2 * np.pi * 5.03 * t)
    print("== S4: bin width vs the apparent line width of a 5.03 Hz tone (fmax=10)")
    print(f"   {'n_freq':>7s} {'df':>7s} {'bins>1% of peak':>16s} {'energy integral / exact':>24s}")
    a2 = (instantaneous_frequency(x, fs).amplitude ** 2)[100:-100].sum() / fs
    for nf in (10, 50, 100, 400, 2000):
        hs = hilbert_spectrum(x, fs, n_freq=nf, fmax=10.0, trim=100)
        h = marginal_spectrum(hs)
        print(f"   {nf:7d} {hs.df:7.3f} {int(np.sum(h > 0.01 * h.max())):16d} {h.sum() * hs.df / a2:24.6f}")


# ------------------------------------------------------------------ S5
def s5_dropped_and_trim():
    t, c1, c2, tr = three_components()
    x = c1 + c2 + tr
    print("== S5: the dropped-weight diagnostic")
    raw = hilbert_spectrum(x, FS, fmax=20.0, trim=300)
    print(f"   raw signal x (not decomposed): dropped = {raw.dropped:.3f}")
    res = emd(x, t=t)
    for k in range(res.imfs.shape[0]):
        d = hilbert_spectrum(res.imfs[k], FS, fmax=20.0, trim=300).dropped
        print(f"   IMF{k + 1}: dropped = {d:.2e}")
    print("   effect of trim on IMF1's peak amplitude estimate (true envelope max 1.3):")
    for trim in (0, 50, 300):
        a = instantaneous_frequency(res.imfs[0], FS).amplitude[trim: len(t) - trim]
        print(f"     trim={trim:4d}: max a = {a.max():.3f}")
    r0 = hilbert_spectrum(res.imfs[0], FS, fmax=20.0, trim=0)
    r3 = hilbert_spectrum(res.imfs[0], FS, fmax=20.0, trim=300)
    print(f"   IMF1 dropped with trim=0: {r0.dropped:.2e}; with trim=300: {r3.dropped:.2e}")


# ------------------------------------------------------------------ S7
def s7_nonlinear_wave():
    fs = 100.0
    t = np.arange(0, 100, 1 / fs)
    eps = 0.4
    x = np.cos(2 * np.pi * t + eps * np.sin(2 * np.pi * t))  # 1 Hz carrier, intrawave FM
    res = emd(x, t=t)
    print(f"== S7: nonlinear wave cos(2 pi t + 0.4 sin 2 pi t): {res.imfs.shape[0]} IMF(s)")
    f, p = periodogram(x, fs)
    tot = p.sum()
    for k in (1, 2, 3):
        m = np.abs(f - k) < 0.2
        print(f"   Fourier: share at {k} Hz = {p[m].sum() / tot:.4f}")
    hs = hilbert_spectrum(res.imfs[0], fs, n_freq=100, fmax=5.0, trim=300)
    h = marginal_spectrum(hs)
    cdf = np.cumsum(h) / h.sum()
    lo, hi = hs.freq[np.searchsorted(cdf, 0.01)], hs.freq[np.searchsorted(cdf, 0.99)]
    print(f"   Hilbert marginal: 98% of the weight lies in [{lo:.2f}, {hi:.2f}] Hz "
          f"(exact IF range 1 +/- 0.4 -> [0.60, 1.40]); share above 1.8 Hz = {h[hs.freq > 1.8].sum() / h.sum():.4f}")


# ------------------------------------------------------------------ S6
def s6_noise():
    rng = np.random.default_rng(7)
    t = np.arange(0, 40, 1 / FS)
    tone = np.cos(2 * np.pi * 5 * t)
    print("== S6: 5 Hz tone + white noise; marginal spectrum from IMFs")
    print(f"   {'sigma':>6s} {'n IMFs':>7s} {'dropped':>8s} {'share within 5±0.5 Hz':>22s} {'within 5±2 Hz':>14s}")
    for sig in (0.0, 0.2, 0.5, 1.0):
        x = tone + sig * rng.standard_normal(t.size)
        res = emd(x, t=t, max_imfs=8)
        hs = hilbert_spectrum(res.imfs, FS, n_freq=100, fmax=25.0, trim=300)
        h = marginal_spectrum(hs)
        n1 = np.abs(hs.freq - 5.0) < 0.5
        n2 = np.abs(hs.freq - 5.0) < 2.0
        print(f"   {sig:6.1f} {res.imfs.shape[0]:7d} {hs.dropped:8.3f} {h[n1].sum() / h.sum():22.3f} {h[n2].sum() / h.sum():14.3f}")


if __name__ == "__main__":
    s1_three_component()
    s2_marginal_vs_fourier()
    s3_power()
    s4_grid()
    s5_dropped_and_trim()
    s6_noise()
    s7_nonlinear_wave()
    print("figures ->", OUT)
