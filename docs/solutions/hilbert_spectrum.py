"""Reproduces the numbers quoted in the Solutions section of docs/hilbert_spectrum.md
(and docs/hilbert_spectrum.zh-TW.md).

Run:  python docs/solutions/hilbert_spectrum.py

Choices where the text is silent (see comments): Fourier shares use the Hann-windowed
periodogram of demo_hilbert_spectrum.py; the Exercise 4 "worst time bin" is the
largest |ridge - truth| over the interior time bins; the "correlation" in Exercise 4
is the absolute Pearson correlation between the IMF and the true component over the
full record; energy shares use sum(imf**2) over the full record divided by the sum over all IMFs.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from hht import emd, hilbert_spectrum, instantaneous_frequency, marginal_spectrum  # noqa: E402

FS = 100.0


def periodogram(x, fs):
    X = np.fft.rfft(x * np.hanning(x.size))
    p = np.abs(X) ** 2
    p[1:(x.size + 1) // 2] *= 2  # one-sided: fold in the negative frequencies (not DC, not Nyquist)
    return np.fft.rfftfreq(x.size, 1 / fs), p


def ex1():
    t = np.arange(0, 100, 1 / FS)
    imf = emd(np.cos(2 * np.pi * (3.0 * t + 0.02 * t**2)), t=t).imfs[0]
    a = instantaneous_frequency(imf, FS).amplitude[300:-300]
    ref = np.sum(a**2) / FS
    for n_time in (10, 100, 333):
        hs = hilbert_spectrum(imf, FS, n_freq=200, fmax=20.0, n_time=n_time, trim=300)
        nb = hs.spectrum.shape[1]
        print(f"[Ex1] n_time={n_time}: bins used {nb}, marginal.sum*df {marginal_spectrum(hs).sum() * hs.df:.4f}, "
              f"sum(a^2)/fs {ref:.4f}, dropped {hs.dropped:g}")
    # the code bins all 10000 samples (trim only masks them): block = ceil(10000/333)
    block = -(-10000 // 333)
    nb = -(-10000 // block)
    print(f"[Ex1] samples per bin for n_time=333: {block}; bins {nb}; last bin {(10000 - (nb - 1) * block) / FS:.2f} s")


def ex2():
    t = np.arange(0, 20, 1 / FS)
    c = np.stack([np.cos(2 * np.pi * 10 * t), 3 * np.cos(2 * np.pi * 1 * t)])
    for p in (1, 2):
        hs = hilbert_spectrum(c, FS, n_freq=100, fmax=20.0, trim=200, power=p)
        h = marginal_spectrum(hs) * hs.df
        w10, w1 = h[hs.freq > 5].sum(), h[hs.freq <= 5].sum()
        print(f"[Ex2] power={p}: weight 10 Hz {w10:.3f}, 1 Hz {w1:.3f}, ratio 1 : {w1 / w10:.3f}, "
              f"10 Hz share {w10 / (w10 + w1):.2f}; M a^p/fs = {1600 / FS:.0f} (M=1600)")


def ex3():
    t = np.arange(0, 20, 1 / FS)
    for nf in (10, 50, 100, 400, 2000):
        df = 10 / nf
        fc = (np.floor(5.03 / df) + 0.5) * df
        counts = []
        for f0 in (5.03, fc):
            hs = hilbert_spectrum(np.cos(2 * np.pi * f0 * t), FS, n_freq=nf, fmax=10.0, trim=100)
            h = marginal_spectrum(hs)
            counts.append(int(np.sum(h > 0.01 * h.max())))
        print(f"[Ex3] n_freq={nf}: bin-centre tone {fc:.4f} Hz; bins>1% (5.03 Hz, centre) = {counts}")
    f = instantaneous_frequency(np.cos(2 * np.pi * 5.03 * t), FS).frequency[100:-100]
    print(f"[Ex3] IF of the 5.03 Hz tone (trim 100): min {f.min():.3f}, max {f.max():.3f}, "
          f"largest deviation {np.max(np.abs(f - 5.03)):.3f} Hz")


def ex4():
    t = np.arange(0, 40, 1 / FS)
    c1 = (1 + 0.3 * np.cos(2 * np.pi * 0.25 * t)) * np.cos(2 * np.pi * 8 * t)
    c2 = 1.5 * np.cos(2 * np.pi * (1.0 * t + 0.02 * t**2))
    x0 = c1 + c2 + 0.05 * t
    sl = slice(300, -300)
    n_imf, e1, c_car, c_chi, e_chi, peaks, rms, worst = [], [], [], [], [], [], [], []
    for seed in range(10):
        x = x0 + 0.2 * np.random.default_rng(seed).standard_normal(t.size)
        res = emd(x, t=t)
        n_imf.append(res.imfs.shape[0])
        en = np.sum(res.imfs**2, axis=1)
        med = [np.median(instantaneous_frequency(im, FS).frequency[sl]) for im in res.imfs]
        e1.append(en[0] / en.sum())
        print(f"[Ex4] seed {seed}: {res.imfs.shape[0]} IMFs, median freqs {np.round(med, 2)}")
        cc = [abs(np.corrcoef(im, c1)[0, 1]) for im in res.imfs]
        ch = [abs(np.corrcoef(im, c2)[0, 1]) for im in res.imfs]
        k_car, k_chi = int(np.argmax(cc)), int(np.argmax(ch))
        print(f"      best-correlated IMF index (1-based): carrier {k_car + 1}, chirp {k_chi + 1}")
        c_car.append(cc[k_car]); c_chi.append(ch[k_chi]); e_chi.append(en[k_chi] / en.sum())
        h2 = hilbert_spectrum(res.imfs[k_car], FS, n_freq=200, fmax=20.0, n_time=200, trim=300)
        m2 = marginal_spectrum(h2)
        peaks.append(h2.freq[np.argmax(m2 * (h2.freq > 6))])
        hs = hilbert_spectrum(res.imfs[k_chi], FS, n_freq=200, fmax=20.0, n_time=200, trim=300)
        ridge = hs.freq[np.argmax(hs.spectrum, axis=0)]
        err = (ridge - (1 + 0.04 * hs.time))[16:-16]
        rms.append(np.sqrt(np.mean(err**2))); worst.append(np.max(np.abs(err)))
    print(f"[Ex4] IMF count range {min(n_imf)}-{max(n_imf)}; IMF1 energy share {min(e1):.3f}-{max(e1):.3f}")
    print(f"[Ex4] carrier correlation {min(c_car):.2f}-{max(c_car):.2f}; carrier marginal peak {min(peaks):.2f}-{max(peaks):.2f} Hz")
    print(f"[Ex4] chirp correlation {min(c_chi):.2f}-{max(c_chi):.2f}; chirp energy share {min(e_chi):.2f}-{max(e_chi):.2f}")
    print(f"[Ex4] chirp ridge RMS {min(rms):.2f}-{max(rms):.2f}, mean {np.mean(rms):.2f} Hz (noise-free 0.032)")
    print(f"[Ex4] worst time bin {min(worst):.1f}-{max(worst):.1f}, mean {np.mean(worst):.1f} Hz")


def ex5():
    t = np.arange(0, 100, 1 / FS)
    for eps in (0.1, 0.4, 0.8, 1.5):
        th = 2 * np.pi * t + eps * np.sin(2 * np.pi * t)
        x = np.cos(th)
        res = emd(x, t=t)
        f, p = periodogram(x, FS)
        sh = [p[np.abs(f - k) < 0.2].sum() / p.sum() * 100 for k in (0, 1, 2, 3)]
        imf = res.imfs[0]
        hs = hilbert_spectrum(imf, FS, n_freq=100, fmax=5.0, trim=300)
        h = marginal_spectrum(hs)
        cdf = np.cumsum(h) / h.sum()
        lo, hi = hs.freq[np.searchsorted(cdf, 0.01)], hs.freq[np.searchsorted(cdf, 0.99)]
        amp = instantaneous_frequency(imf, FS).amplitude[300:-300]
        print(f"[Ex5] eps={eps}: IMFs {res.imfs.shape[0]}; Fourier 0/1/2/3 Hz "
              f"{sh[0]:.2f}% / {sh[1]:.2f}% / {sh[2]:.2f}% / {sh[3]:.3f}%; "
              f"Hilbert 98% in [{lo:.2f}, {hi:.2f}]; exact IF [{1 - eps:.2f}, {1 + eps:.2f}]; "
              f"share above 1.8 Hz {h[hs.freq > 1.8].sum() / h.sum() * 100:.1f}%; "
              f"amplitude {amp.min():.3f} to {amp.max():.3f}")


if __name__ == "__main__":
    ex1(); ex2(); ex3(); ex4(); ex5()
