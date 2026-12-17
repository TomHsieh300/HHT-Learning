"""Figures and experiments for docs/realtime_hht.md: the HHT of a trailing window, for a drifting mHz QPO.

Run:  python docs/demo_realtime.py     (a few minutes)
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(HERE))

from _realtime import DT, METHODS, follow, offline_errors, realtime_errors, simulate, updates  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
SEEDS = (0, 1, 2, 3)
LAGS = (0.0, 31.0, 62.0, 125.0, 250.0, 500.0)  # seconds behind the newest sample; one QPO cycle at 8 mHz is 125 s
WINDOW = 1125.0  # s, about the 1130 s window of the dynamic power spectra of the 4U 1636-53 paper
STRIDE = 450.0  # s between the ends of two windows in the tables


def records(ratio):
    """The simulated records (one per seed) with the given noise ratio."""
    return [simulate(ratio=ratio, seed=s) for s in SEEDS]


def method_table(ratio=1.0, window_s=WINDOW, methods=METHODS):
    """{method: realtime_errors result plus the offline reference}, for one noise ratio and window length."""
    sigs = records(ratio)
    out = {}
    for m in methods:
        r = realtime_errors(sigs, window_s, LAGS, m, stride_s=STRIDE)
        r["offline"] = offline_errors(sigs, window_s, LAGS, m, stride_s=STRIDE)
        out[m] = r
    return out


EXAMPLE_STRIDE = 75.0  # s between the windows of the example record


def example_runs():
    """The example record (seed 0) and the CEEMDAN tracker run over it: (signal, [(e, frequency, amplitude, seconds)])."""
    sig = simulate(ratio=1.0, seed=0)
    return sig, updates(sig, WINDOW, "CEEMDAN", stride_s=EXAMPLE_STRIDE, amplitude=True)


def fig_example(sig, runs):
    """One record: the light curve, and the frequency read at the newest sample and one cycle later."""
    t, rate, f_true, clean = sig
    w = int(round(WINDOW / DT))
    cycle = int(round(125.0 / DT))
    te, new, late = [], [], []
    for e, freq, _, _ in runs:
        if freq is None:
            continue
        te.append(t[e - 1])
        new.append(freq[w - 1] * 1e3)
        late.append(freq[w - 1 - cycle] * 1e3)
    te = np.array(te)
    fig, ax = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True)
    ax[0].plot(t, rate, color="0.6", lw=0.5, label="counts / bin width")
    ax[0].plot(t, clean, "k", lw=1.0, label="noise-free rate")
    ax[0].set_ylabel("rate (counts/s)")
    ax[0].legend(fontsize=8, loc="upper right")
    ax[1].plot(t, f_true * 1e3, "k", lw=1.5, label="true frequency")
    ax[1].plot(te, new, ".", color="C3", ms=4, label="at the newest sample")
    ax[1].plot(te - 125.0, late, ".", color="C0", ms=4, label="one cycle (125 s) behind the newest sample")
    ax[1].set_ylim(0, 16)
    ax[1].set_ylabel("frequency (mHz)")
    ax[1].set_xlabel("t (s)")
    ax[1].legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT / "realtime_example.png", dpi=110)
    plt.close(fig)


def spectrum_points(sig, runs, behind=0):
    """The (time, frequency, amplitude) points a real-time user holds: from every window the newest stride of samples, `behind` samples earlier."""
    t = sig[0]
    w = int(round(WINDOW / DT))
    n = int(round(EXAMPLE_STRIDE / DT))
    tt, ff, aa = [], [], []
    for e, freq, amp, _ in runs:
        if freq is None:
            continue
        lo, hi = w - n - behind, w - behind
        tt.append(t[e - w + lo : e - w + hi])
        ff.append(freq[lo:hi])
        aa.append(amp[lo:hi])
    return np.concatenate(tt), np.concatenate(ff), np.concatenate(aa)


def fig_spectrum(sig, runs):
    """The last window (amplitude, instantaneous frequency) and the Hilbert spectrum three ways: whole record, newest samples, one cycle behind."""
    t, rate, f_true, _ = sig
    w = int(round(WINDOW / DT))
    cycle = int(round(125.0 / DT))
    e, freq, amp, _ = runs[-1]
    tw = t[e - w : e]
    whole_f, whole_a, _ = follow(rate, t, "CEEMDAN", n_ensemble=30)
    fig = plt.figure(figsize=(13, 7.5))
    gs = fig.add_gridspec(2, 6, height_ratios=(1, 1.15))
    ax = fig.add_subplot(gs[0, 0:3])
    ax.plot(tw, amp, color="C2")
    ax.axvspan(tw[-1] - 125.0, tw[-1], color="0.9")
    ax.set_title("the QPO IMF of the last window: instantaneous amplitude", fontsize=9)
    ax.set_xlabel("t (s)")
    ax.set_ylabel("amplitude (counts/s)")
    ax = fig.add_subplot(gs[0, 3:6])
    ax.plot(tw, np.interp(tw, t, f_true) * 1e3, "k", lw=1.5, label="true frequency")
    ax.plot(tw, freq * 1e3, color="C3", lw=1.0, label="instantaneous frequency of the window")
    ax.axvspan(tw[-1] - 125.0, tw[-1], color="0.9", label="last cycle (125 s)")
    ax.set_ylim(0, 16)
    ax.set_title("the same window: instantaneous frequency (the end is the newest sample)", fontsize=9)
    ax.set_xlabel("t (s)")
    ax.set_ylabel("frequency (mHz)")
    ax.legend(fontsize=8, loc="lower left")
    panels = (
        ("whole record decomposed at once", t, whole_f, whole_a),
        ("real time: the newest 75 s of every window", *spectrum_points(sig, runs, 0)),
        ("real time: the same windows, one cycle (125 s) later", *spectrum_points(sig, runs, cycle)),
    )
    vmax = None
    for i, (title, tt, ff, aa) in enumerate(panels):
        ax = fig.add_subplot(gs[1, 2 * i : 2 * i + 2])
        tb = np.arange(0.0, t[-1] + 50.0, 50.0)
        fb = np.arange(0.0, 16.5e-3, 0.5e-3)
        img, _, _ = np.histogram2d(tt, ff, bins=(tb, fb), weights=aa)
        cnt, _, _ = np.histogram2d(tt, ff, bins=(tb, fb))
        img = img / np.maximum(cnt.sum(axis=1, keepdims=True), 1)
        vmax = vmax or np.percentile(img[img > 0], 99)
        ax.pcolormesh(tb, fb * 1e3, img.T, cmap="viridis", vmin=0, vmax=vmax, shading="auto")
        ax.plot(t, f_true * 1e3, "w--", lw=0.8)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("t (s)")
        ax.set_ylabel("frequency (mHz)" if i == 0 else "")
    fig.tight_layout()
    fig.savefig(OUT / "realtime_spectrum.png", dpi=110)
    plt.close(fig)


def fig_errors():
    """rms frequency error against the lag behind the newest sample: methods, noise, window length."""
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
    for m, r in method_table().items():
        (line,) = ax[0].plot(LAGS, r["rms"], "o-", label=m)
        ax[0].plot(LAGS, r["offline"], "--", color=line.get_color(), lw=0.8)
    ax[0].set_title("method (dashed: whole record at once)", fontsize=9)
    for ratio in (0.5, 1.0, 2.0):
        ax[1].plot(LAGS, realtime_errors(records(ratio), WINDOW, LAGS, "CEEMDAN", stride_s=STRIDE)["rms"], "o-", label=f"sigma/a = {ratio:g}")
    ax[1].set_title("noise, CEEMDAN", fontsize=9)
    for win in (750.0, 1125.0, 2250.0):
        ax[2].plot(LAGS, realtime_errors(records(1.0), win, LAGS, "CEEMDAN", stride_s=STRIDE)["rms"], "o-", label=f"window {win:g} s")
    ax[2].set_title("window length, CEEMDAN", fontsize=9)
    for a in ax:
        a.axvline(125.0, color="0.7", ls=":")
        a.set_xlabel("lag behind the newest sample (s)")
        a.legend(fontsize=8)
    ax[0].set_ylabel("rms error of the frequency (mHz)")
    fig.tight_layout()
    fig.savefig(OUT / "realtime_errors.png", dpi=110)
    plt.close(fig)


def main():
    sig, runs = example_runs()
    fig_example(sig, runs)
    fig_spectrum(sig, runs)
    fig_errors()
    print("figures written to", OUT)


if __name__ == "__main__":
    main()
