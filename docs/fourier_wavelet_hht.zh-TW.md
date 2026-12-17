# Fourier、Wavelet 與 HHT 的比較

[English](fourier_wavelet_hht.md)

這份教材把三種方法放在同樣的訊號上並排比較：[Fourier transform](fourier_analysis.zh-TW.md)（這裡用它的 short-time 版本）、
[wavelet transform](wavelet_analysis.zh-TW.md)，以及 Hilbert–Huang transform。目的是看 HHT 哪裡做得比較好，
也看它哪裡做得比較差，兩邊都附上數字。內容假設讀者已熟悉
[non-linear 與 non-stationary 教材](nonlinear_nonstationary.zh-TW.md)中的訊號 A–D。

圖由 [demo_fourier_wavelet_hht.py](demo_fourier_wavelet_hht.py) 產生，數字由
[solutions/fourier_wavelet_hht.py](solutions/fourier_wavelet_hht.py) 產生。STFT 與 wavelet transform 是
[_tfr.py](_tfr.py) 中的教學用實作，HHT 則是本 package。

## 1. 各方法是什麼

| | Fourier (STFT) | wavelet (Morlet) | HHT |
|---|---|---|---|
| basis | 正弦波乘上固定的 window | 同一個 wavelet 的伸縮複本 | 資料本身的 IMF |
| 事先固定？ | 是（window 長度） | 是（wavelet、$`\omega_0`$） | 否，由資料求得 |
| 對訊號是 linear？ | 是 | 是 | 否 |
| time-frequency resolution | 所有頻率用同一個方格 | constant-Q 方格，面積至少 1/2 | 沒有方格；頻率是相位的導數 |
| 「頻率」的意思 | 與 window 吻合的正弦波的頻率 | 吻合最好的 wavelet 的頻率 | 單一成分的 $`d\varphi/dt`$ |
| 理論 | 完備 | 完備 | 方法是 empirical 的（Huang 2005，第 1.2.2 節） |

最後兩列對下面所有內容都很重要。HHT 量的不是與另外兩者相同的量。Fourier 與 wavelet 回報的是
在某個 window 內最吻合的正弦波的頻率，window 的大小由 uncertainty principle 決定；HHT 回報的是
某個成分的相位導數，它在每個瞬間都有定義，但只有對「一次只有一個振盪」的成分才有意義
（[Bedrosian](bedrosian.zh-TW.md)、[IMF](imf.zh-TW.md)）。

## 2. 四種訊號，三種圖像

前一份教材的訊號 B、C 與 D：chirp（linear、non-stationary）、頻率固定的扭曲波（non-linear、stationary），
以及漂移載波上的扭曲波（兩者皆是）。

![B、C 與 D 在 STFT、wavelet transform 與 Hilbert spectrum 下的樣子](figures/compare_three_methods.png)

* **B，chirp。** 三者都顯示一條乾淨的線；Hilbert spectrum 最細。
* **C，扭曲波。** STFT 與 wavelet transform 在 1 Hz 有一條主帶，其上有較弱的帶，即 harmonics。
  Hilbert spectrum 顯示一條在每個週期內於 0.5 到 1.5 Hz 之間振盪的曲線：沒有 harmonics，
  因為波的形狀由 instantaneous frequency 承載。
* **D。** 同樣的情形，在漂移的載波上。有 window 的方法顯示一條帶與它的 harmonics；Hilbert spectrum
  顯示頻率逐漸增加的振盪。

## 3. 頻率追蹤得多準？

對每個方法取 frequency ridge（STFT 用 0.5、2 與 4 s 的 Hann window，Morlet wavelet 用 $`\omega_0=6`$，
HHT 用能量最大的 IMF 的 IF），並與精確頻率比較。5 s 到 15 s 的 root-mean-square 誤差（單位 Hz）：

| 訊號 | STFT 0.5 s | STFT 2 s | STFT 4 s | wavelet | HHT |
|---|---|---|---|---|---|
| B (chirp) | 0.085 | 0.000 | 0.002 | 0.003 | 0.003 |
| C (扭曲，stationary) | 0.850 | 0.315 | 0.351 | 0.353 | 0.046 |
| D (扭曲，漂移) | 0.519 | 0.715 | 0.715 | 0.715 | 0.092 |

![D 的精確頻率與三種方法的 ridge](figures/compare_ridges.png)

**對 chirp B，沒有什麼好選擇的**，只要像 [wavelet 教材](wavelet_analysis.zh-TW.md)那樣 refine ridge：三種方法的一致程度達 0.003 Hz 或更好。（0.5 s 的 window 太短，解析得不好。）

**對 C 與 D，HHT 是唯一能追蹤週期內頻率的方法。** 讀表時要小心。wavelet 與長 window 的誤差，
C 是 0.353、D 是 0.715，這恰好就是用一個常數回答的誤差：C 的精確頻率與常數 1 Hz 之間的
root-mean-square 差是 0.353 Hz，而 D 的精確頻率與漂移載波 $`1+0.1t`$ 之間是 0.715 Hz。這些方法回報的是
該週期的平均頻率，也就是比一個週期更長的 window 所能解析的；對於它們所回答的問題，它們並沒有錯。
「精確」頻率是相位的導數，這是 HHT 的定義，所以這張表說的是各方法還原它的程度，而不是兩個問題中
哪一個比較有用。對扭曲波而言，週期內的變化是有意思的物理（[non-linear 教材](nonlinear_nonstationary.zh-TW.md)）；
對 stationary 的單音，它什麼也不是。

## 4. 突然的變化

一個 1 Hz 的單音在 $`t=10`$ s 變成 3 Hz，相位連續。跳變附近 8 s 到 12 s，以及遠離跳變的 5 s 到 8 s，
頻率的誤差：

| | STFT 0.5 s | STFT 1 s | STFT 2 s | STFT 4 s | wavelet | HHT |
|---|---|---|---|---|---|---|
| 8 s to 12 s | 0.656 | 0.228 | 0.142 | 0.139 | 0.131 | 0.131 |
| 5 s to 8 s | 0.910 | 0.161 | 0.005 | 0.000 | 0.001 | 0.001 |

在跳變處，wavelet 與 HHT 相同，長 window 的 STFT 也幾乎一樣好。HHT 在這裡沒有優勢。遠離跳變時，
短 window 很差（它解析不了 1 Hz）；其他方法都是精確的。

## 5. Noise

chirp B 加上標準差為 $`\sigma`$ 的 white noise（chirp 的振幅從 1 成長到 2）。
rms 誤差與 median absolute error，單位 Hz（取 10 次 noise realisation 的 median；EEMD 與 CEEMDAN 用 50 個 member、
noise 0.2，取 5 次）。HHT 那一欄用能量最大的 IMF，與另外兩者取最大值是同一類規則；「best IMF」用最接近
無 noise chirp 的 IMF，這只有在測試中才做得到。

| $`\sigma`$ | STFT 4 s | wavelet | HHT, EMD | HHT, EMD, best IMF | HHT, EEMD | HHT, CEEMDAN |
|---|---|---|---|---|---|---|
| 0 | 0.002 / 0.002 | 0.003 / 0.002 | 0.003 / 0.001 | 0.003 / 0.001 | 4.884 / 0.216 | 0.049 / 0.034 |
| 0.3 | 0.004 / 0.003 | 0.010 / 0.007 | 9.539 / 5.695 | 9.539 / 5.695 | 0.293 / 0.167 | 0.253 / 0.139 |
| 1.0 | 0.013 / 0.008 | 0.034 / 0.022 | 3.123 / 0.699 | 3.123 / 0.699 | 2.042 / 0.575 | 2.176 / 0.574 |
| 2.0 | 0.026 / 0.016 | 1.082 / 0.046 | 28.27 / 27.73 | 3.767 / 1.531 | 28.80 / 28.54 | 28.80 / 28.69 |

（rms / median absolute error。）**這是 HHT 最弱的地方。** STFT 與 wavelet transform 隨 noise 平緩地變差。
EMD 在 $`\sigma=0.3`$ 就已失敗，這個 noise 的功率不到 chirp 的十分之一：chirp 的能量散布在好幾個 IMF 上
（在 $`\sigma=0.3`$ 的某一次 realisation，IMF 的能量是 119、1431、1296、395，median frequency 是
28、7.6、2.2 與 1.2 Hz：沒有一個跟著 chirp 從 1 Hz 走到 5 Hz），而含有 noise 的 IMF，其
instantaneous frequency 有很大的 spike，這就是為什麼在 $`\sigma=1`$ 時 rms 誤差（3.123）遠大於
median（0.699）。EEMD 與 CEEMDAN 在 $`\sigma=0.3`$ 有幫助（0.293 與 0.253 Hz），在其他情況則不可靠。對無 noise 的訊號，
CEEMDAN 是準確的（rms 0.049），但 EEMD 能量最大的 IMF 不見得帶有 chirp（rms 4.884，median 0.216）。
EMD 的 noise 問題正是發展 ensemble 方法（[EEMD](ensemble_emd.zh-TW.md)、[CEEMDAN](ensemble_emd.zh-TW.md)）的原因，
而即使是這些方法，在這裡也比不上單純的 spectrogram。

## 6. 相近的單音，與 linearity

兩個等振幅的單音，1 Hz 與 $`r`$ Hz，長 60 s：

| $`r`$ | Fourier spectrum (Hann) | EMD：IMF 1 | EEMD：best IMF | CEEMDAN：best IMF |
|---|---|---|---|---|
| 0.35 | 2 peaks | 0.007（單音被還原） | 0.038 | 0.261 |
| 0.6 | 2 peaks | 0.607（沒有分開） | 0.550 | 0.390 |
| 0.8 | 2 peaks | 0.704（沒有分開） | 0.619 | 0.614 |

表中數字是與 1 Hz 單音的 rms 差（單音的 rms 是 0.707）。ensemble 方法（50 個 member，noise 0.2）的 IMF 1
有一部分來自加入的 noise，在每個 $`r`$ 下它與單音的差都是 0.707，所以這兩欄取所有 IMF 中最接近單音的那一個，
這只有在測試中才做得到。即使如此，$`r=0.6`$ 與 $`0.8`$ 時沒有任何 IMF 能還原單音，而在 $`r=0.35`$ 時
CEEMDAN 比單純的 EMD 更差。

資料夠多時，Fourier transform 能解析 EMD 分不開的單音，在振幅比為一的情況下（Rilling and Flandrin, 2008）。
混合物被當成帶有 beat 的一個 IMF 傳下去。

原因在於種類的差別：Fourier transform 是 **linear** 的。兩個單音之和的 transform，等於兩個 transform 之和，
誤差到 $`3\times10^{-13}`$（捨入誤差）。EMD 不是：和的 IMF 並不是各部分 IMF 之和（$`r=0.8`$ 時，
和的 IMF 1 與 1 Hz 單音相差 0.704，幾乎與它自己一樣大）。順應資料的優點有這個代價：
分別分析兩筆紀錄再把結果相加，並不等於分析它們的和。

## 7. 交叉的成分

兩個單位振幅的 chirp，頻率在 12.5 s、3 Hz 處交叉：一個上升，$`0.5+0.2t`$ Hz，另一個下降，
$`5.5-0.2t`$ Hz。

![交叉的 chirp 在 STFT、wavelet transform 與 EMD 下的樣子](figures/compare_crossing.png)

spectrogram 與 wavelet transform 在兩個 chirp 相距比 resolution 遠的地方顯示兩條線，成一個 X（
交叉附近兩條線合併成一條帶）。EMD 依頻率而不是依身分排列它的成分：IMF 1 是兩個頻率中較高的那個。
在 3 s 到 10 s 之間，它的頻率有 5 % 的時間較接近上升的 chirp，在 15 s 到 18 s 之間有 87 %，
而 IMF 2 則相反（100 % 與 0 %）；所以每個 IMF 都從一個 chirp 換到另一個。能量也不相等，IMF 1 是 922，
IMF 2 是 130，而每個 chirp 是 500。HHT 追蹤的是「較高的頻率」與「較低的頻率」，而不是這兩個物件。

## 8. 小結

| 問題 | 較好的選擇 |
|---|---|
| 一筆長的、stationary 的紀錄裡有哪些頻率？ | Fourier |
| 頻率相近的兩個單音，或有 noise 的紀錄 | Fourier 或 wavelet（EMD 最先失敗） |
| 暫態，或在好幾個時間尺度上的事件 | wavelet |
| 緩慢而平滑變化的頻率 | 任何一個都行；wavelet 與 STFT 最簡單也最穩健 |
| 頻率在週期內變化（扭曲波） | HHT，如果訊號乾淨且一次只有一個振盪 |
| 頻率交叉的多個成分 | wavelet 或 STFT |
| 需要一個 linear 且由定理保證可逆的 transform | Fourier 或 wavelet |

HHT 的優勢是真的，但範圍很窄：乾淨的訊號、有少數分得開的成分，而且頻率或振幅變化得很快或在週期之內變化。
超出這個範圍，spectrogram 或 scalogram 至少一樣好、比較簡單，而且背後有理論。HHT 需要它的 Hilbert 步驟的
條件（一次只有一個振盪、以零為中心：[Huang et al., 2009](huang_instantaneous_frequency.zh-TW.md)），
以及，要有用的話，一個能把成分分開的 EMD。

## 9. 習題

1. 計算 B、C 與 D 的 STFT（2 s）、wavelet transform 與 HHT 的 ridge 誤差。
   證明 wavelet transform 對 C 與 D 的誤差等於常數答案的誤差。
2. 對在 10 s 從 1 Hz 跳到 3 Hz 的單音，求各方法在 8 s 到 12 s 的誤差。
3. 對 B 加上 0.3、1.0 與 2.0 的 noise，求 STFT、wavelet transform 與 HHT 的誤差。
   noise 對 IMF 做了什麼？
4. 對 1 Hz 與 $`r`$ Hz 的兩個等振幅單音（$`r=0.35,0.6,0.8`$），數 Fourier spectrum 的 peak 數，
   並量 IMF 1 與 1 Hz 單音的差。檢查 Fourier transform 的 additivity。
5. 對兩個交叉的 chirp，求前兩個 IMF 各自的能量，以及每個 IMF 在交叉前與交叉後跟著哪一個 chirp。

## 10. 習題解答

數字來自 [solutions/fourier_wavelet_hht.py](solutions/fourier_wavelet_hht.py)。

**習題 1。** 第 3 節的表。常數答案的誤差，C 是 0.353 Hz（精確頻率對 1 Hz），D 是 0.715 Hz（對 $`1+0.1t`$），
與 wavelet 那一欄相等。

**習題 2。** 第 4 節的表。

**習題 3。** 第 5 節的表。在 $`\sigma=0.3`$ 的某一次 realisation，IMF 的能量是
119、1431、1296、395、39、17、8，median frequency 是 28.3、7.6、2.2、1.2、0.5、0.2、0.1 Hz。

**習題 4。** 第 6 節的表。三個值的 Fourier spectrum 都有兩個 peak。和的 transform 與 transform 之和
之間的最大差是 $`3.4\times10^{-13}`$。

**習題 5。** IMF 1：能量 922，在 3 s 到 10 s 有 5 % 的時間較接近上升的 chirp，在 15 s 到 18 s 有 87 %。
IMF 2：能量 130，100 % 與 0 %。每個 chirp 的能量是 500（interior）。

## 11. 參考文獻

* N. E. Huang, "Introduction to the Hilbert–Huang transform and its related mathematical problems," chapter 1 of N. E. Huang and S. S. P. Shen (eds.), *Hilbert–Huang Transform and Its Applications*, World Scientific (2005).
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009).
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008).
