# Instantaneous Frequency（瞬時頻率）

*`hht` 套件的 from-scratch 教材（繁體中文版）。*
*English (primary): [instantaneous_frequency.md](instantaneous_frequency.md)*
*先備知識：[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)。背景：[why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md)。*

所有數字都來自 [`demo_hilbert_if.py`](demo_hilbert_if.py)，使用 `src/hht/hilbert.py` 中的
`instantaneous_frequency()`：

```powershell
python docs/demo_hilbert_if.py
```

**讀完之後您應該能夠：** 精確定義 instantaneous frequency（IF）、用三種不同方法計算並知道該信任哪一種、
預測雜訊與取樣率如何限制它、辨認 IF 失去意義的情形（負值、spike），
並為像 mHz QPO 這種緩慢又有雜訊的振盪選擇估計器的設定。

---

## 1. 概念上的問題

「頻率」通常指*每單位時間的週期數*，需要一段時間才能去數。「**某一瞬間**的頻率」聽起來自相矛盾。
一個多世紀以來，學界反覆爭論它到底有沒有意義。現在實務上的答案是一個**定義**，而不是一種量測：

```math
f(t)=\frac1{2\pi}\frac{d\theta}{dt},\qquad \theta(t)=\arg z(t),\qquad z=x+i\,\mathcal H[x],
```

也就是 *analytic signal 的旋轉速率。* 這個數字在物理上是否有意義，取決於訊號本身。
本文很大一部分就是在區分這兩種情形。

IF **不是** Fourier frequency 的替代品。Fourier 回答的是「整段紀錄中，頻率 $`f`$ 上有多少能量？」，
IF 回答的是「相位此刻前進得多快？」對於純粹的穩態 tone，兩者一致；對其他一切，它們回答的是不同的問題。

---

## 2. 不需要 unwrap 的公式

令 $`z=ae^{i\theta}`$ 。微分得 $`\dot z=(\dot a+ia\dot\theta)e^{i\theta}`$ ，
所以 $`\bar z\dot z=a\dot a+i\,a^2\dot\theta`$ ，因此

```math
\boxed{\ \dot\theta=\frac{\mathrm{Im}(\bar z\,\dot z)}{|z|^2}
=\frac{x\,\dot y-y\,\dot x}{x^2+y^2}\ },\qquad y=\mathcal H[x].
```

如何解讀：

* 它涉及的是 **$`x`$ 與 $`y`$ 的導數**，而不是角度的導數，所以沒有 branch cut，也不需要 phase unwrapping。
* 分母是 $`a^2`$ 。**振幅小的地方，估計是病態的**（第 5、6 節會說明後果）。
* 對純 tone $`x=a\cos\omega t`$ 、 $`y=a\sin\omega t`$ ：
  $`x\dot y-y\dot x=a^2\omega`$ ，所以 $`\dot\theta=\omega`$ 。✓

### 三個已知答案的例子

| 訊號 | analytic signal | $`f(t)`$ |
|---|---|---|
| $`a\cos 2\pi f_0t`$ | $`a\,e^{i2\pi f_0t}`$ | $`f_0`$ |
| 線性 chirp $`\cos 2\pi(f_0t+\tfrac12ct^2)`$ | 相位 $`2\pi(f_0t+\tfrac12ct^2)`$ | $`f_0+ct`$ |
| $`\cos(2\pi f_0t+\varepsilon\sin2\pi f_0t)`$ | 相位如式 | $`f_0\bigl(1+\varepsilon\cos2\pi f_0t\bigr)`$ |

第三個是**波內頻率調變（intra-wave frequency modulation）**：頻率在*每個週期內部*擺動
（波形不是純正弦）。IF 把它表示成一條平滑曲線；Fourier 則需要一串 harmonics
（見 EMD 教材的 Exp 5）。

---

## 3. 兩個成分的精確 IF

取 $`z=a_1e^{i\theta_1}+a_2e^{i\theta_2}`$ ，振幅為常數，令 $`\Delta=\theta_1-\theta_2`$ 。代入方框公式：

```math
\dot\theta=\frac{a_1^2\omega_1+a_2^2\omega_2+a_1a_2(\omega_1+\omega_2)\cos\Delta}
{a_1^2+a_2^2+2a_1a_2\cos\Delta}.
```

這是**精確**的（沒有小比值近似）。它說的是：兩個成分之和的 instantaneous frequency 是
*各成分頻率以 $`a_i^2`$ 為權重的加權平均，再加上一個取決於相對相位的交叉項。*

Exp I1： $`a_1=1,f_1=10`$ Hz， $`a_2=2,f_2=1`$ Hz。

| 量 | 數值 |
|---|---|
| 閉式解的 IF 範圍 | $`-8.00\ldots+4.00`$ Hz |
| spectral-derivative 估計與閉式解的最大差異 | $`1.3\times10^{-12}`$ Hz |
| `instantaneous_frequency()` 的範圍（phase gradient） | $`-5.91\ldots+3.96`$ Hz |
| `instantaneous_frequency()` 與閉式解的最大差異 | **2.09 Hz** |

三點心得：

1. 兩個 tone 的 IF 會**擺到區間 $`[f_2,f_1]`$ 之外**（降到 $`-8`$ Hz）。這是交叉項造成的，
   對 analytic signal 而言*在數學上是正確的*。它表示在這種情形下 analytic-signal IF 並不是「頻率成分」。
2. 本模組的 **central-difference phase gradient 會低估尖銳的谷底**（−5.91 對 −8.00）。
   在 $`|z|`$ 很小的地方，相位在兩個樣本之間變化很快，central difference 會把它抹平。
   EMD 教材中引用的「−5.9 Hz」就是這個估計值，而不是真正的最小值。
3. **Spectral-derivative 估計**（在 Fourier 域對 $`z`$ 微分，再套用方框公式）對這個頻寬有限、
   整數週期的訊號，與閉式解的吻合達到機器精度。

---

## 4. IF 變成 spike 而不是頻率的時候

振幅相等會讓分母消失：若 $`a_1=a_2`$ ，則 $`|z|^2=2a^2(1+\cos\Delta)\to0`$ （在 $`\Delta=\pi`$ ）。
那裡 $`z`$ 的軌跡穿過原點，相位跳了 $`\pi`$ 。在連續時間中，IF 有一個（帶號的）類 delta spike；
取樣之後，變成一小串很大的數值。

![Equal amplitudes](figures/if_equal_amplitude.png)

Exp I2：12 Hz + 8 Hz，振幅都是 1，所以「正確」答案是平均值 10 Hz。

| 統計量 | 數值 |
|---|---|
| IF 中位數 | **10.000** Hz |
| IF 一般平均 | 8.000 Hz（錯誤：被降到 −15 Hz 的 spike 拉低） |
| 振幅平方加權的 IF 平均 | **9.984** Hz |
| $`\lvert f-10\rvert>1`$ Hz 的樣本 | 800 個中的 64 個 |
| 這些樣本的平均振幅 | 0.126（整體平均 1.274） |

Spike 恰好落在振幅約為典型值 10 % 的地方。這就是為什麼 **Hilbert spectrum 以 $`a^2`$ 加權每個 IF 值**：
訊號幾乎沒有能量的時刻，再離譜的 IF 也幾乎沒有貢獻。每當您要摘要一個 IF 序列（平均、直方圖、peak），
請使用振幅權重或中位數；一般平均並不安全。

---

## 5. IF 何時是有意義的頻率？

非正式地說：當訊號在局部是**一個振盪**，且其振幅與相位相對於振盪本身變化得很慢。
正式地說，這就是 Bedrosian 條件（[Hilbert 教材第 8 節](hilbert_transform.zh-TW.md)）。實務上的後果：

* **單一成分（monocomponent）。** 彼此分得很開的 tone 之和就是第 3 節的情形。
  請先用 EMD（或 band-pass）處理。這就是 HHT 對 IMF 而不是原始資料套用 IF 的原因。
* **振幅不可降到零**，否則會出現第 4 節的 spike。
* **負頻率處不可有頻譜成分。** 強烈調變的 tone 會有。Exp I3 顯示了一個任何取樣率都消除不了的誤差底限：

  $`x=\cos(2\pi t+\varepsilon\sin2\pi t)`$ 在 $`\pm n`$ 個週期處有 sideband； $`n=-2`$ 的那個位於 $`-1`$ Hz，
  會被轉換折疊。第 7 節表格中的底限，在 $`\varepsilon=0.4`$ 時為 **0.0452 Hz**，
  在 $`\varepsilon=0.1`$ 時為 **0.0026 Hz**。比值 17 接近 $`(0.4/0.1)^2=16`$ ：
  底限以 $`\varepsilon^2`$ 成長，與 sideband 振幅 $`J_2(\varepsilon)\approx\varepsilon^2/8`$ 的預期相符。

---

## 6. 雜訊對估計的影響

對振幅 $`a`$ 的 tone 加上標準差 $`\sigma`$ 的白雜訊。垂直於 $`z`$ 的雜訊分量，會讓相位在每個樣本
**獨立地**偏移約 $`\sigma_\theta\approx\sigma/a`$ 弧度。對獨立的誤差微分會放大它們。
對跨越 $`\pm L`$ 個樣本的相位差，

```math
\hat f_L[n]=\frac{f_s}{2\pi}\,\frac{\theta[n+L]-\theta[n-L]}{2L}
\ \Longrightarrow\
\mathrm{std}(\hat f_L)\approx\frac{f_s\,\sigma\sqrt2}{4\pi\,a\,L}.
```

（ $`L=1`$ 基本上就是 `instantaneous_frequency()` 做的事。）這個公式有兩點值得看：
誤差**正比於 $`\sigma/a`$**（振幅低就糟），且**反比於 $`L`$**（用較長的基線平均有幫助，
代價是時間解析度約 $`2L`$ 個樣本）。

Exp I4：8 mHz 的 tone，取樣 1 sample/s（每個週期 125 個樣本，類似 mHz QPO），振幅 1。
$`\hat f_L`$ 的標準差（單位 mHz）：

| 雜訊 $`\sigma`$ \ lag $`L`$ | 1 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|
| 0.05 | 5.64 | 1.13 | 0.56 | 0.28 | 0.14 |
| 0.10 | 11.45 | 2.23 | 1.12 | 0.56 | 0.28 |
| 0.30 | 34.69 | 7.07 | 3.46 | 1.78 | 0.87 |

公式預測 $`(\sigma,L)=(0.1,1)`$ 為 11.25 mHz、 $`(0.3,40)`$ 為 0.84 mHz；
表中是 11.45 與 0.87。 $`1/L`$ 定律在幾個百分點內成立。平均值維持在 8.00 mHz（沒有偏差）。

![Noise vs lag](figures/if_noise_lag.png)

**為緩慢的振盪選擇 $`L`$ 。** 在每週期 125 個樣本時餘裕很大： $`L=40`$ 對 81 個樣本（約 0.65 個週期）取平均，
雜訊比 $`L=1`$ 低 40 倍。限制是：頻率若在這 $`2L+1`$ 個樣本內明顯變化，就會被模糊掉。
規則是：**取最大的 $`L`$ ，使頻率在 $`2L`$ 個樣本內的變化量仍小於您要求的誤差。**
若要看單一週期內的波內調變， $`L`$ 必須只佔一個週期的一小部分。

---

## 7. 數值估計器比較

Exp I3 使用波內 FM tone $`\cos(2\pi t+\varepsilon\sin2\pi t)`$ （真值 $`f=1+\varepsilon\cos2\pi t`$ ），
量測內部的最大誤差（單位 Hz）對每週期樣本數的關係。三種估計器：

* **Phase gradient**： `np.gradient(unwrap(angle(z)))`（本模組的做法）。
* **Spectral derivative**：透過 FFT 對 $`z`$ 微分，再套用第 2 節的方框公式。
* **DESA-2**（Teager–Kaiser energy operator）：直接在實數訊號上用三點算子，不需要 Hilbert transform。

$`\varepsilon=0.4`$ （頻率在每個週期內擺動 ±40 %）：

| 每週期樣本數 | 4 | 6 | 8 | 12 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| phase gradient | 0.164 | 0.094 | 0.074 | 0.058 | 0.052 | 0.047 | 0.046 |
| spectral derivative | 0.789 | 0.087 | 0.056 | 0.045 | 0.045 | 0.045 | 0.045 |
| DESA-2 | 0.400 | 0.497 | 0.274 | 0.169 | 0.177 | 0.204 | 0.209 |

$`\varepsilon=0.1`$ ：

| 每週期樣本數 | 4 | 6 | 8 | 12 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| phase gradient | 0.0367 | 0.0185 | 0.0117 | 0.0067 | 0.0049 | 0.0032 | 0.0027 |
| spectral derivative | 0.1998 | 0.0051 | 0.0027 | 0.0026 | 0.0026 | 0.0026 | 0.0026 |
| DESA-2 | 0.100 | 0.104 | 0.064 | 0.047 | 0.047 | 0.057 | 0.058 |

![Estimators](figures/if_estimators.png)

如何解讀這些表：

* **Phase gradient** 的誤差隨取樣增加而下降，直到碰到第 5 節的底限（0.046 / 0.0027）。
  Central difference 在每週期樣本數少時會損失準確度（約 $`(\omega\Delta t)^2/6`$ ）。
* **Spectral derivative** 在取樣足夠時（≥ 8 樣本/週期）最準確，也更快到達底限。
  在 **每週期 4 個樣本時它是最差的**（0.79）：調變 tone 有超過 Nyquist 的 harmonics，
  它們發生 aliasing，FFT 微分又把它們放大。取樣不足時，任何方法都幫不上忙。
* **DESA-2** 對純 tone 是精確的，對緩慢變化的頻率也準確（另行驗證：純 5 Hz tone 還原到 $`10^{-11}`$ Hz，
  緩慢 chirp 還原到 0.008 Hz）。它在這裡**表現很差**，因為它假設頻率在三個樣本的範圍內幾乎不變，
  而波內調變違反了這點。當您付不起 FFT 的成本（便宜、局部、適合 causal）、
  又不需要波內細節時，可用它處理緩慢變化的訊號。
* 前兩種方法的底限**並非來自微分**，而是 Hilbert transform 的頻譜重疊誤差（第 5 節）。
  取樣更快也消除不了它。

---

## 8. Zero-crossing frequency：簡單的替代方案

振盪相鄰兩個過零點之間是半個週期，所以 $`f\approx 1/(2\,\Delta t_{\text{crossings}})`$ ，每半個週期一個值。
這不需要 Hilbert transform。

Exp I5：線性 chirp 2→6 Hz，200 samples/s。

| | 產生的值個數 | 最大誤差（乾淨資料） |
|---|---|---|
| Hilbert IF（phase gradient） | 3600 | 0.0099 Hz |
| zero-crossing | 144 | **0.0003** Hz |

在乾淨資料上，zero-crossing **準確 30 倍**，但值少了 25 倍。加入 $`\sigma=0.1`$ 的加性雜訊後：

| | RMS 誤差 |
|---|---|
| zero-crossing | **413 Hz**（找到 194 個過零點，而非 160 個） |
| Hilbert IF，原始 | 2.28 Hz |
| Hilbert IF，11 點 median filter | **0.59 Hz** |

雜訊會產生**多餘的過零點**，每一個都給出巨大的頻率。Zero-crossing 在乾淨的 IMF 上很好用，
在有雜訊的資料上很危險，而 Hilbert IF 的退化較溫和。注意 IMF 依定義每半個週期應只有一個過零點，
所以 EMD 運作良好時，兩種方法應該一致。兩者不一致，就是 IMF 被污染的診斷訊號。

---

## 9. IF 的 end effect

以 FFT 為基礎的 analytic signal 繼承了 Hilbert transform 週期繞回的誤差
（[Hilbert 教材第 6 節](hilbert_transform.zh-TW.md)），而微分會讓它更糟。Exp I6：5.25 Hz 的 tone、52.5 個週期，
距離任一端的各區間內最大 $`|f-5.25|`$ ：

| 距離端點（樣本數） | 0–5 | 5–10 | 10–25 | 25–50 | 50–100 | 100–250 | 250–500 |
|---|---|---|---|---|---|---|---|
| 最大 IF 誤差（Hz） | **14.1** | 0.82 | 0.41 | 0.12 | 0.073 | 0.031 | 0.011 |

最前面幾個樣本最多可能偏差到三倍。誤差在約 50 個樣本（2.6 個週期）後降到 0.1 Hz（2 %）以下，
要到約 100 到 250 個樣本（5 到 13 個週期）才降到 0.03 Hz（0.6 %）以下。
**絕對不要引用最前或最後幾個週期的 IF 值。**

---

## 10. 實務流程

1. **分離出一個成分**（EMD 的 IMF，或 band-pass）。檢查 IMF 的振盪沒有斷裂、振幅大致固定。
2. **檢查取樣是否均勻**；否則重新取樣或切段。
3. **裁掉兩端**，至少是最低頻率的數個週期（第 9 節）。
4. 由 analytic signal **計算**振幅與相位。
5. 依取樣與雜訊**選擇估計器**：對有雜訊的緩慢訊號，用 lag-$`L`$ 相位差， $`L`$ 依第 6 節決定；
   對乾淨且取樣充足的訊號用 spectral derivative；對乾淨的 IMF 用 zero-crossing 當交叉檢查。
6. **合理性檢查**：負 IF 值的比例（應為 0）、IF 是否落在 $`[0,f_s/2]`$ 、低振幅處的 spike、
   與 zero-crossing 頻率是否一致。
7. **以振幅權重摘要**（或用中位數），絕不要用一般平均。
8. **報告設定**：SD 門檻、 $`L`$ 、裁切範圍、估計器。

### 套用到 mHz QPO

對 ~8 mHz 的 QPO、取樣間隔 1 s，每個週期 125 個樣本已經是充分的過取樣。預期：
單一樣本的 IF 雜訊極大（第 6 節， $`\sigma/a=0.1`$ 時標準差 11 mHz）；
$`L\approx`$ 20–40 能把雜訊降到 mHz 以下，同時仍能解析以週期的幾分之一（數十秒）為時間尺度的漂移；
原始 light curve 的雜訊是 Poisson，所以 $`\sigma/a`$ 會隨計數率變動。
這一切都必須**用同一條流程做模擬來驗證**，並與獨立方法（sliding-window periodogram、Lomb–Scargle、wavelet）交叉檢查。

**已在套件中：** `instantaneous_frequency()`（phase-gradient 估計器）與採用 $`a^2`$ 加權的
`hilbert_spectrum()` / `marginal_spectrum()`（見 [hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md)）。
**只在示範腳本中：** lag-$`L`$ 估計器與 spectral-derivative 估計器。

---

## 11. 練習題

1. 對 $`a_2=0.5`$ （較小的第二個 tone）重現第 3 節的閉式 IF。IF 還會離開區間 $`[f_2,f_1]`$ 嗎？
   推導關於 $`a_1/a_2`$ 的條件。
2. 以解析方式證明第 4 節的 spike 面積為 $`\pm\pi`$ （相位跳變），與取樣方式無關。
3. 用 $`\sigma=0.1`$ 但振幅 $`a=0.3`$ 重跑 Exp I4。標準差是否按 $`1/a`$ 縮放？
4. 在 Exp I3 加入 AM tone： $`a(t)=1+0.5\cos(2\pi t/8)`$ ，載波頻率固定。哪個估計器會變差？為什麼？
5. 在 Exp I5 中掃描雜訊強度 $`\sigma`$ ，比較 zero-crossing 與經 median filter 的 Hilbert IF。
   在數過零點之前先對資料預先平滑，結果會改變嗎？
6. 由某個 IMF 的 IF 與振幅，實作以振幅平方加權的 marginal spectrum，
   並與同一個 IMF 的 Fourier periodogram 比較。

## 12. 參考文獻（已對照出版紀錄核對）

以下各條皆已對照出版商、索引或圖書館書目核對；無法確認的細節在條目中註明。

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). Sources disagree on whether "61" is a volume or an issue number; check the original before citing precisely. English translation: RAND Corp. T-92 (1958).
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995); chapter 2, "Instantaneous frequency and the complex signal".
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
