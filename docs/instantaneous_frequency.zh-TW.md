# Instantaneous Frequency（瞬時頻率）

*`hht` 套件的 from-scratch 教材（繁體中文版）。*
*English (primary): [instantaneous_frequency.md](instantaneous_frequency.md)*
*先備知識：[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)。背景：[why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md)。*

*另見：[analytic_signal.zh-TW.md](analytic_signal.zh-TW.md)、[bedrosian.zh-TW.md](bedrosian.zh-TW.md)、[nuttall.zh-TW.md](nuttall.zh-TW.md) 與 [huang_instantaneous_frequency.zh-TW.md](huang_instantaneous_frequency.zh-TW.md)（Huang 等人 2009 的其他 IF 方法）。*

所有數字都來自 [`demo_hilbert_if.py`](demo_hilbert_if.py)，使用 `src/hht/analytic.py` 中的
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
$`\hat f_L`$ 的標準差（單位 mHz，20 個雜訊實現的平均）：

| 雜訊 $`\sigma`$ \ lag $`L`$ | 1 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|
| 0.05 | 5.63 | 1.13 | 0.56 | 0.28 | 0.14 |
| 0.10 | 11.30 | 2.26 | 1.13 | 0.56 | 0.28 |
| 0.20 | 22.98 | 4.59 | 2.30 | 1.15 | 0.58 |
| 0.30 | 36.19 | 7.74 | 4.15 | 2.32 | 1.35 |

公式預測 $`(\sigma,L)=(0.1,1)`$ 為 11.25 mHz、 $`(0.3,40)`$ 為 0.84 mHz；
表中是 11.30 與 1.35。在 $`\sigma/a=0.2`$ 以內， $`1/L`$ 定律在幾個百分點內成立，平均 IF 維持在 8.00 mHz（沒有偏差）。
到 $`\sigma=0.3`$ 就不成立了：雜訊偶爾讓相位多滑一圈（phase slip），標準差超出公式的幅度隨 lag 變長而變大
（ $`L=40`$ 時為 1.35 而非 0.84），平均 IF 為 8.11 mHz（另見習題 3）。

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
  Central difference 在每週期樣本數少時會損失準確度：central difference 對純 tone 是精確的，
  其誤差約為 $`\theta'''\Delta t^2/6`$ rad/s，對這個訊號最多為 $`\varepsilon(\omega\Delta t)^2/6`$ Hz
  （ $`\omega=2\pi`$ rad/s，即 1 Hz 的 carrier）。
* **Spectral derivative** 在取樣足夠時（≥ 8 樣本/週期）最準確，也更快到達底限。
  在 **每週期 4 個樣本時它是最差的**（0.79）：調變 tone 有超過 Nyquist 的 harmonics，
  它們發生 aliasing，FFT 微分又把它們放大。取樣不足時，任何方法都幫不上忙。
* **DESA-2** 對純 tone 是精確的，對緩慢變化的頻率也準確（純 5 Hz tone 還原到 $`10^{-11}`$ Hz，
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
$`\sigma/a\lesssim0.1`$ 時， $`L\approx`$ 20–40 能把雜訊降到 mHz 以下（ $`\sigma/a=0.2`$ 時，表中 $`L=20`$ 為 1.15 mHz， $`L=40`$ 為 0.58 mHz），同時仍能解析以週期的幾分之一（數十秒）為時間尺度的漂移；
原始 light curve 的雜訊是 Poisson，所以 $`\sigma/a`$ 會隨計數率變動。
這一切都必須**用同一條流程做模擬來驗證**，並與獨立方法（sliding-window periodogram、Lomb–Scargle、wavelet）交叉檢查。

**已在套件中：** `instantaneous_frequency()`（phase-gradient 估計器）與採用 $`a^2`$ 加權的
`hilbert_spectrum()` / `marginal_spectrum()`（見 [hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md)）。
**只在示範腳本中：** lag-$`L`$ 估計器與 spectral-derivative 估計器。

---

## 11. 練習題

1. 對 $`a_2=0.5`$ （較小的第二個 tone）重現第 3 節的閉式 IF。IF 還會離開區間 $`[f_2,f_1]`$ 嗎？
   推導關於 $`a_1/a_2`$ 的條件。
2. 以解析方式證明第 4 節的 spike 面積為 $`\pm\pi`$ （相位跳變），並說明為何一旦取樣，
   這只在模 $`2\pi`$ 的意義下成立。
3. 用 $`\sigma=0.1`$ 但振幅 $`a=0.3`$ 重跑 Exp I4。標準差是否按 $`1/a`$ 縮放？
4. 在 Exp I3 加入 AM tone： $`a(t)=1+0.5\cos(2\pi t/8)`$ ，載波頻率固定。哪個估計器會變差？為什麼？
5. 在 Exp I5 中掃描雜訊強度 $`\sigma`$ ，比較 zero-crossing 與經 median filter 的 Hilbert IF。
   在數過零點之前先對資料預先平滑，結果會改變嗎？
6. 由某個 IMF 的 IF 與振幅，實作以振幅平方加權的 marginal spectrum，
   並與同一個 IMF 的 Fourier periodogram 比較。

## 12. 解答

以下所有數字都來自以 `hht` 套件執行的腳本。程式片段假設已有 `import numpy as np` 與
`from hht import *`；`lag_if` 與 `desa2` 是 [`demo_hilbert_if.py`](demo_hilbert_if.py) 中定義的輔助函式。

### 習題 1

沿用第 3 節的記號： $`\omega_1>\omega_2`$ ， $`\Delta\omega=\omega_1-\omega_2`$ ， $`u=\cos\Delta`$ ，
$`D=a_1^2+a_2^2+2a_1a_2u`$ ，並令 $`N`$ 為分子，故 $`\dot\theta=N/D`$ 。
直接相減可得兩個恆等式：

```math
\dot\theta-\omega_2=\frac{a_1\,\Delta\omega\,(a_1+a_2u)}{D},\qquad
\omega_1-\dot\theta=\frac{a_2\,\Delta\omega\,(a_2+a_1u)}{D}.
```

（檢查第一式： $`N-\omega_2D=a_1^2(\omega_1-\omega_2)+a_1a_2(\omega_1-\omega_2)u`$ 。）
當 $`a_1\neq a_2`$ 時 $`D=|a_1+a_2e^{-i\Delta}|^2>0`$ ，所以符號由括號內決定：

* $`\dot\theta<\omega_2`$ 可能發生，若且唯若存在 $`u\in[-1,1]`$ 使 $`a_1+a_2u<0`$ ，亦即 $`a_2>a_1`$ 。
* $`\dot\theta>\omega_1`$ 可能發生，若且唯若存在 $`u`$ 使 $`a_2+a_1u<0`$ ，亦即 $`a_1>a_2`$ 。

因此**「IF 還會離開 $`[f_2,f_1]`$ 嗎？」的答案是會，而且對 $`a_1/a_2`$ 的條件只是 $`a_1\neq a_2`$ **：
不論振幅比為何，IF 都會從*較強* tone 的那一側逃出區間（若 $`a_2>a_1`$ 則低於 $`f_2`$ ，若 $`a_1>a_2`$ 則高於 $`f_1`$ ）。（若 $`a_1=a_2`$ ，不是以有限量逃出，
而是出現第 4 節的 spike。）振幅比只決定它逃得多遠。
$`\dot\theta`$ 是兩個對 $`u`$ 線性的函數之比，因此對 $`u`$ 單調，極值發生在 $`u=\pm1`$ ：

```math
\dot\theta\big|_{u=-1}=\frac{a_1\omega_1-a_2\omega_2}{a_1-a_2},\qquad
\dot\theta\big|_{u=+1}=\frac{a_1\omega_1+a_2\omega_2}{a_1+a_2}.
```

第二個值落在 $`[\omega_2,\omega_1]`$ 之內（加權平均）。令 $`r=a_1/a_2`$ ，第一個值在 $`r>1`$ 時等於
$`f_1+(f_1-f_2)/(r-1)`$ （高於 $`f_1`$ ），在 $`r<1`$ 時等於
$`f_2-(f_1-f_2)\,r/(1-r)`$ （低於 $`f_2`$ ）。

對 $`a_1=1,\ a_2=0.5`$ （ $`r=2`$ ， $`f_1=10`$ ， $`f_2=1`$ ）：IF 由 $`(10+0.5)/1.5=7`$ Hz 變化到
$`10+9/1=19`$ Hz。它確實離開 $`[1,10]`$ ，但這次是離開**上側**；而 $`a_2=2`$ （第 3 節）時是離開下側。

```python
fs = 100.0; t = np.arange(0, 10, 1 / fs); a1, a2, f1, f2 = 1.0, 0.5, 10.0, 1.0
d = 2 * np.pi * (f1 - f2) * t
f_th = (a1**2 * f1 + a2**2 * f2 + a1 * a2 * (f1 + f2) * np.cos(d)) / (
    a1**2 + a2**2 + 2 * a1 * a2 * np.cos(d))
x = a1 * np.cos(2 * np.pi * f1 * t) + a2 * np.cos(2 * np.pi * f2 * t)
f_num = instantaneous_frequency(x, fs).frequency[100:-100]
print(f_th.min(), f_th.max(), f_num.min(), f_num.max())
```

輸出：閉式解 $`7.00\ldots19.00`$ Hz； `instantaneous_frequency()` 給出
$`7.04\ldots16.91`$ Hz，同第 3 節一樣低估了尖銳的偏移（最大差 2.09 Hz）。
其他比值也與公式吻合： $`a_2=0.1`$ 給出 $`9.18\ldots11.00`$ Hz。

### 習題 2

寫成 $`z=e^{i\theta_2}w`$ ， $`w=a_2+a_1e^{i\Delta}`$ ，故
$`\dot\theta=\omega_2+\tfrac{d}{dt}\arg w`$ 。第一項是平滑的；spike 來自 $`\arg w`$ 。
令 $`d=a_1-a_2`$ （很小），並令 $`\Delta=\pi+\delta`$ ，其中 $`\delta=\Delta\omega\,(t-t_0)`$ 很小。
到領先階，
$`w=a_2-a_1e^{i\delta}\approx-(d+i\,a_1\delta)`$ ，因此（差一個常數）

```math
\arg w=\arctan\frac{a_1\delta}{d}
\ \Longrightarrow\
\frac{d}{d\delta}\arg w=\frac{a_1d}{d^2+a_1^2\delta^2}.
```

這是關於 $`\delta`$ 的 Lorentzian，寬度 $`|d|/a_1`$ ，面積為

```math
\int_{-\infty}^{\infty}\frac{a_1d}{d^2+a_1^2\delta^2}\,d\delta=\pi\,\mathrm{sgn}(d),
```

**與 $`d`$ 無關**。在時間上， $`\dot\theta`$ 的面積為 $`\pm\pi`$ （弧度；對 $`f=\dot\theta/2\pi`$ 則為 $`\pm\tfrac12`$
個週期）：這就是相位跳變的連續版本。當 $`d\to0`$ 時寬度縮小、高度 $`\Delta\omega\,a_1/|d|`$ 增大，
面積維持 $`\pi\,\mathrm{sgn}(a_1-a_2)`$ ，成為第 4 節那種類 delta 的 spike。
符號的意義：若 $`a_1>a_2`$ ，則 $`z`$ 的軌跡每個 beat 繞原點一圈（在 $`\theta_2`$ 座標系中為逆時針）；
若 $`a_1<a_2`$ ，則從原點旁邊經過而不繞圈。

**取樣。** central-difference 估計的和 $`\sum\hat\theta'[n]\,\Delta t`$ 會 telescope 成 unwrapped 相位差，
而 unwrap 對每個增量以 $`2\pi`$ 為模選取代表值。因此取樣後的面積只在**模 $`2\pi`$ 的意義下**為 $`\pm\pi`$ ：
若樣本能解析凹陷，則是 $`\pi\,\mathrm{sgn}(a_1-a_2)`$ ，若不能，可能得到相反的符號。
習題文字已據此調整。
實驗：12 Hz（振幅 1）加 8 Hz（振幅 $`a_2`$ ）；每個 beat 週期中，超出平滑部分 $`2\pi\cdot10\,\mathrm{Hz}\cdot t`$
的額外 unwrapped 相位，以 $`\pi`$ 為單位：

```python
f1, f2 = 12.0, 8.0; T = 1 / (f1 - f2)
for fs in (100.0, 400.0, 2000.0):
    for a2 in (0.9, 0.999, 1.0, 1.001, 1.1):
        t = np.arange(0, 10, 1 / fs)
        x = np.cos(2*np.pi*f1*t) + a2*np.cos(2*np.pi*f2*t)
        ph = np.unwrap(np.angle(analytic_signal(x)))
        i0, i1 = int(3 * fs), int(7 * fs)
        extra = ph[i1] - ph[i0] - 2*np.pi*10*(t[i1] - t[i0])
        print(fs, a2, extra / ((t[i1] - t[i0]) / T) / np.pi)
```

| $`f_s`$ (Hz) | $`a_2=0.9`$ | 0.999 | 1.0 | 1.001 | 1.1 |
|---|---|---|---|---|---|
| 100 | +1.000 | **−1.000** | −1.000 | −1.000 | −1.000 |
| 400 | +1.000 | +1.000 | −0.500 | −1.000 | −1.000 |
| 2000 | +1.000 | +1.000 | −0.875 | −1.000 | −1.000 |

$`a_2<a_1`$ 時為 $`+\pi`$ ， $`a_2>a_1`$ 時為 $`-\pi`$ ，與推導一致。對 $`a_2=0.999`$ ，凹陷（寬度
$`\sim d/(a_1\Delta\omega)`$ ，遠小於一個樣本）無法被解析，取樣後的跳變可能落在 $`\pi`$ 的任一側：
$`f_s=100`$ Hz 時得到 $`-\pi`$ ，400 與 2000 Hz 時得到 $`+\pi`$ （模 $`2\pi`$ 為同一值）。
當 $`a_1=a_2`$ 恰好相等時，連續面積未定義，取樣值取決於樣本落在何處（此處為
$`-1`$ 、 $`-0.5`$ 、 $`-0.875`$ ）。這正是 Exp I2 中一般平均為 8 Hz 而非 10 Hz 的原因：
每個 beat 加上 $`-\pi`$ 的相位跳變，使平均頻率降低 $`\pi/(2\pi T)=2`$ Hz。

### 習題 3

詮釋：以 $`a=0.3`$ 、 $`\sigma=0.1`$ （故 $`\sigma/a=0.33`$ ）重跑 Exp I4，lag-$`L`$ 估計的標準差（mHz），
對 20 次雜訊實現取平均。

```python
fs, n, f0 = 1.0, 6000, 1 / 125.0; t = np.arange(n) / fs
def row(a, sigma, seed):
    x = a * np.cos(2*np.pi*f0*t) + sigma * np.random.default_rng(seed).standard_normal(n)
    return [1e3 * np.nanstd(lag_if(x, fs, L)[200:-200]) for L in (1, 5, 10, 20, 40)]
mean_row = lambda a, s: np.mean([row(a, s, k) for k in range(20)], axis=0)
```

| $`L`$ | 1 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|
| $`a=1,\ \sigma=0.1`$ | 11.30 | 2.26 | 1.13 | 0.56 | 0.28 |
| $`a=0.3,\ \sigma=0.1`$ | 41.39 | 9.41 | 5.32 | 3.18 | 1.98 |
| 比值 | 3.66 | 4.16 | 4.72 | 5.63 | 7.01 |
| $`1/a`$ 定律預測 | 3.33 | 3.33 | 3.33 | 3.33 | 3.33 |

**不完全是。** 結果只取決於 $`\sigma/a`$ （ $`a=0.3,\sigma=0.1`$ 與 $`a=1,\sigma=0.333`$ 兩列完全相同），
而 $`1/a`$ 定律是一階的小雜訊結果（第 6 節），只在 $`\sigma/a`$ 小時成立：
在 $`\sigma=0.03`$ 時， $`a=0.3`$ 的那一組（ $`\sigma/a=0.1`$ ）在每個 $`L`$ 都是 $`a=1`$ 那一組的 3.35 倍，
而在 $`\sigma=0.01`$ （ $`\sigma/a=0.033`$ ）時比值為 3.33。當 $`\sigma/a=0.33`$ 時，標準差比公式預測的大，
而且超出的部分隨 $`L`$ 增加（ $`L=40`$ 時是 7.0 而非 3.3），所以長 lag 的好處比 $`1/L`$ 定律所暗示的小。
估計也有偏差：平均 IF 約 8.3 mHz，而不是 8.00 mHz。經驗法則：使用第 6 節的公式時，請讓
$`\sigma/a\lesssim0.1`$ 。

### 習題 4

詮釋：載波頻率固定（ $`\varepsilon=0`$ ，真實 IF $`=1`$ Hz），振幅 $`a(t)=1+0.5\cos(2\pi t/8)`$ ，
網格與 Exp I3 相同（64 個週期）。內部最大誤差（Hz）對每週期樣本數：

```python
ppc = 32; fs = float(ppc); n = ppc * 64; t = np.arange(n) / fs
x = (1 + 0.5*np.cos(2*np.pi*t/8)) * np.cos(2*np.pi*t)
# 第 7 節的估計器：instantaneous_frequency、spectral derivative、desa2
```

| 每週期樣本數 | 4 | 6 | 8 | 12 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| phase gradient | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ |
| spectral derivative | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ |
| DESA-2 | 0.1015 | 0.0241 | 0.0166 | 0.0194 | 0.0204 | 0.0213 | 0.0217 |

**只有 DESA-2 會變差。** AM 的頻譜（ $`1\pm0.125`$ Hz）仍在正頻率，所以 Bedrosian 條件成立，
analytic signal 恰為 $`a(t)e^{i2\pi t}`$ ：其相位是線性的，兩種基於 Hilbert 的估計器都是精確的
（表中每個取樣率下誤差都低於 $`10^{-12}`$ Hz，包括每週期 4 個樣本）。DESA-2 用三點 Teager 能量比來估計頻率，
假設振幅在其鄰域內為常數；振幅的變化留下殘差。誤差大致隨調變速率的平方成長：
AM 週期為 16、8、4、2 s（每週期 32 個樣本）時為 0.0057、0.0213、0.0716、0.2076 Hz（相鄰比值 3.8、3.4、2.9）。

若把同樣的 AM 加到 Exp I3 的 FM tone（ $`\varepsilon=0.4`$ ），情況就不同：每週期 16 個以上樣本時，
基於 Hilbert 的估計器的誤差下限由 0.045 Hz 升到約 0.147 Hz（64 個樣本時 phase gradient 為 0.1469、
spectral derivative 為 0.1471），DESA-2 則由 0.209 升到 0.265 Hz。最大誤差出現在 $`a(t)`$ 小的地方
（ $`a<0.75`$ 時 0.147 Hz， $`a>1.25`$ 時 0.081 Hz），再次說明 IF 誤差在低振幅處最大。

### 習題 5

詮釋：Exp I5 的 chirp（2 到 6 Hz，200 samples/s），對每個 $`\sigma`$ 取 10 個雜訊種子平均的 RMS 誤差（Hz），
內部範圍的裁切方式同第 8 節；「zc 平滑」指在數過零點之前先對資料做 9 點移動平均，
Hilbert IF 則經第 8 節的 11 點 median filter。

```python
def zc_error(x):   # 半週期頻率減去真值，限於 1 s < t < 19 s
    idx = np.nonzero(np.sign(x[:-1]) * np.sign(x[1:]) < 0)[0]
    tz = t[idx] - x[idx] * (t[idx + 1] - t[idx]) / (x[idx + 1] - x[idx])
    tm = 0.5 * (tz[1:] + tz[:-1]); f = 1 / (2 * np.diff(tz)); ok = (tm > 1) & (tm < 19)
    return f[ok] - (2.0 + 0.2 * tm[ok])
smooth = lambda x, k=9: np.convolve(np.pad(x, k // 2, mode="edge"), np.ones(k) / k, mode="valid")
```

| $`\sigma`$ | zero-crossing | zc 平滑 (9) | Hilbert 原始 | Hilbert，median 11 |
|---|---|---|---|---|
| 0.02 | 0.032 | 0.014 | 0.452 | 0.118 |
| 0.05 | 35.3 | 0.035 | 1.13 | 0.296 |
| 0.1 | 356 | 0.070 | 2.27 | 0.596 |
| 0.2 | 12 479 | 0.142 | 4.61 | 1.22 |
| 0.3 | 2 224 | 2.80 | 7.20 | 1.91 |
| 0.5 | 9 465 | 352 | 15.0 | 4.50 |

結果：

* **原始 zero-crossing** 只在雜訊很小時表現好（ $`\sigma=0.02`$ ：0.032 Hz，沒有多餘的過零點，找到 160 個）。
  從 $`\sigma=0.05`$ 起出現多餘的過零點（ $`\sigma=0.05,0.1,0.2`$ 時分別找到 163、197、319 個，而非 160 個），
  少數極大的值主導了 RMS（所以 RMS 並不隨 $`\sigma`$ 單調）；其誤差的中位數在 $`\sigma\le0.1`$ 時尚可，
  為 0.02 到 0.125 Hz，但 $`\sigma\ge0.2`$ 時為 8 到 57 Hz。
* **經 median filter 的 Hilbert IF** 退化得平緩，大致與 $`\sigma`$ 成正比（0.12 到 4.5 Hz）。
* **是的，預先平滑會徹底改變結果。** 用 9 點移動平均後，zero-crossing 在 $`\sigma=0.2`$ 以內都找到 160 個過零點，
  $`\sigma=0.1`$ 時 RMS 為 0.07 Hz，比經 median filter 的 Hilbert IF 好 8 倍，
  並且在 $`\sigma\approx0.2`$ 以內都優於它。它在 $`\sigma\ge0.3`$ 失效（2.8 Hz，然後 352 Hz），
  此時偶爾又出現多餘的過零點（ $`\sigma=0.5`$ 時平均 170 個）。
  只有讓 Hilbert IF 也做同樣的平滑，比較才公平：對平滑後的資料做 Hilbert IF，
  $`\sigma=0.1,0.3,0.5`$ 時為 0.320、0.970、1.653 Hz（再加 median filter 則為 0.138、0.414、0.696 Hz），
  在 $`\sigma\le0.2`$ 時仍不及平滑後的 zero-crossing，但在 $`\sigma\ge0.3`$ 時穩健得多。

```python
for sigma in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5):
    ...  # 10 個種子；rms(zc_error(x))、rms(zc_error(smooth(x)))、Hilbert IF 原始 / median(11)
```

### 習題 6

正規化。對 IMF $`c`$ 與其 analytic signal $`z`$ ， `marginal_spectrum` 滿足
$`\int h\,df=\sum_n a_n^2/f_s`$ ，其中 $`a^2=c^2+y^2`$ （ $`y`$ 為 $`c`$ 的 Hilbert transform），
而對振盪而言 $`y^2`$ 的平均值與 $`c^2`$ 相同，所以 $`\int h\,df\approx2\sum c^2/f_s`$ 。
單邊的 Fourier 能量密度 $`P(f)=2|C_k|^2/f_s^2`$ （ $`C_k`$ 為 DFT）積分為 $`\sum c^2/f_s`$ 。
因此**應把 $`h(f)`$ 與 $`2P(f)`$ 比較**（差一個因子 2）。

```python
fs, n = 100.0, 4000; t = np.arange(n) / fs
def marginal_vs_fourier(x, df=0.5, trim=200):
    imf = emd(x).imfs[0]
    hs = hilbert_spectrum(imf, fs, n_freq=int(fs / 2 / df), trim=trim)   # a^2 權重
    h = marginal_spectrum(hs)
    xs = imf[trim:-trim]; f = np.fft.rfftfreq(xs.size, 1 / fs)
    P = 2 * np.abs(np.fft.rfft(xs))**2 / fs**2           # 單邊能量密度
    Pb = np.array([P[(f >= lo) & (f < lo + df)].sum() * (f[1] - f[0]) / df
                   for lo in hs.freq - df / 2])           # 同樣的 0.5 Hz bin
    return hs.freq, h, Pb
```

| IMF | $`\int h\,df\,/\!\int P\,df`$ | $`h/2`$ 與 $`P`$ 的相關係數 | 權重在哪裡？ |
|---|---|---|---|
| 5.25 Hz tone | 2.000 | 1.000 | 兩者都集中在含 5.25 Hz 的單一 bin |
| 2 到 6 Hz chirp（0.1 Hz/s，40 s） | 2.001 | 0.999 | 兩者都分布在 2 到 6 Hz |
| FM tone $`\cos(2\pi5t+0.5\sin2\pi5t)`$ | 1.714 | 0.292 | $`h`$ ：2.5 到 8.0 Hz； $`P`$ ：只有 0.25、5.25、10.25 Hz 的 bin |

詮釋。對穩定的 tone 與緩慢的 chirp，兩者吻合（除了因子 2），因為緩慢變化的頻率既可以解讀為
「在 $`f`$ 停留的時間」，也可以解讀為 $`f`$ 處的頻譜成分。對 intra-wave 調變的 tone，兩者根本上不同：
Fourier 把能量放在基頻與其諧波（峰值約在 0、5、10 Hz），而 Hilbert marginal spectrum 回報的是頻率實際上
在 $`5(1\pm0.5)`$ Hz 之間擺動，也就是 2.5 到 8 Hz 的連續頻帶，沒有諧波（這就是第 2 節的 intra-wave FM 圖像）。
能量比也降到 1.71 而非 2：對這種非正弦波形， $`a^2`$ 不再等於 $`c^2`$ 局部平均的兩倍。

## 13. 參考文獻

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). Some sources list "61" as an issue number. English translation: RAND Corp. T-92 (1958).
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995); chapter 2, "Instantaneous frequency and the complex signal".
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
