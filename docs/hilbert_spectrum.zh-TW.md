# Hilbert spectrum 與 marginal spectrum

*搭配 [imf.zh-TW.md](imf.zh-TW.md)、[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)、
[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 與
[bedrosian.zh-TW.md](bedrosian.zh-TW.md) 閱讀。English primary version: [hilbert_spectrum.md](hilbert_spectrum.md)。
以下所有數字皆由 [`demo_hilbert_spectrum.py`](demo_hilbert_spectrum.py) 印出。
程式碼：`hht.hilbert_spectrum`、`hht.marginal_spectrum`。*

*另見：[hilbert_spectrum_history.zh-TW.md](hilbert_spectrum_history.zh-TW.md)（Hilbert spectrum 的來歷）。*

---

## 1. 我們在流程中的位置

```text
x(t) --EMD--> IMFs c_k(t) --Hilbert--> a_k(t), f_k(t) --binning--> H(f,t) --對時間積分--> h(f)
```

到這裡，每個 IMF $`c_k`$ 都有瞬時振幅 $`a_k(t)`$ 與瞬時頻率 $`f_k(t)`$。
**Hilbert spectrum** 就是把*所有*這些放進同一張時頻圖的方式；
**marginal spectrum** 則是這張圖對時間加總的結果。
本教材所有不平凡的地方，都在於*這張圖代表什麼、不代表什麼*。

---

## 2. 定義

對 $`K`$ 個 IMF，Hilbert spectrum 是只在曲線 $`f=f_k(t)`$ 上非零的函數，其值為權重 $`a_k(t)^p`$：

```math
H(f,t)=\sum_{k=1}^{K}a_k(t)^{p}\;\delta\bigl(f-f_k(t)\bigr),\qquad p=2\ \text{（能量，預設）}\ \text{或}\ p=1\ \text{（振幅）}.
```

* 它是一個**分布**（delta 脊線的和），所以實務上要先平滑成 bin 再顯示。
  `hilbert_spectrum` 做的就是這個 binning。
* 定義中**沒有不確定性原理**：每個瞬間每個 IMF 只有*一個*頻率，所以脊線可以任意細。
  代價是：只有當每個 IMF 真的在每個時刻是一個振盪時，這才有意義
  （見 [imf.zh-TW.md](imf.zh-TW.md) 與 [bedrosian.zh-TW.md](bedrosian.zh-TW.md)）。
  這是關於*分解*的陳述，不是憑空得來的解析度。

**marginal spectrum** 對時間積分：

```math
h(f)=\int_0^{T}H(f,t)\,dt .
```

---

## 3. 從 IMF 到網格：程式做了什麼

`hilbert_spectrum(imfs, fs, n_freq=..., fmax=..., n_time=..., power=2, trim=...)`：

1. 對每個 IMF 用 `instantaneous_frequency`（[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)
   的 phase-gradient 估計器）算出 $`a_k(t)`$ 與 $`f_k(t)`$。
2. 丟掉頭尾各 `trim` 個樣本（end effect，第 8 節）。
3. 丟掉頻率為 NaN、為負、或在 $`[f_\min,f_\max)`$ 之外的樣本，並記下它們的總權重（`dropped`，第 8 節）。
4. 把每個剩餘樣本的權重 $`a^p`$ 放進（$`f_k(t)`$ 所在的頻率 bin、$`t`$ 所在的時間 bin），並對 IMF 加總。
5. 除以 bin 的大小，使結果成為**密度**（下一節）。

回傳的 `HilbertSpectrum` 含 `spectrum[n_freq, n_time]`、bin 中心座標 `freq`、`time`、寬度 `df`、`dt` 與 `dropped`。

```python
import numpy as np
from hht import emd, hilbert_spectrum, marginal_spectrum

res = emd(x, t=t)                                   # x：您的 light curve，t：秒
hs = hilbert_spectrum(res.imfs[:2], fs, n_freq=200, fmax=20.0, n_time=200, trim=300)
h = marginal_spectrum(hs)                           # 形狀 (n_freq,)
print(hs.dropped)                                   # 未能放上網格的權重比例
```

---

## 4. 用振幅還是能量？（`power`）

波的振幅平方就是能量，所以預設 $`p=2`$，也是唯一讓 marginal spectrum 有能量意義的選擇（第 5 節）。
有時會偏好 $`p=1`$ 以保持弱成分可見。兩個 IMF，振幅 1（10 Hz）與 3（1 Hz），差異如下（S3）：

| `power` | 10 Hz 所占權重比例 | 精確值 $`1/(1+3^p)`$ |
|---|---|---|
| 1 | 0.2500 | 0.2500 |
| 2 | 0.1000 | 0.1000 |

$`p=2`$ 時弱的 tone 占 10% 的權重；$`p=1`$ 時占 25%。沒有哪個「正確」；請刻意選擇，
並**在任何圖的說明文字中註明**。否則不同論文的 Hilbert spectrum 色階無法比較。

---

## 5. 正規化與能量恆等式

選頻率 bin 寬度 $`\Delta f`$ 與時間 bin 寬度 $`\Delta t_j`$（最後一個 bin 可能較短）。
權重為 $`w_n=a^p`$ 的樣本 $`n`$ 值「權重 × 時間」為 $`w_n/f_s`$。
把它們加進 bin $`(i,j)`$ 後除以 $`\Delta f\,\Delta t_j`$：

```math
H_{ij}=\frac{1}{f_s\,\Delta f\,\Delta t_j}\sum_{n\,\in\,(i,j)}w_n ,\qquad
h_i=\sum_j H_{ij}\,\Delta t_j .
```

全部加總，**$`H`$ 的二重積分就是總權重**：

```math
\sum_{i,j}H_{ij}\,\Delta f\,\Delta t_j=\frac1{f_s}\sum_{n\ \text{placed}}a_n^{p}.
```

$`p=2`$ 時這是被放上網格的樣本其振幅平方對時間的積分，且與 bin 大小無關。
這個性質值得測試，因為它能抓到那種讓頻譜「看起來沒問題、其實是錯的」的 bug。
在三成分範例（S1）中，marginal spectrum 的積分是 **112.6933**，同樣樣本的 $`\sum a^2\,dt`$ 是 **112.6933**；
對 5.03 Hz 的 tone，頻率 bin 數從 10 到 2000 的每種網格，比值都是 1.000000（S4）。
本套件的測試對多種 `n_time` 也檢查同一個恆等式。

---

## 6. 實作範例

訊號（來自 [imf.zh-TW.md](imf.zh-TW.md)）：8 Hz 載波加上 0.25 Hz 振幅調變，
加上振幅 1.5 的 1→2.6 Hz chirp，再加線性趨勢 0.05 t；100 Hz 取樣 40 秒。
EMD 回傳三個 IMF：前兩個分別占 31.8% 與 68.1% 的能量，第三個（假的殘餘）占 0.06%（S1）。

![hilbert spectrum](figures/hilbert_spectrum_3comp.png)

*左：$`H(f,t)`$。chirp 是沿虛線（真實頻率）的細線；8 Hz 載波是一條水平線，
亮度隨 0.25 Hz 的振幅調變起伏。右：同一份資料（已移除趨勢）的 marginal spectrum 與 Fourier periodogram。*

實測：

* 6 Hz 以上的 marginal 峰在 **8.05 Hz**（真實載波 8.00；bin 寬 0.10 Hz）；
* chirp 的脊線沿 $`1+0.04t`$，**RMS 誤差 0.032 Hz**，最大 0.094 Hz，
  小於一個頻率 bin（頭尾各 3 秒被 `trim` 排除）；
* 兩個 IMF 的 `dropped` 都是 0。

這張圖能顯示 Fourier 頻譜不能顯示的：8 Hz 譜線的振幅*何時*變化，
以及低頻那條線是*在移動*，而不是一條被抹開的穩態線。
Fourier 頻譜能顯示而這張圖不能的：峰值經過校準的統計顯著性（第 9 節）。

---

## 7. marginal spectrum 與 Fourier 頻譜

它們回答不同的問題。

* **Fourier** $`|X(f)|^2`$：整段記錄有多少可以由頻率 $`f`$ 的*穩態正弦*解釋。
* **Marginal** $`h(f)`$：訊號一個瞬間一個瞬間地*花在*瞬時頻率 $`f`$ 上的權重有多少。

對真的是固定正弦之和的訊號，兩者一致。對 chirp，兩者都把權重放在掃過的頻帶內：
100 秒內 3→7 Hz 的 chirp，兩者都有 100.00% 的權重在 [3, 7.2] Hz 內（S2）；
Hilbert marginal 在頻帶內是平的（3.5–6.5 Hz 的 std/mean 為 0.023），
這正是固定掃頻速率所要求的，而脊線以 RMS 誤差 0.030 Hz 還原 $`3+0.04t`$。
Hilbert spectrum*額外*提供的是時間軸。

對非正弦波形，差異非常明顯。取 $`x=\cos(2\pi t+0.4\sin2\pi t)`$，這是單一 IMF（S7）：

| | Fourier | Hilbert marginal |
|---|---|---|
| 1 Hz（±0.2）的權重 | 89.3% | （沒有單一譜線：權重散布在一個頻帶） |
| 2 Hz（±0.2）的權重 | 3.5% | 1.8 Hz 以上為 0.0% |
| 3 Hz（±0.2）的權重 | 0.04% | 無 |
| 98% 權重所在位置 | 三條諧波譜線 | **[0.62, 1.43] Hz**（精確 IF 範圍 0.60–1.40） |

Fourier 把這個波解釋成基頻加諧波；Hilbert spectrum 則把它解釋成
每個週期內在 0.6 到 1.4 Hz 之間*擺動的單一頻率*。
Huang 等人稱此為 *intrawave frequency modulation*，並視為非線性振盪的自然描述。
請留意這個詮釋有品味與爭論的成分：就 analytic signal 而言這個擺動是真實的，
但物理上是否真有一個字面意義上調頻的振盪器，則是另一個問題。
Fourier 的圖像請用「諧波」，Hilbert 的圖像請用「intrawave modulation」，不要在同一句話裡混用。

---

## 8. 誠實的診斷

### 8.1 `dropped` 比例

`dropped` 是（修剪後）因瞬時頻率為 NaN、為負或在 $`[f_\min,f_\max)`$ 之外，
而無法放上網格的權重比例。這是第一個要檢查的東西（S5）：

| 輸入 | `dropped` |
|---|---|
| 原始三成分訊號 $`x`$，**未分解** | **0.085** |
| IMF1 | 0 |
| IMF2 | 0 |
| IMF3（假的，占 0.06% 能量） | 0.030 |

乾淨的 IMF 回報 0；未分解的多成分訊號則不是，因為在快、慢波互相干涉的地方它的「瞬時頻率」會變負
（[imf.zh-TW.md](imf.zh-TW.md)、[bedrosian.zh-TW.md](bedrosian.zh-TW.md)）。
IMF 的 `dropped` 很大，代表這個 IMF 不是單一振盪，或網格沒有涵蓋它；在弄清楚原因前不該相信這張頻譜。

### 8.2 `trim` 參數

任何 IMF 的頭尾幾個週期，都受 EMD 的 end effect（spline 外推）與
FFT 型 Hilbert transform 的 end effect（週期性環繞）影響。
範例中 IMF1 包絡的真實最大值是 1.3。不修剪時估計的最大振幅是 **1.939**；
`trim=50` 或 `trim=300` 時是 **1.316**（S5）。end effect 的尖峰在*色階圖*上很醒目，
所以預設要修剪，並回報修剪了多少。

### 8.3 bin 寬度能做什麼、不能做什麼

對純 5.03 Hz 的 tone，含有峰值 1% 以上的頻率 bin 數為（S4）：

| `n_freq`（fmax = 10 Hz） | 10 | 50 | 100 | 400 | 2000 |
|---|---|---|---|---|---|
| bin 寬度 (Hz) | 1.000 | 0.200 | 0.100 | 0.025 | 0.005 |
| 超過峰值 1% 的 bin 數 | 1 | 1 | 1 | 2 | 8 |

更細的網格並不「增加解析度」：超過某個程度，它只是把 5.03 Hz 附近瞬時頻率估計的小漣漪解析成額外的 bin
（最細的網格上是 8 個 0.005 Hz 的 bin，約 ±0.02 Hz）。
請選擇與您能證明的頻率精度相當的 bin 寬度，而不是記憶體放得下的最小值。

---

## 9. 陷阱

1. **它只和分解一樣好。** mode mixing、假的 IMF 或被分到兩個頻帶的 tone，
   都會表現為多餘或被抹開的脊線。白雜訊會讓情況更糟。
   5 Hz 的 tone（單位振幅）加上標準差 $`\sigma`$ 的白雜訊（S6；`max_imfs=8`）：

   | $`\sigma`$ | IMF 數 | dropped | 5 ± 0.5 Hz 內的權重 | 5 ± 2 Hz 內 |
   |---|---|---|---|---|
   | 0 | 1 | 0.000 | 1.000 | 1.000 |
   | 0.2 | 8 | 0.032 | 0.402 | 0.885 |
   | 0.5 | 8 | 0.156 | 0.319 | 0.705 |
   | 1.0 | 8 | 0.347 | 0.241 | 0.538 |

   即使訊號對雜訊的功率比約 12（$`\sigma=0.2`$），雜訊 IMF 與 tone 所屬 IMF 的頻率漂移，
   仍使只有 40% 的權重落在 tone 的 ±0.5 Hz 內；$`\sigma=1`$ 時有 35% 的權重無法放上網格。
   ensemble 方法（EEMD、CEEMDAN，見參考文獻）就是為了改善這點而設計的；本套件以 `hht.eemd`
   （`complementary=True` 即 CEEMD）與 `hht.ceemdan` 提供，見 [ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md)。
2. **沒有誤差棒。** Hilbert spectrum 是單一實現的確定性圖。脊線沒有 p-value。
   在宣稱某個特徵之前，請與蒙地卡羅虛無假設比較
   （用相同設定分解替代雜訊實現）。
3. **瞬時頻率只在振幅不快消失的地方有定義。** phase-gradient 估計器在 $`a`$ 小時很吵；
   以 $`a^2`$ 加權已經壓低這些樣本，這是 $`p=2`$ 的一個實務好處。
4. **權重在不同的 `power`、`n_freq`、`n_time` 之間，不經正規化就不能比較。**
   第 5 節的密度正規化讓不同網格在*積分*上可比；
   但脊線比 bin 細，所以脊線的峰高仍然取決於 bin 寬度。
5. **marginal spectrum 不是功率頻譜密度。** 它沒有頻率解析度／變異數的取捨，也沒有洩漏模型。
   在沒有用模擬資料檢查流程之前，不要對它擬合 Lorentzian 並引用 Fourier 式的參數（quality factor、rms）。

---

## 10. 用在 QPO 資料上（先檢查什麼）

對 X 光 light curve 中漂移的 mHz QPO：

1. 先把 light curve 均勻 binning 並在 EMD 之前補好缺口；本套件假設均勻取樣
   （不處理 Poisson 雜訊或 good-time-interval 缺口）。
2. 移除或接受趨勢；EMD 會把它當作 residue 回傳。
3. 分解後，**先看 IMF 本身**：哪個 IMF 含有 QPO？它的振幅與頻率歷史為何？
   （在畫色階圖之前先畫 $`f_k(t)`$ 與 $`a_k(t)`$。）
4. 只用*您已判定為訊號的 IMF* 建立頻譜，而不是全部。
5. 回報 `dropped`、`trim`、`power` 與網格。
6. 在宣稱有漂移之前，先對照只有雜訊的替代資料。

---

## 11. 習題

1. 自己驗證能量恆等式：對一個 chirp，在修剪後的樣本上，對三個不同的 `n_time` 計算
   `marginal_spectrum(hs).sum() * hs.df` 與 `np.sum(a**2)/fs`。
2. 手動建立兩個 IMF，10 Hz 振幅 1、1 Hz 振幅 3。證明 marginal spectrum 的權重比，
   `power=2` 時為 $`1:9`$，`power=1` 時為 $`1:3`$。
3. 對頻率恰好是 bin 中心的 tone 重做 8.3 節的表。哪些數字改變？為什麼？
4. 對三成分範例加入 $`\sigma=0.2`$ 的白雜訊。現在哪些 IMF 含有 8 Hz 載波與 chirp？脊線誤差增加多少？
5. 比較第 7 節 $`\varepsilon=0.4`$ 的波與 $`\varepsilon`$ 為 0.1、0.8 時，marginal spectrum 與其 Fourier 諧波。
   Hilbert 的圖像在哪裡不再是有用的描述？

---

## 12. 解答

本節所有數字都來自實際執行所示的程式碼片段（取樣率 100 Hz，
`from hht import emd, hilbert_spectrum, marginal_spectrum, instantaneous_frequency`）。

### 習題 1

取第 7 節 3→7 Hz 的 chirp（100 s、100 Hz）、它唯一的 IMF，以及 `trim=300`。

```python
fs = 100.0
t = np.arange(0, 100, 1 / fs)
imf = emd(np.cos(2 * np.pi * (3.0 * t + 0.02 * t**2)), t=t).imfs[0]
a = instantaneous_frequency(imf, fs).amplitude[300:-300]
ref = np.sum(a**2) / fs
for n_time in (10, 100, 333):
    hs = hilbert_spectrum(imf, fs, n_freq=200, fmax=20.0, n_time=n_time, trim=300)
    print(n_time, marginal_spectrum(hs).sum() * hs.df, ref, hs.dropped)
```

| 要求的 `n_time` | 實際使用的 bin 數 | `marginal.sum()*df` | `sum(a**2)/fs` | `dropped` |
|---|---|---|---|---|
| 10 | 10 | 94.0014 | 94.0014 | 0 |
| 100 | 100 | 94.0014 | 94.0014 | 0 |
| 333 | 323 | 94.0014 | 94.0014 | 0 |

所有印出的位數都一致。對任何 `n_time` 恆等式都成立，因為程式只是把每個樣本的權重 $`a_n^2/f_s`$ 放進某個 bin，
再除以 $`\Delta f\,\Delta t_j`$；`marginal_spectrum` 又乘上 $`\Delta t_j`$，對 $`i`$ 求和時再乘 $`\Delta f`$（第 5 節），
bin 的大小剛好消掉。注意 `n_time=333` 並不整除 10000 個樣本：程式每個 bin 用 31 個樣本，得到 323 個 bin，
最後一個 bin 為 0.18 s，恆等式仍然成立，因為 $`\Delta t_j`$ 用的是每個 bin 的真實寬度。這裡 `dropped` 為 0，
所以「被放上網格的樣本」就等於「修剪後的全部樣本」；若有權重被丟棄，左邊會恰好少掉那一部分。

### 習題 2

直接給出兩個 IMF（不需要 EMD），`trim=200`，比較每條線的權重。

```python
t = np.arange(0, 20, 1 / fs)
c = np.stack([np.cos(2 * np.pi * 10 * t), 3 * np.cos(2 * np.pi * 1 * t)])
for p in (1, 2):
    hs = hilbert_spectrum(c, fs, n_freq=100, fmax=20.0, trim=200, power=p)
    h = marginal_spectrum(hs) * hs.df
    print(p, h[hs.freq > 5].sum(), h[hs.freq <= 5].sum())
```

| `power` | 10 Hz 的權重 | 1 Hz 的權重 | 比例 10 Hz : 1 Hz |
|---|---|---|---|
| 1 | 16.000 | 48.000 | 1 : 3.000 |
| 2 | 16.000 | 144.000 | 1 : 9.000 |

推導。定振幅 tone $`a\cos(2\pi f_0t)`$ 的 analytic signal 為 $`a\,e^{i2\pi f_0t}`$，所以它的瞬時振幅恰為 $`a`$、
瞬時頻率恰為 $`f_0`$（端點效應已由 `trim` 去除）。因此 $`M`$ 個保留的樣本全部落在同一個頻率 bin，
各貢獻 $`a^p`$，該線的權重為 $`M a^p/f_s`$（此處 $`M=1600`$，$`a=1`$ 時 16 = 1600/100）。
兩個 IMF 的樣本數相同，所以比例為 $`a_1^p:a_2^p=1:3^p`$，即 $`p=1`$ 時 $`1:3`$、$`p=2`$ 時 $`1:9`$。
10 Hz 的占比為 $`1/(1+3^p)`$，即 0.25 與 0.10，與第 4 節一致。

### 習題 3

詮釋：對每個網格，重做 8.3 節的量測，但把 tone 移到包含 5.03 Hz 的那個 bin 的中心
（bin 中心為 $`(k+\tfrac12)\Delta f`$；五個網格對應的 bin 中心 tone 分別是 5.5、5.1、5.05、5.0375 與 5.0325 Hz）。

```python
t = np.arange(0, 20, 1 / fs)
for nf in (10, 50, 100, 400, 2000):
    df = 10 / nf
    fc = (np.floor(5.03 / df) + 0.5) * df           # 包含 5.03 Hz 的 bin 的中心
    counts = []
    for f0 in (5.03, fc):
        hs = hilbert_spectrum(np.cos(2 * np.pi * f0 * t), fs, n_freq=nf, fmax=10.0, trim=100)
        h = marginal_spectrum(hs)
        counts.append(int(np.sum(h > 0.01 * h.max())))
    print(nf, counts)
```

| `n_freq` | 10 | 50 | 100 | 400 | 2000 |
|---|---|---|---|---|---|
| 超過峰值 1% 的 bin 數，tone 在 5.03 Hz | 1 | 1 | 1 | 2 | 8 |
| 超過峰值 1% 的 bin 數，tone 在 bin 中心 | 1 | 1 | 1 | 3 | 9 |

幾乎沒有改變。把線放在 bin 中心並不會讓它在細網格上變成單一 bin：對 5.03 Hz 的 tone，瞬時頻率的估計值本身
就在 5.003 到 5.060 Hz 之間起伏（最大偏差 0.030 Hz），這個起伏在 $`\Delta f=0.025`$ Hz 時使線展開成 2 到 3 個 bin，
在 0.005 Hz 時展開成 8 到 9 個 bin，與 tone 相對於 bin 邊界的位置無關。在粗網格（$`\Delta f\ge0.1`$ Hz）上，
起伏小於一個 bin，tone 不論是否置中都留在單一 bin。只有細網格會不同，而且只差一個 bin，因為起伏相對於 bin 邊界的位置
決定它跨過幾條邊界。所以 8.3 節的教訓不是置中就能消除的量化效應，而是：比起伏還窄的 bin 解析出的是估計器的雜訊。

### 習題 4

詮釋：對第 6 節的三成分訊號加入 $`0.2\,\mathcal N(0,1)`$（10 個雜訊實現，seed 0 到 9），以 `emd(x, t=t)` 分解，
依各 IMF 的瞬時頻率中位數辨識它們，然後只對含有 chirp 的那個 IMF **單獨**量測 chirp 脊線，
網格與 `trim=300` 同第 6 節（200 個時間 bin，脊線 = 每個時間 bin 中密度最大的頻率 bin，排除頭尾各 16 個 bin）。

```python
x = x0 + 0.2 * np.random.default_rng(seed).standard_normal(t.size)   # x0 = c1 + c2 + trend
res = emd(x, t=t)
med = [np.median(instantaneous_frequency(im, fs).frequency[300:-300]) for im in res.imfs]
hs = hilbert_spectrum(res.imfs[k_chirp], fs, n_freq=200, fmax=20.0, n_time=200, trim=300)
ridge = hs.freq[np.argmax(hs.spectrum, axis=0)]
err = (ridge - (1 + 0.04 * hs.time))[16:-16]
```

改變如下：

* IMF 數從 3 增加到 6 或 7。IMF1 是雜訊（頻率中位數約 25 Hz，占 4 到 8% 的能量）。
* 每個實現中，IMF2 都含有 8 Hz 載波（與真實載波的相關係數 0.86 到 0.94；marginal 峰值落在 7.75 到 8.25 Hz，
  無雜訊時為 8.05 Hz），IMF3 含有 chirp（相關係數 0.92 到 0.98，占 60 到 64% 的能量）。
  其餘 IMF 都低於 1 Hz，是趨勢與雜訊的殘留。
* chirp 脊線的 RMS 誤差從 0.032 Hz 增加到 0.18 至 0.60 Hz（10 個實現的平均為 0.37 Hz），約為十倍，達到數個 0.1 Hz 的 bin。
  單一最差時間 bin 的誤差為 0.7 到 5.8 Hz（平均 3.3 Hz）：在少數時刻，帶雜訊的 IMF 的能量集中在錯誤的頻率，
  使 argmax 脊線跳動。中位數或能量加權的脊線會比較不敏感，但原因出在 IMF 中的雜訊，而不是讀取脊線的方式。

即使能挑出正確的 IMF，頻譜仍明顯劣化，正如第 9 節第 1 項所警告的。

### 習題 5

單一 IMF 的分析方式同第 7 節（100 s、`trim=300`、到 5 Hz 共 100 個 bin）。
$`\cos(2\pi t+\varepsilon\sin2\pi t)`$ 的精確相位導數為 $`1+\varepsilon\cos2\pi t`$，範圍 $`[1-\varepsilon,1+\varepsilon]`$。
Fourier 各欄為 0、1、2、3 Hz 的 $`\pm0.2`$ Hz 內的功率占比。

| $`\varepsilon`$ | IMF 數 | Fourier 0 / 1 / 2 / 3 Hz | Hilbert：98% 權重位於 | 精確 IF 範圍 | 1.8 Hz 以上的占比 | analytic signal 的振幅範圍 |
|---|---|---|---|---|---|---|
| 0.1 | 1 | 0.5% / 99.3% / 0.25% / 0.00% | [0.93, 1.12] | [0.90, 1.10] | 0 | 1.000 到 1.002 |
| 0.4 | 1 | 7.1% / 89.3% / 3.5% / 0.04% | [0.62, 1.43] | [0.60, 1.40] | 0 | 1.000 到 1.037 |
| 0.8 | 1 | 21.7% / 67.7% / 10.2% / 0.47% | [0.43, 1.93] | [0.20, 1.80] | 10.0% | 1.000 到 1.120 |

* $`\varepsilon=0.1`$：Fourier 已幾乎是單一線（1 Hz 處占 99%），Hilbert marginal 是以 1 Hz 為中心、寬 0.2 Hz 的窄帶。
  兩種描述一樣好；「擺動」非常小。
* $`\varepsilon=0.4`$：第 7 節的情形。Fourier 需要 0、1、2 Hz 三條線；Hilbert 只需要一個在 $`[0.6,1.4]`$ Hz 間移動的頻率。
* $`\varepsilon=0.8`$：Hilbert 的圖像不再是忠實的描述。它回報了 1.8 Hz 以上（10%）以及低至 0.43 Hz 的權重，
  但真實的相位導數從未超過 1.8 Hz，也只在一瞬間到達 0.2 Hz；而這個波的 analytic signal 振幅理應恰為 1，
  卻變動了 12%。原因是 $`\cos\theta`$ 是 $`e^{i\theta}`$ 的實部，而 Hilbert transform 要能還原 $`e^{i\theta}`$，
  必須 $`\cos\theta`$ 的頻譜位於正頻率（Bedrosian 條件，[bedrosian.zh-TW.md](bedrosian.zh-TW.md)）。深度為 $`\varepsilon`$ 的相位調變會在 $`1+n`$ Hz 產生旁帶；
  $`\varepsilon=0.8`$ 時下旁帶到達 0 Hz 甚至以下（表中 0 Hz 的 0.2 Hz 內有 21.7% 的功率，$`\varepsilon=0.1`$ 時只有 0.5%），
  Hilbert transform 把 0 Hz 以下的部分當成鏡像處理，因此 analytic signal 不再是 $`e^{i\theta}`$。
  再多測一個 $`\varepsilon=1.5`$（精確相位導數會變成負值）：得到 22 個 IMF，振幅介於 0.43 與 0.68：
  這個波根本沒有單一振盪的描述。

從這些執行可得一個可用的經驗法則：只要波離 Bedrosian 條件的違反還很遠（此處為 $`\varepsilon\lesssim0.4`$），
intrawave 頻率描述就可信；對更大的 $`\varepsilon`$，在相信它之前應先檢查
（analytic signal 的振幅是否為常數、是否有權重落在精確 IF 範圍之外）。

---

## 13. 參考文獻

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
