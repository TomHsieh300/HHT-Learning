# 為什麼 EMD 能讓我們讀出頻率？

*`hht` 套件的 from-scratch 教材（繁體中文版）。*
*English (primary): [why_emd_gives_frequency.md](why_emd_gives_frequency.md)*

*另見：[emd_algorithms.zh-TW.md](emd_algorithms.zh-TW.md)（sifting 細節、停止準則與邊界處理）與 [hht_history.zh-TW.md](hht_history.zh-TW.md)。*

下文引用的每一個數字，都是由 [`demo_why_emd.py`](demo_why_emd.py) 使用本專案
純 NumPy 的 `emd()` 產生。您可以自己執行：

```powershell
python docs/demo_why_emd.py      # 產生 docs/figures/*.png 並印出數值
```

---

## 0. 一句話的答案

**EMD 並不「測量」頻率。它把訊號整理成讓頻率變成有意義、定義良好的量，
再由 Hilbert transform 把頻率讀出來。**

1. *Instantaneous frequency* 是相位對時間的導數： $`\omega(t)=\dot\theta(t)`$ 。
2. 只有當訊號在局部是「**繞著零點的單一振盪**」時，相位才有明確定義。
   多個振盪相加之後，並沒有單一的相位。
3. EMD 把訊號拆成滿足上述條件的片段（IMF）：先剝出最快的局部振盪，再剝下一個，依此類推。
4. Hilbert transform 把每個 IMF 變成一個旋轉的複數 $`a(t)e^{i\theta(t)}`$ ，
   它的角速度就是頻率。

本文其餘部分會逐步說明每一步為何成立，以及它在哪裡會失效。

---

## 1. 「頻率」的兩種意義

| | Fourier frequency | Instantaneous frequency |
|---|---|---|
| 基底 | 整段紀錄上固定的 $`e^{i\omega t}`$ | 局部相位變化率 $`\dot\theta(t)`$ |
| 回答的問題 | 「整體而言， $`\omega`$ 上有多少能量？」 | 「*此刻*振盪得多快？」 |
| 非穩態訊號 | 能量散布在許多 $`\omega`$ 上 | 得到一條曲線 $`\omega(t)`$ |
| 波形失真 | 需要許多 harmonics | 一條平滑曲線（第 7 節） |

Fourier 分析假設基底是*預先指定*的；HHT 則讓資料自己決定基底（IMF）。
這就是它全部的哲學，同時也是它弱點的來源（第 9 節）。

---

## 2. 經由 analytic signal 得到 instantaneous frequency

對實數訊號 $`x(t)`$ ，定義它的 Hilbert transform：

```math
\mathcal H[x](t)=\frac1\pi\,\mathrm{P.V.}\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau ,
```

以及 **analytic signal**：

```math
z(t)=x(t)+i\,\mathcal H[x](t)=a(t)\,e^{i\theta(t)} .
```

在 Fourier 域中這很簡單：保留正頻率並乘以 2，刪掉負頻率。對 $`x=\cos\omega t`$ ，
得到 $`z=e^{i\omega t}`$ ，也就是單位圓上以角速度 $`\omega`$ 旋轉的一個點。於是

```math
a(t)=|z(t)|,\qquad \theta(t)=\arg z(t),\qquad
\omega(t)=\frac{d\theta}{dt},\quad f(t)=\frac{\omega(t)}{2\pi}.
```

示範腳本中的 `analytic()` 就是用 FFT 實作這件事。

所以頻率就是 **$`z`$ 在複數平面上的角速度**。請記住這個畫面：
後面所有內容，都是在討論「這個旋轉何時才有意義」。

---

## 3. 為什麼只用 Hilbert 不夠

取兩個 tone：振幅 1 的 10 Hz，以及振幅 2 的 1 Hz（Exp 1）：

```math
x=a_1\cos\theta_1+a_2\cos\theta_2,\quad a_1=1,\ \theta_1=2\pi\!\cdot\!10\,t,\ a_2=2,\ \theta_2=2\pi\!\cdot\!1\,t .
```

其 analytic signal 是兩個旋轉向量的和：

```math
z=a_1e^{i\theta_1}+a_2e^{i\theta_2}
 =a_2e^{i\theta_2}\bigl(1+r\,e^{i\Delta}\bigr),\qquad r=\tfrac{a_1}{a_2},\ \Delta=\theta_1-\theta_2 .
```

大向量以慢速旋轉，小向量繞著大向量的末端轉圈。當 $`r<1`$ ，因子
$`1+re^{i\Delta}`$ 不會繞過原點，因此

```math
\theta=\theta_2+\arg\bigl(1+re^{i\Delta}\bigr)\approx\theta_2+r\sin\Delta
\ \Rightarrow\
\omega\approx\omega_2+r(\omega_1-\omega_2)\cos\Delta .
```

這個「頻率」等於慢 tone 的頻率，**再加上一個大小為 $`r|\omega_1-\omega_2|`$ 的起伏，
而這個起伏與任何真實的振盪都無關**。如果起伏大於 $`\omega_2`$ ，頻率就會變成**負值**。

![Hilbert on raw x vs on IMFs](figures/fig1_hilbert_raw_vs_imf.png)

實測結果（只取內部樣本）：

| 輸入 Hilbert 的對象 | 結果 |
|---|---|
| 原始 $`x`$ | 估計的 IF 在 −5.9 到 +4.0 Hz 間擺動，**有 248 個樣本是負值**（精確範圍 −8 到 +4） |
| IMF1 | 中位數 10.00 Hz，IQR [10.00, 10.00] |
| IMF2 | 中位數 1.00 Hz，IQR [1.00, 1.00] |

一階公式預測在 1 Hz 附近擺動約 $`\pm4.5`$ Hz，但 $`r=0.5`$ 並不算小，所以它只是粗略的參考。
這個訊號的*精確* IF（在 [instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 第 3 節推導）
從 **−8 掃到 +4 Hz**。表中的 −5.9 Hz 是本模組 central-difference 估計器的輸出，
它會低估尖銳的谷底。重點在定性的結論：兩個成分的訊號不存在單一的 instantaneous frequency。

這就是經典結果（Bedrosian theorem 與「窄頻帶」要求）的內容：只有在訊號**只含一個**局部振盪時，
$`\dot\theta`$ 才有物理意義。HHT 的全部目的，就是製造出這樣的訊號。

---

## 4. IMF 是什麼，為什麼它能解決問題

> 本節更詳細、以範例為主的說明（含一個完整的分解實例）見 [imf.zh-TW.md](imf.zh-TW.md)。

**Intrinsic mode function（IMF）**滿足兩個條件：

1. 整段紀錄中，極值（extrema）的個數與過零點（zero crossing）的個數**最多相差一個**。
2. 在每一點上，上下 envelope 的平均值為**零**。

用旋轉向量的圖像來看，兩者各自帶來的好處：

* **條件 1（沒有 riding wave）。** 相鄰兩個過零點之間恰好有一個極值，
  所以不會有小起伏坐在大波的肩膀上。這種小起伏正是讓 $`z`$ 畫出一個小圈、
  造成第 3 節那種起伏的原因。
* **條件 2（局部對稱）。** 訊號在零點上下擺動的幅度相等，所以
  $`z=x+i\mathcal H[x]`$ 每振盪一次就繞原點一圈， $`\theta(t)`$ 單調遞增。
  若訊號帶有緩慢變化的偏移（offset）， $`z`$ 會繞著一個*不是原點*的點旋轉，
  相位就會停滯甚至倒退。

兩者都是*局部*的敘述。這是刻意的：它允許振幅與頻率隨時間改變（漂移的 QPO 沒問題），
卻禁止同一時刻出現兩個振盪。

> **注意。** 這些條件只讓好的相位「很可能」成立，並不保證。「振幅與相位相對於載波變化得夠慢」
> 只是常用的經驗法則。精確的條件是 $`u=a\,e^{i\varphi}`$ 不含負頻率成分；此時 Hilbert transform
> 恰好回傳 $`a\sin\varphi`$（[Bedrosian 第 3.2 節](bedrosian.zh-TW.md)；另見 [Nuttall](nuttall.zh-TW.md)）。
> EMD 是經驗性的程序，沒有任何定理保證每個 IMF 都符合。所以我們才要拿資料來檢驗。

---

## 5. Sifting 如何製造出 IMF

### 5.1 核心想法：依局部時間尺度分離

看訊號在某個時刻附近的樣子。如果一個快速振盪坐在一個慢速振盪上，
相鄰極值之間**最短**的距離屬於快的那個。EMD 把「此處最快的振盪」定義為
位於最短極值間距的成分，把「其餘」定義為快速起伏所騎乘的平滑背景。
這個背景就是 **local mean**。

### 5.2 用 envelope 估計 local mean

假設 $`x=s(t)+A\cos\theta_f(t)`$ ，其中 $`s`$ 為慢變化，且快 tone 在 $`s`$ 的每個週期內振盪數次。
$`x`$ 的極大值出現在快速 cosine 等於 $`+1`$ 之處，即 $`s+A`$ ；極小值在 $`s-A`$ 。
通過它們的 spline 給出

```math
e_{\text{up}}\approx s+A,\qquad e_{\text{low}}\approx s-A,\qquad
m=\tfrac12(e_{\text{up}}+e_{\text{low}})\approx s .
```

因此**兩條 envelope 的平均值還原出慢速背景**，而

```math
h=x-m\approx A\cos\theta_f
```

就是快速成分。沒有 filter、沒有截止頻率、沒有視窗；
只靠極值間距就決定了什麼算「快」。示範如下（Exp 2）：

![Sifting steps](figures/fig2_sifting_steps.png)

### 5.3 為什麼要重複做

上面的近似並不完美。Envelope 跟著極值走，而極值的位置會被慢 tone 的斜率推移，
spline 也會 overshoot。做一次之後，仍殘留一些慢成分，結果還是會有 riding wave。

在 Exp 2 的訊號上，每次 sift 的 $`\sum m^2/\sum h^2`$ 實測為：

| sift | 1 | 2 | 3 | 4–7 |
|---|---|---|---|---|
| $`\sum m^2/\sum h^2`$ | 0.683 | 0.0004 | ~0 | ~0 |

第 1 次之後，極值移到了該在的位置，新的 envelope 幾乎對稱，第 2 次幾乎沒有再減掉什麼。
Sifting 是一個 fixed-point iteration $`h\leftarrow h-m(h)`$ ，目標是 local mean 為零的訊號，
這正是 IMF 條件 2。它沒有收斂定理；只是在實務上觀察到會收斂，如上表所示。

### 5.4 為什麼必須停下來

無止境地 sift 會把*所有* envelope 都推向對稱，包括真實的振幅調變（AM）。
帶有真實慢速 AM 的訊號會被壓平成固定振幅，資訊就被破壞了。
SD 停止準則 $`\sum m^2/\sum h^2<\varepsilon`$ （本專案預設 0.05；MATLAB 預設較寬鬆，為 0.2）
就是在兩者之間取捨。這個參數會改變結果，發表分析時務必記錄。

### 5.5 逐層剝離

取出 IMF1 後，把它減掉，對剩下的部分重複同樣的步驟。每個後續 IMF 的典型極值間距更長，
所以 IMF 的順序是**由快到慢**。最後剩下的是 **residue**：極值至多兩個、不足以建出上、下包絡的趨勢。

---

## 6. 為什麼它的行為像頻率分離器

### 6.1 Dyadic filter bank

EMD 沒有截止頻率，但對寬頻雜訊而言，它的行為像一組 band-pass filter，
每一個大約比前一個低一個 octave（Flandrin 等人、Wu 與 Huang）。
Exp 3 分解白雜訊（6 次，每次 4096 個樣本）：

![Dyadic filter bank](figures/fig3_dyadic_filterbank.png)

| IMF | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| spectral centroid（cycles/sample） | 0.317 | 0.114 | 0.049 | 0.020 | 0.0091 | 0.0038 | 0.0016 |

相鄰比值為 0.36–0.45，也就是每個 IMF 大約**低 2.2–2.8 倍**。文獻上說的是約一個 octave；
centroid 是寬頻帶的有偏摘要，所以請把確切的比值當作近似。重點是這些頻帶*很寬*且*互相重疊*，並不銳利。

### 6.2 解析度極限：兩個 tone 何時能被分開？

並非總是能。Exp 4 把一個快 tone（頻率 1、振幅 1）與一個慢 tone（頻率 $`f`$ 、振幅 $`a`$ ）相加，
執行 EMD，在紀錄中間 60 %、每個快週期 20 個樣本下，檢查 IMF1 是否等於快 tone。
由於各 IMF 與 residue 相加等於訊號，IMF1 減快 tone 等於慢 tone 減分解的其餘部分，
因此同一個 RMS error 同時衡量兩個成分。判準要求此誤差低於*較小* tone 的 RMS 的 0.2 倍，
即 $`0.2\min(1,a)/\sqrt2`$ 。絕對門檻不適用：若 IMF1 就是整個未分開的訊號，誤差為
$`a/\sqrt2`$ ，對所有 $`a\le0.25`$ 都低於 0.2。

![Resolution map](figures/fig4_resolution_map.png)

```
 f      : 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95
 a= 0.10:  ok   ok   ok   --   --   --   --   --   --   --   --   --   --   --
 a= 0.25:  ok   ok   ok   --   --   --   --   --   --   --   --   --   --   --
 a= 0.40:  ok   ok   ok   ok   --   --   --   --   --   --   --   --   --   --
 a= 1.00:  ok   ok   ok   ok   --   --   --   --   --   --   --   --   --   --
 a= 2.51:  ok   ok   ok   ok   --   --   --   --   --   --   --   --   --   --
 a= 6.31:  ok   --   --   --   --   --   --   --   --   --   --   --   --   --
 a=10.00:  --   --   --   --   --   --   --   --   --   --   --   --   --   --
```

（這是部分列；完整表格由腳本印出。）解讀如下：

* **頻率必須相距夠遠。** 振幅相近時（ $`a\approx1`$ ）， $`f\le0.45`$ 能分開，
  從 0.50 起就失敗。相距不到約一個 octave 的兩個 tone，**EMD 無法分開**；
  它們會變成一個帶振幅調變的 IMF。Rilling 與 Flandrin（2008，Fig. 3）報告了臨界頻率比
  $`f_c\approx0.67`$ （$`n=10`$ 次 sifting）：高於此值，無論振幅比為何都無法分開。
  本專案較嚴格的停止門檻與誤差標準給出較保守的邊界，這也再次說明這個極限取決於演算法設定。
* **慢 tone 太強也會失敗。** 當慢 tone 夠大（ $`a`$ 為慢／快振幅比；Rilling 與 Flandrin 的過渡區介於曲線 $`af=1`$ 與 $`af^2=1`$ 之間，紅色虛線是其中之一），
  相加後的訊號並不在每個慢相位上都因快 tone 而多出極值，
  快 tone 對以極值為基礎的 envelope「不可見」，整個和本身就是一個 IMF。
  這正是與本教材一併修掉的無限迴圈 bug 會出現在 $`f=0.5,a\ge2.5`$ 的原因。
* **慢 tone 很小並不會提高極限。** $`a\le0.25`$ 時，tone 在 $`f=0.40`$ 以內可分開、
  從 0.45 起失敗，與 $`a\approx1`$ 時的位置相近；在 $`a\approx2.5`$ 以下，邊界由頻率比決定，
  與 Rilling 與 Flandrin 的結論一致。（若用絕對判準，這幾列在每個 $`f`$ 都會顯示「ok」，
  只是因為未被分開的慢 tone 本身很小。）

**對您資料的實際意義：** EMD 能解析特徵頻率相差大約兩倍以上的成分。
相鄰的兩個 QPO peak 會合併成同一個 IMF。

---

## 7. IF 能給 Fourier 給不了的東西：波內調變

取一個頻率在*每個週期內*擺動的訊號（Exp 5）：

```math
x=\cos\!\bigl(2\pi t+0.4\sin 2\pi t\bigr),\qquad
f(t)=1+0.4\cos 2\pi t .
```

![Intra-wave modulation](figures/fig5_intrawave.png)

* Fourier：一串 harmonics（有 9 個 bin 超過峰值的 2 %），必須合起來解讀。
* Hilbert：一條平滑曲線；與理論值 $`1+0.4\cos 2\pi t`$ 的最大誤差為 **0.045 Hz**。

對於不對稱的脈衝輪廓、非正弦的 limit cycle，或波形不是純正弦的 QPO，
IF 曲線把振盪的*形狀*表現為週期內的頻率變化。

**它做不到的事：突破不確定性原理。** 這個原理限制的是能量分布在時頻平面上的展開，
以及從有限長或含雜訊的紀錄估計頻率能有多準；它不限制乾淨的單一成分訊號的 IF，
所以上面週期內的調變才能被還原。遇到雜訊、紀錄太短或多個成分時，限制就回來了：
IF 估計必須對多個樣本取平均，靠得太近的成分也分不開。HHT 並沒有逃過這個原理；
它改變的是代價：沒有固定的視窗長度，也沒有固定的基底。

---

## 8. 完整流程

```
x(t) --EMD (sifting)--> IMF_1 ... IMF_K + residue
                         |
        對每個 IMF 做 Hilbert（analytic signal）
                         |
          a_k(t), theta_k(t) -> f_k(t) = (1/2pi) d theta_k / dt
                         |
     Hilbert spectrum H(f,t) = sum_k a_k(t)^2，位於 f = f_k(t)
     Marginal spectrum h(f) = integral H(f,t) dt
```

本專案目前的狀態：`emd()`、`analytic_signal()`、`hilbert()`、
`instantaneous_frequency()`、`hilbert_spectrum()` 與 `marginal_spectrum()` 已實作並有測試。
Hilbert spectrum 另有專門教材：[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md)。
Instantaneous frequency 另有專門教材：[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)。

---

## 9. 它在哪裡會失效（相信結果之前請先讀這節）

1. **Mode mixing。** 一個 IMF 含有尺度差異很大的振盪，或同一個尺度被拆到多個 IMF。
   Intermittency、雜訊與間距很近的成分都會觸發。EEMD 與 CEEMDAN 對加了雜訊擾動的多份副本取平均來緩解，
   但運算量很大（不利於 real time）。
2. **End effect。** 邊界附近的極值未知，所以那裡的 envelope 只是猜測（我們用鏡射延拓）。
   每個 IMF 開頭與結尾的幾個週期都不可靠；示範腳本在量測前一律把它們丟掉。
3. **雜訊。** Exp 6 是一個刻意保留的**負面結果**：一個在 6.5 到 9.5 mHz 間漂移的 8 mHz tone，
   加上振幅為其一半的白雜訊，取樣率 1 sample/s。

   ![Drifting tone in noise](figures/fig6_drifting_tone.png)

   純 EMD 得到的 IMF 中位頻率為 302、131、53、12.2、6.7、3.1、1.3 mHz。
   這個 tone 落在 IMF4 與 IMF5 *之間*，因為頻帶很寬，tone 被拆到兩者之中。
   最佳 IMF 的 IF 與真實 $`f(t)`$ 的相關係數只有 **0.15**。
   EMD 找到的是*某一種*分解，而不是*那一個*物理上的分解；它沒有雜訊模型。
4. **計數（Poisson）資料與間隙。** X-ray light curve 是疊在 rate 上的 Poisson 雜訊，
   並非加性的 Gaussian 雜訊，而且有 good-time-interval 的間隙。
   `emd(x, t=...)` 接受不等間隔的時間，但間隙會破壞局部尺度的假設。
   必須說明 binning 的選擇與間隙的處理方式。
5. **沒有不確定度估計。** IF 曲線沒有誤差棒。顯著性必須來自模擬：
   用相同設定分解許多雜訊實現並比較（Wu 與 Huang 的白雜訊能量散布檢定是標準做法）。
6. **設定會改變答案。** SD 門檻、極值規則、端點處理與 spline 種類都會改變 IMF。請一併報告。

對 QPO 研究的意義：用 EMD/IF 來*發現*結構並追蹤漂移，
再用獨立方法（sliding-window periodogram、Lomb–Scargle 或 wavelet spectrum）
與雜訊模擬加以佐證。

---

## 10. 練習題（每題用本專案的程式碼只要幾行）

1. 在 Exp 2 中把 `sd_threshold` 改成 0.2 與 0.005。各用了幾次 sift？
   Exp 2 的 tone 振幅是常數，所以另取 20 秒的
   $`(1+0.8\cos 2\pi f_m t)\cos 2\pi 8t`$，令 $`f_m=0.2`$ 與 2 Hz，
   比較門檻 0.2、0.005 與 0（`max_sifts` 為 1000）。哪一種振幅調變會被保留？
2. 在 Exp 1 中把慢 tone 振幅設為 0.2，重新計算原始 IF 有多少樣本是負值，
   並與公式 $`\omega\approx\omega_2+r(\omega_1-\omega_2)\cos\Delta`$ 比較。
   為什麼 $`r`$ 跨過 1 時，符號行為會改變？
3. 以每個快週期 8 個與 50 個樣本重做 Exp 4。邊界會移動嗎？
   （提示：把三張圖逐格比較。）
4. 在 Exp 6 中先對資料做 low-pass 平滑再重跑。相關係數有改善嗎？
   這樣做時，您對訊號做了什麼假設？
5. 對 Exp 6 的最佳 IMF 計算 Hilbert spectrum，並說明若忽略第 9 節，
   讀者會得出什麼錯誤的結論。

---

## 11. 解答

以下所有數字皆由所示程式碼實際執行得出，訊號、隨機種子與取用的內部視窗都與 demo 腳本相同。
`emd`、`instantaneous_frequency`、`hilbert_spectrum`、`marginal_spectrum` 皆來自 `hht`。

### 習題 1

*採取的解讀。* Exp 2 的訊號為 $`x=\cos 2\pi 8t+1.5\cos 2\pi t`$（每秒 100 個樣本，共 4 秒）。
兩個 tone 的振幅都是常數，所以 Exp 2 本身沒有可以「被保留」的振幅調變。
上方的習題文字已修改，加入一個被調變的 tone。

*Sift 次數（IMF1）。* `sd_threshold=0.2` 與 `sd_threshold=0.005` 都在 **2 次 sift** 後結束 IMF1
（完整的 `n_sifts` 為 `[2, 1, 2]`，每個 IMF 一項）。原因在 5.3 節的 SD 序列：
第 1 次 sift 後為 0.683，第 2 次後為 0.0004。前者高於兩個門檻，後者低於兩個門檻，
所以介於 0.0004 與 0.683 之間的任何門檻都得到相同結果。只有門檻低於 0.0004 才會有差別
（`1e-4` 用 3 次 sift，`1e-6` 用 5 次），而且 IMF1 幾乎不變
（與真實 8 Hz tone 的 RMS 距離依序為 0.009、0.010、0.011）。

*振幅調變。* 取 20 秒、只含被調變快 tone 的記錄
$`x=(1+0.8\cos 2\pi f_m t)\cos 2\pi 8t`$，真實 envelope 介於 0.2 與 1.8：

```python
fs = 100.0; t = np.arange(0, 20, 1 / fs)
x = (1 + 0.8 * np.cos(2 * np.pi * fm * t)) * np.cos(2 * np.pi * 8 * t)
for sd, ms in [(0.2, 100), (0.005, 100), (0.0, 100), (0.0, 1000)]:
    r = emd(x, t=t, sd_threshold=sd, max_sifts=ms)
    a = instantaneous_frequency(r.imfs[0], fs=fs).amplitude[200:-200]
    print(sd, ms, r.n_sifts[0], a.min().round(3), a.max().round(3), a.std().round(3))
```

| $`f_m`$ | 門檻、最大 sift 數 | IMF1 的 sift 次數 | envelope 最小..最大 | 標準差 |
|---|---|---|---|---|
| 0.2 Hz | 0.2 或 0.005，100 | 1 | 0.199..1.812 | 0.577 |
| 0.2 Hz | 0，1000 | 1000 | 0.198..1.826 | 0.577 |
| 2 Hz | 0.2 或 0.005，100 | 1 | 0.199..1.788 | 0.557 |
| 2 Hz | 0，100 | 100 | 0.856..1.253 | 0.128 |
| 2 Hz | 0，1000 | 1000 | 1.049..1.125 | 0.014 |

在一般門檻（0.2 到 0.005）下，兩種調變頻率的調變都完整保留。過度 sift
（門檻 0、數百次 sift）會把**較快**的調變（2 Hz，為載波頻率的四分之一）壓平成幾乎固定的振幅，
而 0.2 Hz 的調變即使 sift 1000 次也仍然保留。所以 5.4 節的警告是真的，
但它針對的是相對載波而言不算慢的調變，而且需要極小的門檻才會顯現。

### 習題 2

*採取的解讀。* 「樣本」指內部樣本（兩端各去掉 1 秒），與第 3 節的表格相同。

*量測。* 慢 tone 振幅 $`a_2=0.2`$（即 $`r=a_1/a_2=5`$）時，原始 IF 有 **0 個負值樣本**
（$`a_2=2`$ 時為 248 個）。IF 範圍是 8.54 到 12.04 Hz，中位數 9.72 Hz，平均 10.00 Hz：
訊號現在看起來像一個帶輕微漣漪的 10 Hz tone，IF 完全看不到 1 Hz 成分。

*精確 IF 的推導。* 令 $`z=a_1e^{i\theta_1}+a_2e^{i\theta_2}`$、$`\Delta=\theta_1-\theta_2`$。
使用 $`\omega=\mathrm{Im}(\dot z\,\bar z)/|z|^2`$。由
$`\dot z=i(\omega_1a_1e^{i\theta_1}+\omega_2a_2e^{i\theta_2})`$，

```math
\dot z\,\bar z=i\bigl[\omega_1a_1^2+\omega_2a_2^2+a_1a_2e^{i\Delta}\omega_1+a_1a_2e^{-i\Delta}\omega_2\bigr],
```

取 $`i[\cdots]`$ 的虛部，也就是括號的實部，得

```math
\omega(t)=\frac{a_1^2\omega_1+a_2^2\omega_2+a_1a_2(\omega_1+\omega_2)\cos\Delta}
{a_1^2+a_2^2+2a_1a_2\cos\Delta}.
```

極值出現在 $`\cos\Delta=\pm1`$：

```math
\frac{a_1\omega_1+a_2\omega_2}{a_1+a_2}\ \ (\cos\Delta=+1),\qquad
\frac{a_1\omega_1-a_2\omega_2}{a_1-a_2}\ \ (\cos\Delta=-1).
```

$`a_2=2`$ 時為 4 Hz 與 $`(10-2)/(1-2)=-8`$ Hz（即第 3 節引用的精確範圍）。
$`a_2=0.2`$ 時為 8.5 Hz 與 $`(10-0.2)/0.8=12.25`$ Hz，與量測的 8.54..12.04 Hz 吻合
（中央差分估計器同樣會低估尖銳的偏移）。

*一階公式。* 該公式是針對 $`r<1`$ 推導的，對 $`r=5`$ 不能照用；
把兩個 tone 的角色對調即可。此時
$`z=a_1e^{i\theta_1}(1+r^{-1}e^{-i\Delta})`$，其中 $`r^{-1}=0.2<1`$，所以
$`\theta\approx\theta_1-r^{-1}\sin\Delta`$，

```math
\omega\approx\omega_1-r^{-1}(\omega_1-\omega_2)\cos\Delta .
```

以 Hz 表示為 $`10-1.8\cos\Delta`$，範圍 8.2 到 11.8 Hz，沒有負值樣本：
與量測結果的正負號一致，大小也大致相符（精確範圍為 8.5 到 12.25 Hz）。
作為對照，$`r=0.5`$ 時原公式給出 $`-3.5`$ 到 $`5.5`$ Hz 的範圍與 344 個負值樣本，
精確 IF 為 232 個，量測為 248 個。

*為什麼 $`r=1`$ 是轉折點。* 曲線 $`1+re^{i\Delta}`$ 是以 1 為圓心、半徑為 $`r`$ 的圓。
$`r<1`$ 時它恆在原點右側，所以 $`\Delta`$ 每繞一圈，淨相位增量為零，平均 IF 是慢的 $`\omega_2`$；
漣漪 $`r(\omega_1-\omega_2)`$ 可以大於 $`\omega_2`$，把 IF 推到負值。
$`r>1`$ 時圓包住原點，$`z`$ 每個 $`\Delta`$ 週期多轉 $`2\pi`$，平均 IF 變成快的 $`\omega_1`$，
擺幅 $`\omega_1\mp r^{-1}(\omega_1-\omega_2)`$ 小於 $`\omega_1`$，所以 IF 保持為正。
$`r=1`$ 時圓通過原點：$`\Delta=\pi`$ 處 $`z=0`$，相位跳 $`\pi`$，IF 無界
（量測範圍 $`-19.6`$ 到 $`30.5`$ Hz，142 個負值樣本）。另外，
$`a_2>a_1`$ 時變負的條件是 $`a_2\omega_2<a_1\omega_1`$，在此即 $`a_2<10`$：
$`a_2=5`$ 與 $`a_2=9`$ 分別有 216 與 72 個負值樣本，$`a_2=11`$ 與 $`a_2=20`$ 則沒有。

### 習題 3

*採取的解讀。* 保持 40 個快週期（所以記錄長度分別為 320、800、2000 個樣本），
並使用與 demo 相同的慢 tone 相位、誤差判準與中間 60 % 視窗。

```python
def exp4(spc, cycles=40):
    n = cycles * spc; t = np.arange(n) / spc
    core = slice(int(0.2 * n), int(0.8 * n))
    ok = np.zeros((11, 14), bool)
    for j, f in enumerate(np.round(np.linspace(0.30, 0.95, 14), 3)):
        for i, a in enumerate(np.logspace(-1, 1, 11)):
            fast = np.cos(2 * np.pi * t)
            r = emd(fast + a * np.cos(2 * np.pi * f * t + 0.7), t=t)
            err = np.sqrt(np.mean((r.imfs[0][core] - fast[core]) ** 2))
            ok[i, j] = err < 0.2 * min(1.0, a) / np.sqrt(2)
    return ok
```

結果：**邊界最多移動一個格點。** 154 個格子中成功的數目，每快週期 8 個樣本時為 30，
20 個時為 31，50 個時為 30。50 的圖與 20 的圖差一格（$`a=2.51`$、$`f=0.45`$，在 50 時失敗）；
8 的圖差三格（$`a=1`$、$`f=0.50`$ 在 8 時成功；$`a=2.51`$、$`f=0.45`$ 與 $`a=6.31`$、$`f=0.30`$
在 8 時失敗），全都是緊鄰邊界的格子。$`a=0.4`$ 時，三種取樣率下 tone 都在 $`f=0.45`$ 以內可分離、
從 0.50 起失敗；$`a=1`$ 時，20 與 50 個樣本下界線為 0.45 / 0.50；$`a=2.51`$ 時，20 個樣本下為
0.45 / 0.50，8 與 50 個樣本下為 0.40 / 0.45。

因此原習題的提示有誤導性：只要有足夠的樣本來定位極值（每個快週期 8 個就已足夠），
分離極限是連續波形本身的性質（和訊號的極值位於何處有關），而不是取樣的性質。
上方的習題文字已據此修改。

### 習題 4

*採取的解讀。* 訊號與種子同 Exp 6，IMF 的選取規則相同（IF 中位數最接近 8 mHz 的 IMF），
內部視窗相同（去掉 200 個樣本）。基準重現了正文：7 個 IMF、選到 IMF5、相關係數 0.15。

```python
def lowpass(sig, fc):                      # 理想 FFT low-pass，fs = 1 Hz
    X = np.fft.rfft(sig); fr = np.fft.rfftfreq(sig.size)
    X[fr > fc] = 0
    return np.fft.irfft(X, sig.size)
x_s = lowpass(x, 0.015)                    # 再對 x_s 重做 Exp 6
```

| 前處理 | IMF 數 | 選到的 IMF | corr(IF, 真實 $`f`$) | RMS 誤差 (mHz) |
|---|---|---|---|---|
| 無 | 7 | IMF5 | 0.15 | 3.40 |
| FFT low-pass 50 mHz | 4 | IMF2 | 0.76 | 1.02 |
| FFT low-pass 30 mHz | 4 | IMF1 | $`-0.26`$ | 9.51 |
| FFT low-pass 20 mHz | 3 | IMF1 | 0.85 | 0.74 |
| FFT low-pass 15 mHz | 2 | IMF1 | 0.98 | 0.24 |
| FFT low-pass 12 mHz | 3 | IMF1 | 0.99 | 0.18 |
| 移動平均，5 個樣本 | 7 | IMF4 | 0.23 | 4.89 |
| 移動平均，11 個樣本 | 6 | IMF4 | 0.21 | 2.15 |
| 移動平均，21 個樣本 | 6 | IMF3 | $`-0.04`$ | 10.63 |

有，可以大幅改善（截止頻率 15 mHz 時從 0.15 升到 0.98；無雜訊的 tone 則為 1.00），
但條件很容易被忽略：

* 改善**不是單調的**。截止頻率 30 mHz 時相關係數為 $`-0.26`$，比不濾波還差。
  結果取決於分析者自行選定的自由參數。
* 弱平滑（移動平均）沒有幫助；相關係數停留在 $`-0.04`$ 到 0.23 之間。
* 好結果需要截止頻率剛好高於 tone（約 12 到 15 mHz，而 tone 在 6.5 到 9.5 mHz 之間移動）。
  這就是您所做的假設：**您事先已知訊號所在的頻帶、該頻帶以上沒有值得關心的成分，
  且截止頻率以上的雜訊功率不屬於訊號。** 5 到 12 mHz 的 band-pass 同樣給出 0.99，
  這暗示主要是濾波器而非 EMD 在起作用。截止頻率以上若真有第二個振盪，
  會被無聲地刪掉，所列出的相關係數便同時是對所選濾波器的陳述，而不只是對 EMD 的陳述。

### 習題 5

*採取的解讀。* 「最佳 IMF」指 Exp 6 選到的 IMF5。

```python
imf = res.imfs[4]
hs = hilbert_spectrum(imf, fs=1.0, n_freq=100, fmin=0.0, fmax=0.05, trim=200)
m = marginal_spectrum(hs)
print(1e3 * hs.freq[np.argmax(m)])         # marginal 峰值，mHz
```

頻譜顯示的內容（內部樣本）：

* marginal spectrum 在 **6.75 mHz** 有一個尖銳的單峰，加權平均 IF 為 6.5 mHz。
  真實 tone 的平均為 8 mHz。
* IMF5 的 IF 的 5 %、50 %、95 % 分位數分別為 3.7、6.7、9.5 mHz；
  只有 54 % 的樣本（以及 53 % 的 marginal 權重）落在真實的 6.5 到 9.5 mHz 範圍內。
  IF 與真實 $`f(t)`$ 的相關係數為 0.15。
* 振幅最低掉到 0.02（tone 的振幅為 1；中位數 0.89），所以脊線時隱時現。
* 脊線在記錄的不同段落之間於約 4 與 7 mHz 之間跳動，
  而不是沿著平滑的 6.5 到 9.5 mHz 正弦曲線走。

忽略第 9 節的讀者會得出結論：**6.7 mHz 附近有一個 QPO**，
**它在約 4 到 9 mHz 之間不規則地游移、強度時有時無**，
而且 marginal spectrum 上還有一個乾淨俐落的峰來「佐證」。
這些細節全部是錯的。真實訊號是一個 8 mHz 的 tone，平滑地漂移 $`\pm1.5`$ mHz；
那個「峰」偏低 1.3 mHz，是因為 tone 被拆到 IMF4 與 IMF5；
不規則的游移與振幅掉落來自雜訊與 mode mixing；
而且圖上沒有誤差棒、顯著性檢定或 end effect 警告（第 9 節的第 1、2、3、5 點）。

---

## 12. 參考文獻

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
* Z. Wu, N. E. Huang, "A study of the characteristics of white noise using the empirical mode decomposition method," *Proc. R. Soc. Lond. A* **460**, 1597–1611 (2004). doi:10.1098/rspa.2003.1221
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008). doi:10.1109/TSP.2007.906771
* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308 (an earlier RAND memorandum RM-3439, 1962, covers the same result)
