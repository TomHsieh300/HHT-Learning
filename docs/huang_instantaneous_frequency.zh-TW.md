# HHT 文獻中的瞬時頻率：Huang 等人（2009）提出的問題

*搭配 [instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)、
[bedrosian.zh-TW.md](bedrosian.zh-TW.md)、[imf.zh-TW.md](imf.zh-TW.md)、
[analytic_signal.zh-TW.md](analytic_signal.zh-TW.md) 與
[hilbert_transform_basics.zh-TW.md](hilbert_transform_basics.zh-TW.md) 閱讀。
English primary version: [huang_instantaneous_frequency.md](huang_instantaneous_frequency.md)。
以下所有數字皆由 [`demo_huang_if.py`](demo_huang_if.py) 印出。*

---

## 1. 為什麼要在意

每一個 Hilbert–Huang 分析都結束於同一步：取一個 IMF，算出瞬時頻率（instantaneous frequency，IF），
放進 Hilbert spectrum。這一步的標準做法是 analytic signal：$`z=x+i\mathcal H\{x\}`$，
頻率 $`=\dot\theta/2\pi`$，其中 $`\theta=\arg z`$。下面這篇論文

> N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank,
> "On instantaneous frequency", *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009)

是 HHT 作者群對於「這個做法有什麼問題、他們提議用什麼取代」的一份完整陳述。它做了三件事：

1. 論證瞬時頻率為什麼是合理且必要的概念（以及為什麼 Fourier 類型的定義無法提供它）；
2. 彙整 analytic-signal 路線的已知限制（Bedrosian、Nuttall、振幅與相位的非唯一性），並展示它們在真實資料上如何出問題；
3. 提出**經驗式 AM/FM 分解**（重複的 spline envelope 正規化），並在其上提出兩個新的 IF 方法：
   **direct quadrature（DQ）** 與 **normalized Hilbert transform（NHT）**，再與
   **generalized zero-crossing（GZC）** 及 **Teager energy operator（TEO）** 兩個方法比較。

本教材用白話摘要這個論證，依論文的陳述寫出每個演算法，**在 demo 腳本中從頭實作每一個方法**
（只用 NumPy；`src/` 完全不動），並在測試訊號上與 `hht.instantaneous_frequency` 並排執行。

**主張如何標示。** *論文：* 標示論文所陳述的內容。*本文：* 標示由 `demo_huang_if.py` 產生的數字。
兩者不一致、或論文沒有說明之處，文中會明講。論文的圖與表不在此重現；它的語音範例（"Hello"）需要這裡沒有的資料，
但它的模型函數 Eq. (42) 夠簡單，可以重現（第 5.4 節）。

**符號約定。** 論文把一般的 analytic-signal 方法稱為「HT」，下面的表格也沿用（它就是
`hht.instantaneous_frequency`）。頻率單位為 Hz。「內部（interior）」統計量在記錄兩端各捨去 0.5 秒
（Duffing 模型為各 50 個樣本），因為以 FFT 計算的 analytic signal 與 spline envelope 都有端點效應。
測試訊號刻意使用互不整除的頻率（載波 10.3 Hz、調變 1.1 Hz 與 0.7 Hz、200 Hz 取樣 10 秒），
使任何成分在視窗內都不是週期的。

---

## 2. 動機：為什麼需要瞬時頻率，以及其他定義有什麼問題

### 2.1 支持 IF 的理由

*論文。* 在古典波動理論中，波是 $`a\,e^{i\theta}`$ 的實部，其中 $`a`$ 與 $`\theta`$ 緩慢變化，
頻率與波數為 $`\omega=-\partial\theta/\partial t`$ 與 $`k=\partial\theta/\partial x`$。
交叉微分得到波守恆律 $`\partial k/\partial t+\partial\omega/\partial x=0`$，
這已經要求頻率是時間的可微函數。因此數學上的理由是：頻率*必須*容許逐瞬間變化。

物理上的理由來自非線性振盪器。對 Duffing 方程 $`\ddot x+x+\varepsilon x^3=\gamma\cos\omega t`$，
彈簧常數 $`1+\varepsilon x^2`$ 與位置有關，所以頻率在*單一一次振盪之內*就會改變（intrawave modulation）。
論文的論點是：Fourier 分析用諧波來表示由此產生的波形失真，而諧波是沒有物理意義的數學假象
（對水波而言，它們不滿足頻散關係），自然的描述應是一個頻率可變的單一振盪。
chirp、語音與任何非線性系統都被舉為進一步的例子。

### 2.2 其他定義為何不足（論文的批評）

| 定義 | 論文指出的問題 |
|---|---|
| 週期的倒數 $`\omega=1/T`$（Eq. 6），經由過零點 | 需要完整的一個週期，所以解析度不會比一個週期更細；無法顯示 intrawave modulation；兩個過零點之間有多個極值時就失效（Rice 問題）；只用在 band-pass 過的資料，而 band-pass 濾波會移除非線性結構 |
| Hamiltonian／作用變數（Eqs. 7–8） | 是一個週期內的平均；只適用於已知可積分解的動力系統 |
| Fourier transform（Eqs. 9–10） | 在整段記錄上為常數；只有對線性、平穩的資料才有物理意義 |
| 短時 Fourier／wavelet | 受不確定性原理限制（論文引用 Gröchenig："The uncertainty principle makes the concept of an Instantaneous Frequency impossible"）；wavelet 的頻率解析度一律不佳，且仍然綁在諧波上 |
| Wigner–Ville distribution（Eqs. 11–12） | 繼承了 Fourier 的缺點；其一階矩在每個瞬間只給*一個*平均頻率，對管弦樂這類多成分資料並不合理 |

論文對不確定性反對意見的回應是：該原理是積分轉換的性質，所以靠*對相位微分*而得的頻率不受它約束。
論文也強調 IF 與 Fourier 頻率是不同的量：兩者沒有一一對應，而且除非先把訊號化為單成分的片段
（EMD 或 wavelet 投影的角色），否則訊號根本不一定有單值的 IF。

---

## 3. Analytic-signal 路線及其限制

### 3.1 Quadrature 與 Hilbert transform

*論文。* 對單成分訊號寫成

```math
x(t)=a(t)\cos\phi(t),\qquad x_q(t)=a(t)\sin\phi(t),
```

其中 $`x_q`$ 是 **quadrature**，定義為只對載波做的 90 度相位平移。IF 即 $`\dot\phi`$（Eq. 2）。
困難在於這一對 $`[a,\phi]`$ 並不唯一，也無法直接由資料算出。Gabor 的提議用 Hilbert transform
$`y=\mathcal H\{x\}`$ 建立 analytic signal $`z=x+iy=A\,e^{i\theta}`$（其中 $`A=\sqrt{x^2+y^2}`$，
Eqs. 15–17）來消除歧義，此時

```math
\omega(t)=\frac{d\theta}{dt}=\frac{1}{A^2}\bigl(x\,y'-y\,x'\bigr).
```

*論文。* 標準對 $`[A,\theta]`$ 是 quadrature 對 $`[a,\phi]`$ 的**替身（proxy）**。兩者實部相同，
但虛部一般不同，只有在非常簡單的情形下才會一致。振幅與相位的這種非唯一性，是關於 IF 的爭議的根源。
論文的另一個主張是：Hilbert transform 對每個 $`L^p`$ 函數都存在，並不代表由它得到的 IF 就有意義。

### 3.2 一個範例：平均不為零的訊號

*論文（Eqs. 21–23）。* 對 $`x=a+\cos\alpha t`$，Hilbert transform 為 $`\sin\alpha t`$，
analytic signal 為 $`a+e^{i\alpha t}`$，是複平面上以 $`a`$ 為圓心的單位圓。IF 是*繞原點*的角速度：

```math
\omega(t)=\frac{\alpha\,(1+a\cos\alpha t)}{1+2a\cos\alpha t+a^2}.
```

（Eq. (23) 印成分子是 $`\sin\alpha t`$；對相位微分得到的是 $`\cos`$，
下面的數字依 $`\cos`$ 的版本。）只有 $`a=0`$ 才回傳 $`\alpha`$。論文的結論是：要讓 analytic signal
有物理意義，資料必須是單成分、局部零平均、且對零軸對稱，而這些條件正是 EMD 或 wavelet 投影所提供的。

*本文*（$`\alpha=2\pi`$，所以完美的答案是 6.2832 rad/s；捨去前 100 與後 100 個樣本；
「measured」為 `hht.instantaneous_frequency`）：

| $`a`$ | 0 | 0.3 | 0.5 | 0.9 | 1.5 |
|---|---|---|---|---|---|
| min IF (rad/s)，實測 | 6.2832 | 4.8333 | 4.1889 | 3.3070 | -12.5355 |
| 閉式最小值：$`\alpha/(1+a)`$，$`a>1`$ 時為 $`\alpha/(1-a)`$ | 6.2832 | 4.8332 | 4.1888 | 3.3069 | -12.5664 |
| max IF (rad/s)，實測 | 6.2832 | 8.9748 | 12.5602 | 61.1532 | 2.5132 |
| 閉式最大值：$`\alpha/(1-a)`$，$`a>1`$ 時為 $`\alpha/(1+a)`$ | - | 8.9760 | 12.5664 | 62.8319 | 2.5133 |
| 平均 IF (rad/s) | 6.2832 | 6.2832 | 6.2832 | 6.2832 | 0.0000 |
| 負值樣本 | 0% | 0% | 0% | 0% | 26.50% |

$`a<1`$ 時，最小值 $`\alpha/(1+a)`$ 出現在 $`\cos\alpha t=1`$，最大值 $`\alpha/(1-a)`$ 出現在
$`\cos\alpha t=-1`$；$`a>1`$ 時，$`\cos\alpha t=-1`$ 處的值 $`\alpha/(1-a)`$ 為負，兩者角色互換。
用 $`\cos`$ 的閉式解與實測在 $`a=0`$ 時吻合到 $`3\times10^{-12}`$，$`a=0.3`$ 時 $`1.2\times10^{-3}`$，
$`a=0.5`$ 時 $`6.2\times10^{-3}`$（$`a=0.9`$ 與 $`1.5`$ 的較大值是尖峰處的有限差分誤差）；
用 $`\sin`$ 的版本在 $`a=0.3`$ 與 $`0.5`$ 時相差 4.6 與 13.7 rad/s。只要圓包住原點（$`a<1`$），
平均 IF 就是 $`\alpha`$；一旦圓不包住原點（$`a>1`$），平均為 0，此時 IF 有
$`1-\arccos(-1/a)/\pi=26.77\%`$ 的時間為負（實測 26.50%）。這就是論文歸咎於負頻率的機制：
它與 Gabor 捨去負頻率 Fourier 成分無關（論文稱那是誤解）；它是相位迴圈沒有繞過原點。
複平面的圖像見 [analytic_signal.zh-TW.md](analytic_signal.zh-TW.md)。

### 3.3 Bedrosian 與 Nuttall

*論文。* 兩個定理說明 Hilbert-transform 路線何時是精確的。

* **Bedrosian**（Eq. 24）：只要包絡是低通因子、載波是高通因子，即
  $`|\omega|>\omega_0`$ 時 $`\hat a(\omega)=0`$，且 $`\cos\theta`$ 的頻譜在 $`|\omega|<\omega_0`$ 時為零，則
  $`\mathcal H\{a(t)\cos\theta(t)\}=a(t)\,\mathcal H\{\cos\theta(t)\}`$。
  僅僅頻譜不重疊並不夠，兩個頻帶的高低順序也很重要（[bedrosian.zh-TW.md](bedrosian.zh-TW.md) 第 2 節）。
  論文的解讀：資料不僅要是單成分，還必須是**窄頻（narrow band）**，否則 AM 會污染 FM 部分。
  IMF 並不會自動滿足這一點，而且嚴格說來，除非做 band-pass，任何局部的 AM 變化都違反它。
  這是 [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 的主題，該篇證明了此定理並給出精確的誤差公式。
* **Nuttall**（Eqs. 25–28）：即使載波固定，還需要對*任意*相位函數 $`\phi(t)`$ 都有
  $`\mathcal H\{\cos\phi\}=\sin\phi`$，而 Bedrosian 並不保證這一點。Nuttall 的結果是：
  對 $`x=a\cos\phi`$，設其 Hilbert transform 為 $`x_h`$、quadrature 為 $`x_q`$，則

```math
E=\int\bigl(x_h(t)-x_q(t)\bigr)^2\,dt
```

是複訊號 $`x+ix_q`$ 負頻率部分能量的兩倍，所以 $`E=0`$ 是 Hilbert transform 等於 quadrature
的充分必要條件。論文列出這個指標的三個缺點：它需要（未知的）quadrature 頻譜；它是一個全域的數字，
說不出誤差發生在*哪裡*；它以能量為基礎，所以並不限制 IF 的誤差（Picinbono 的論點）。
論文的結論是：它對 Hilbert 路線的審慎態度有穩固的理論根據，而這條路線只有在資料被化為同時
滿足兩個條件的形式時才實用，這正是下面的正規化所要達成的。

*本文*（第 5.3 節）：「E = $`x+ix_q`$ 負頻率部分能量的 2 倍」這個恆等式在四個測試案例中都吻合到所印出的位數，
而且對 AM、FM 與 AM-FM 測試訊號 $`E`$ 為零（round-off，小於訊號能量的 $`3\times10^{-18}`$），
對相位為非線性的 intrawave 訊號則為 $`3.4\times10^{-3}`$。

---

## 4. 論文所陳述的方法（以及實作選擇）

所有方法都要求資料先化為 IMF；論文對每一個方法都明確這麼說。

### 4.1 以 spline 正規化做經驗式 AM/FM 分解（Sec. 3.1）

*論文的演算法。*

1. 找出 $`|x(t)|`$ 的所有局部極大值（取絕對值保證正規化後的資料對零軸對稱）。
2. 以三次 spline 穿過它們：即**經驗 envelope** $`e_1(t)`$。
3. 正規化 $`y_1=x/e_1`$（Eq. 29）。因為 spline 只穿過極大值，在振幅變化快的地方它可能低於某些資料點，
   所以 $`y_1`$ 仍可能超過 1。
4. 重複 $`y_n=y_{n-1}/e_n`$（Eq. 30），直到所有 $`|y_n|\le1`$。此時 $`F(t)=y_n=\cos\phi(t)`$
   即經驗 FM 部分（單位振幅），AM 部分為 $`A(t)=x/F=e_1e_2\cdots e_n`$（Eqs. 31–33），
   於是 $`x=A(t)\cos\phi(t)`$。

*論文的主張。* envelope 是唯一的，因為極值是固定的；它比 analytic signal 的模更平滑
（後者在非線性波形失真下會起伏）；當存在閉式解時它等於理論 envelope；通常兩到三次就夠；
過零點不會被移動。也可以改用 analytic signal 的模當正規化的分母，這保證不會低於資料，
但論文否決了這個做法，因為失真的波形會給出鋸齒狀的模。論文還提到單調 Hermite spline
（因為斜率不連續而否決）。

*實作選擇*（論文沒有規定）：三次 spline 用 `hht.natural_cubic_spline`；
兩個端點的 knot 取端點樣本與最近極大值兩者中較大的；除法對 envelope 設一個極小的下限；
迭代在 $`\max|y_n|\le1+10^{-6}`$ 時停止（最多 50 次）；$`|y|`$ 的極大值取在樣本格點上。

### 4.2 Direct quadrature（DQ，Sec. 3.2）

*論文。* 有了 $`F=\cos\phi`$，quadrature 不需任何積分轉換就能得到：

```math
\sin\phi=\sqrt{1-F^2}\qquad(\text{Eq. 34}),
```

而相位來自四象限反正切（Eq. 35），不是 $`\arccos F`$，因為後者只回傳 $`[0,\pi]`$ 內的角度，
在 unwrap 之前需要一個額外且容易出錯的翻轉步驟。IF 是 unwrapped 相位的微分，
可再用三點 median filter 平滑（論文的預設）。論文宣稱的性質：沒有 Hilbert transform、沒有積分、
與一階導數一樣局部、一旦 $`F`$ 被完美正規化對任何相位函數都精確（因此 $`E`$ 恆為 0）。
論文承認的弱點：極值附近不穩定（那裡 $`1-F^2`$ 接近零），以及對稀疏取樣敏感，
對此論文建議用局部 spline 補點。

*實作選擇。* Eq. (35) 印成 $`F`$ 除以 $`\sqrt{1-F^2}`$，字面上就是 $`\cot\phi`$；
程式實作的是四象限的 $`\arctan2(\sin\phi,\cos\phi)`$，這與上下文的描述相符。
$`\sin\phi`$ 的正負號逐段決定（$`F`$ 的極大值之後到下一個極小值為止為正，極小值之後為負），
開根號前把 $`F`$ 截到 $`[-1,1]`$，微分用 `np.gradient`，median filter 在微分之後施加。
選用的 `up` 參數會在正規化前先對資料做 spline 升取樣、之後再抽取，這是依照論文對稀疏資料的補救辦法（這裡用 8 倍）。

### 4.3 Normalized Hilbert transform（NHT，Sec. 3.3）

*論文。* 不對 $`x`$ 而是對經驗載波 $`F`$ 做一般的 Hilbert transform。因為 $`F`$ 振幅為 1，
Bedrosian 條件自動成立，由振幅極小處造成的負 IF 也就消失。指標

```math
E(t)=\bigl(|z(t)|-1\bigr)^2
```

（Eq. 36；$`z`$ 為 $`F`$ 的 analytic signal）*局部地*度量 Hilbert transform 離 quadrature 有多遠
（模恰好為 1 的一對才是 quadrature 對）。論文把剩下的誤差歸因於兩個來源：振幅劇烈變化或極小處的正規化不良，
以及非線性相位（Nuttall 項）。結論：NHT 的數值穩定性略好於 DQ，而資料夠密時 DQ 更準。

### 4.4 Teager energy operator（TEO，Sec. 3.4）

*論文。* 對 $`x=a\sin\omega t`$ 定義 $`\psi(x)=\dot x^2-x\ddot x`$。則 $`\psi(x)=a^2\omega^2`$ 且
$`\psi(\dot x)=a^2\omega^4`$，因此

```math
\omega=\sqrt{\frac{\psi(\dot x)}{\psi(x)}},\qquad a=\frac{\psi(x)}{\sqrt{\psi(\dot x)}}\qquad(\text{Eqs. 38–40}).
```

對 AM-FM 訊號這只是近似。優點：極度局部（約五個相鄰樣本）、不需轉換。缺點：它假設單一線性諧波成分，
所以遇到振幅調變就失效，遇到 intrawave 頻率調變更糟；它需要 band-pass 過或 IMF 的資料。
論文把最後一個缺點轉為用途：TEO 的異常行為可以標示非線性波形失真。

*實作選擇。* 對 $`x`$ 與 $`\dot x`$ 使用中央差分（`np.gradient`）；比值非正的樣本回傳 0。

### 4.5 Generalized zero-crossing（GZC，Sec. 3.5）

*論文。* 把所有過零點與局部極值視為關鍵點。關鍵點之間的區間給出三種週期估計：
四個整週期類別 $`T_{4j}`$（上升過零到下一個上升過零、下降到下降、極大到極大、極小到極小；權重 1）、
兩個半週期類別 $`T_{2j}`$（過零到下一個過零、極值到下一個極值；權重 2）、
以及一個四分之一週期類別 $`T_1`$（極值與相鄰過零之間；權重 4）。
每個瞬間每個類別恰有一個值，平均頻率就是 Eq. (41) 的加權組合。也可以得到這七個值的標準差。

論文的主張：它是最直接、最穩健的定義，局部到四分之一波長，不需轉換或微分；但它無法顯示 intrawave modulation
或諧波失真，所以除非波形不對稱，否則它對任何波形都回傳與弦波相同的頻率。論文把 GZC 當作基準的「平均值」：
凡是在平均上與它差很多的方法，就被認為是錯的。

*實作選擇。* Eq. (41) 印成
$`\tfrac1{12}\bigl(1/T_1+\sum 1/T_{2j}+\sum 1/T_{4j}\bigr)`$，當 $`T`$ 是各區間的原始長度
（四分之一、半個與整個週期）時它是正確的：對週期為 $`P`$ 的弦波，
它給出 $`\tfrac1{12}(4+2\cdot2+4)/P=1/P`$。文字所說的權重 4、2、1 其實已經包含在內：
把區間換算成整個週期是乘上 4、2 或 1，而權重正好是同一個係數，
所以權重$`\times`$(1/(係數$`\times T`$)) 就等於 $`1/T`$。程式碼正是這樣做的
（換算成整個週期、加權 4、2、1、除以總權重 12），因此與 Eq. (41) 一致。
唯一的實作選擇是在每個樣本上除以當下可用的權重，使它在記錄兩端（某些區間不存在處）仍有定義。
過零點以線性內插定位，極值以通過三個樣本的拋物線定位。

### 4.6 論文中的其他項目

* **視窗法。** 未正規化的 IMF 可以在窄視窗內分析，並把窗內振幅限制在一定範圍；論文說這能改善結果，
  但只是補丁而非真正的解法，且難以實作。
* **AM 與 FM 表示（Sec. 5）。** 一旦分離出 $`x=A\cos\phi`$，就可以為 FM 部分建立 Hilbert spectrum（通常的那種），
  也可以為 AM 部分（$`A`$ 本身再用 EMD 分解）另建一張。拍頻對
  $`\cos at+\cos bt=2\cos\frac{a+b}2t\,\cos\frac{a-b}2t`$（Eqs. 43–44）於是是一個頻率 $`(a+b)/2`$ 的載波
  加上整流餘弦的 envelope，而不是兩個成分；論文認為選擇 Fourier 或 Hilbert 的描述，
  應看哪個更熟悉、更有啟發，因為兩者都正確。見第 5.6 節。
* **Ensemble EMD。** EEMD 的 IMF 總帶有一點殘餘雜訊，可能使 spline envelope 過衝；論文的初步建議是對 EEMD 的輸出用一般的 analytic signal，
  次佳選擇是 Hermite 或線性 spline。
* **對 IF 的誤解（Sec. 6）。** 離散的線譜與連續的 IF 是同一筆資料的兩種看法（諧波對 intrawave modulation；
  拍頻對 AM-FM），並不矛盾；而且 IF 的值不必與任何 Fourier 頻率一致。

---

## 5. 實驗

下文中的「誤差」都是與已知真實 IF 的差，以內部樣本的 rms 表示。多出的兩列 `NHT8` 與 `DQ8`
是在 8 倍 spline 升取樣後的資料上執行 NHT 與 DQ。

### 5.1 乾淨訊號

四個訊號，$`f_s=200`$ Hz，$`T=10`$ s：

* **AM：** $`(1+0.5\cos2\pi1.1t)\cos2\pi10.3t`$；真實 IF 為 10.3 Hz。
* **FM：** $`\cos(2\pi10.3t+3\sin2\pi0.7t)`$；IF 為 $`10.3+2.1\cos2\pi0.7t`$。
* **AM-FM：** 以上兩者的乘積。
* **Intrawave：** $`\cos(\varphi+0.5\sin\varphi)`$，$`\varphi=2\pi5t`$；IF 為
  $`5(1+0.5\cos\varphi)`$，範圍 2.5–7.5 Hz（非線性波形）。

IF 的 RMS 誤差（Hz）：

| 方法 | AM | FM | AM-FM | intrawave |
|---|---|---|---|---|
| HT（一般 analytic signal） | < 5e-5 | 0.0001 | 0.0001 | 0.2281 |
| NHT | 0.0023 | 0.0041 | 0.0046 | 0.2281 |
| DQ | 0.3940 | 0.3939 | 0.3956 | **0.0115** |
| GZC | 0.0954 | 0.0472 | 0.1070 | 1.1836 |
| TEO | 0.1752 | 0.2041 | 0.2024 | 0.6570 |
| NHT8 | 0.0059 | 0.0058 | 0.0056 | 0.2289 |
| DQ8 | 0.0107 | 0.0170 | 0.0170 | **0.0070** |

誠實地讀這張表：

* 在三個窄頻訊號上，一般的 analytic signal 基本上是精確的，因為它們滿足 Bedrosian 條件
  （包絡的最高頻率 1.1 Hz 遠低於載波）。**正規化在那裡沒有幫助，反而增加一點誤差**（0.002–0.005 Hz），
  來自 spline envelope。論文支持 NHT 與 DQ 的理由，在表現良好的資料上看不出來。
  這是理論所預期的，並不是對論文的反例：論文的批評針對的是違反 Bedrosian 或 Nuttall 條件的資料，
  而那正是下面幾個方法會分出高下的情況（Duffing 模型、intrawave 訊號）。窄頻、調變緩慢的訊號
  正是一般 analytic signal 已經夠用的範圍（見 [bedrosian.zh-TW.md](bedrosian.zh-TW.md)）；
  所以這張表檢查的是這些實作在那裡沒有造成傷害，而不是它們勝出。
* 在 intrawave 訊號上，analytic signal 與 NHT 的誤差相同（0.2281 Hz）：該訊號本來就是單位振幅，
  正規化什麼也沒改變，毛病在於非線性相位（Nuttall 項）。避開 Hilbert transform 的 DQ 則很準
  （0.0115 Hz，升取樣後 0.0070 Hz）。這與論文支持 DQ 的論點一致。
* GZC 對四分之一波長取平均：在 AM 與 FM 上不錯，但在 intrawave 訊號上其範圍是 4.44–6.00 Hz，
  真實為 2.50–7.50 Hz（標準差 0.75 Hz 對 1.77 Hz）：它回報的是平均（5.03 對 5.00），而非調變，一如論文所說。
* **未升取樣的 DQ 在平滑資料上表現不佳**（每週期 19.4 個樣本時為 0.39 Hz，約頻率的 4%）。
  一個可能的原因，與論文對稀疏資料的警告一致：取樣到的峰值以不一的量低於真正的峰值，
  使正規化把載波的頂端壓平，而極值附近的 $`\sqrt{1-F^2}`$ 又放大這個誤差
  （此機制沒有另外單獨檢驗；下面 8 倍的結果支持這個解釋）。8 倍升取樣把誤差降到 0.011–0.017 Hz。
  不同取樣率的掃描見習題 2。所以在這個取樣密度下，論文的補救辦法是必要的，不是選用的。
* TEO 在四個訊號上都有誤差：即使對純 10.3 Hz 弦波也有 0.18 Hz 的偏差
  （一個離散化效應，在習題 3 推導），再加上對 AM 真正的近似誤差，以及對 intrawave 調變的大誤差。

### 5.2 雜訊

在 AM-FM 訊號（單位尺度的振幅）上加入標準差為 $`\sigma`$ 的白高斯雜訊，各方法直接施加於含雜訊的資料。RMS 誤差（Hz）：

| 方法 | $`\sigma=0.01`$ | $`\sigma=0.05`$ |
|---|---|---|
| HT | 0.2739 | 1.3901 |
| NHT | 0.2744 | 1.4895 |
| DQ | 0.6203 | 2.9357 |
| GZC | **0.1584** | 6.2815 |
| TEO | 0.8820 | 4.2435 |
| NHT8 | 0.5202 | 258.8087 |
| DQ8 | 0.6213 | 93.4618 |

所有方法都迅速劣化，這對任何要對相位微分的估計都是預期之內；論文並未宣稱它們對雜訊穩健。
失效的分布很有啟發：在 $`\sigma=0.01`$ 時 GZC 最好，但在 $`\sigma=0.05`$ 時，
假的極值與過零點使它成為五個直接方法中最差的（6.3 Hz），而對含雜訊資料做 spline 升取樣則是災難
（數十到數百 Hz）。實務上，雜訊必須在估計 IF 之前處理（EEMD、限頻），這也是論文說它的方法適用於 IMF 的原因。

### 5.3 正規化與誤差指標

經過 $`n`$ 次正規化後最大的 $`|y_n|`$（在 $`10^{-6}`$ 停止）：

| 訊號 | $`\max\|y_1\|`$ | $`\max\|y_2\|`$ | $`\max\|y_3\|`$ | 次數 | $`A`$ 的 rms 誤差 |
|---|---|---|---|---|---|
| 純弦波 | 1.0000 | 1.0000 | 1.0000 | 1 | 0.0057 |
| AM | 1.0167 | 1.0000 | 1.0000 | 2 | 0.0060 |
| AM-FM | 1.0147 | 1.0000 | 1.0000 | 2 | 0.0068 |
| intrawave | 1.0000 | 1.0000 | 1.0000 | 1 | 0.0000 |
| Duffing（第 5.4 節） | - | - | - | 2 | 0.0276 |

論文所說的兩到三次得到驗證（這裡是一到兩次），而且第一次的確會在振幅變化處留下一些大於 1 的樣本（AM 最多超過 1.7%）。

論文宣稱經驗 envelope 比 $`|z|`$ 平滑，這取決於訊號。對乾淨的 AM-FM 訊號，沒什麼可看的：$`|z|`$ 是精確的
（誤差小於 $`10^{-4}`$），spline envelope 反而*較差*（0.0068）。對真實振幅為 1 的 intrawave 訊號，
spline envelope 是精確的，而 $`|z|`$ 會起伏（rms 偏差 0.0338，peak-to-peak 0.0555）。
對下面的 Duffing 模型，經驗 envelope 的 rms 誤差為 0.0276，$`|z|`$ 為 0.1078。

第 3.3 節的誤差指標（內部；$`E/\text{energy}`$ 是 Nuttall 積分除以訊號能量，使用*真實的* quadrature）：

| 訊號 | 平均 $`E_{\rm NHT}(t)`$ | 最大 $`E_{\rm NHT}(t)`$ | Nuttall $`E/\text{energy}`$ |
|---|---|---|---|
| AM | 3.3e-5 | 1.7e-4 | 1.5e-27 |
| FM | 3.8e-5 | 3.4e-4 | 3.4e-19 |
| AM-FM | 3.8e-5 | 3.4e-4 | 2.2e-18 |
| intrawave | 1.1e-3 | 3.1e-3 | 3.4e-3 |

兩個指標在 Bedrosian 成立處都接近零，在 intrawave 訊號上較大，正如所應有。但它們並不能為 *IF 誤差*排序：
Duffing 模型的 NHT 指標平均 0.0465、最大 0.364（很大），其 NHT 的 IF 誤差卻只有 0.0028 Hz rms；
而 AM-FM 的指標 3.8e-5 卻與 IF 誤差 0.0046 Hz 並存。論文自己也說這個指標只是必要條件的指引，並非 IF 誤差的度量；這些數字與此一致。

### 5.4 論文的衰減 chirp Duffing 模型

這是論文的驗證函數，依此處的讀法為 Eq. (42)（$`t=0,1,\dots,1024`$，取樣率 1）：

```math
x(t)=e^{-t/256}\cos\Bigl(\frac{\pi}{64}\Bigl(\frac{t^2}{512}+32\Bigr)+0.3\sin\Bigl(\frac{\pi}{32}\Bigl(\frac{t^2}{512}+32\Bigr)\Bigr)\Bigr).
```

真實 IF 是相位的解析微分（從 0 升到最大 0.0496 Hz，並帶有振盪）。內部（兩端各捨去 50 個樣本）的 RMS 與最大 IF 誤差：

| 方法 | rms (Hz) | max (Hz) | 負值樣本 |
|---|---|---|---|
| HT | 0.0168 | 0.2454 | 5.73% |
| NHT | 0.0028 | 0.0082 | 0% |
| DQ | **0.0008** | 0.0086 | 0% |
| GZC | 0.0075 | 0.0177 | 0% |
| TEO | 0.0124 | 0.0350 | 0% |
| DQ8 | **0.0002** | 0.0029 | 0% |

在整段記錄上，HT 的 IF 有 7.4% 的樣本為負，TEO 則有 25.1% 恰為 0。在接近尾端的視窗 $`t=850`$–$`950`$，
rms 誤差為 HT 0.0316、NHT 0.0047、DQ 0.0015、GZC 0.0117、TEO 0.0185。

![duffing](figures/huangif_duffing.png)

*上：整段記錄。下：尾端附近的放大。真值（黑）被 DQ 蓋住；HT（紅）變成負值；GZC（橄欖綠）近乎平直；
TEO（綠）在零處被截斷並過衝。*

還保留了多少 intrawave modulation？每個 IF 減去其 31 點移動平均後（內部）的標準差：
真值 0.0082、DQ 0.0078、NHT 0.0052、GZC 0.0002、HT 0.0132、TEO 0.0155。NHT 調變不足
（0.0052 對 0.0082），GZC 基本上完全沒有，這兩點都與論文的描述一致（論文稱 NHT 的值調變不足）。
不過 GZC 的平均是對的：0.0156 Hz，真實平均為 0.0157 Hz。

振幅誤差（相對於 $`e^{-t/256}`$ 的 rms）：spline envelope 0.0276、$`|z|`$ 0.1078、TEO 0.2242。
analytic signal 的模是真實振幅的 0.03 到 3.4 倍（整段記錄上最高到 6.6，那裡記錄兩端之間的跳變造成傷害）。

**與論文的一致性。** 論文 Figs. 16–20 的排序得到重現：DQ 最好、NHT 明顯優於 HT、HT 在尾端出現負值、
GZC 是穩定的平均、TEO 不穩並出現零。這裡的 TEO 以 rms 來看不是最差的（HT 才是，0.0168 對 0.0124），
不過 TEO 的振幅誤差最差；論文的比值圖（Figs. 19–20）不在此重現。

**Arccosine／arctangent 的比較**（論文 Figs. 21–22）：不做 segment-sign 這一步時，
以 arccosine 為基礎的相位給出 rms 0.0262 Hz 與 49% 的負 IF 樣本，
四象限的版本則為 0.0015 Hz（加 median filter 為 0.0008 Hz），與論文的結論相同。

### 5.5 兩個成分

$`x=\cos2\pi4t+0.5\cos2\pi16.3t`$。直接施加於原始的和（真值取較大的 4 Hz 成分）時，沒有任何方法可用：
rms 誤差 HT 4.77、GZC 8.46、TEO 15.72、DQ 23.49、NHT 45.76 Hz；HT 有 21.8% 的樣本為負。
用 EMD 把它拆成兩個 IMF 之後，情況改觀（rms，Hz）：

| IMF | HT | NHT | DQ | GZC | TEO |
|---|---|---|---|---|---|
| 1（16.3 Hz） | 0.0829 | 0.0768 | 0.8227 | **0.0460** | 0.7043 |
| 2（4 Hz） | 0.0312 | 0.0312 | 0.0463 | **0.0175** | 0.1225 |

這就是論文的前提（先化為單成分），得到了實證。IMF 層級的誤差對 HT、NHT 與 GZC 都很小；
未升取樣的 DQ 在 IMF 1 上吃虧（每週期 12 個樣本）。

### 5.6 拍頻對（論文 Eqs. 43–44）

$`\cos2\pi9t+\cos2\pi11t=2\cos2\pi10t\,\cos2\pi t`$。經過經驗 AM/FM 分離（2 次），載波 $`F`$ 的 IF 中位數為
10.0023 Hz，1800 個內部樣本中有 234 個偏離超過 1 Hz：那是包絡 $`|2\cos2\pi t|`$ 觸及零、載波變號之處的尖峰。
它們的 $`\pi`$ 相位跳變把平均推高到 11.0000 Hz（unwrap 把它們算成前進），所以*中位數*才是誠實的摘要。
經驗 AM 在整段記錄上有 20 個極大值，平均間距 0.4984 s（2.006 Hz）：整流餘弦在每個拍頻週期有兩個峰。
它與 $`|2\cos2\pi t|`$ 的 rms 差為 0.0184。原始和的一般 analytic signal 幾乎處處為 10 Hz，
但在零點附近於 $`-44.58`$ 與 60 Hz 之間擺盪（1.72% 的樣本為負）。

![beating](figures/huangif_beating.png)

*上：資料與經驗 AM（整流餘弦，帶有 spline 形成的淺極小）。下：經驗載波的 IF（藍），
對照原始和的一般 analytic signal（紅）。*

所以同一筆資料可以描述為兩條 Fourier 譜線（9 與 11 Hz），或描述為 10 Hz 載波加上 1 Hz 的整流 envelope。
論文的立場是兩者都正確。數字顯示第二種描述是可計算的，代價是 $`\pi`$ 的相位跳變。

![normalization](figures/huangif_normalization.png)

*AM-FM 測試訊號的經驗 AM/FM 分離：穿過 $`|x|`$ 極大值的 spline envelope（上）、
第一次正規化（中；有幾個樣本超過 1）、兩次之後的載波與乘積 envelope（下）。*

---

## 6. 論文的主張與重現的結果

| 論文的主張 | 本文的狀況 |
|---|---|
| 對違反 Bedrosian／Nuttall 的資料，analytic-signal IF 給出負值或狂亂的值 | 在 Duffing 模型（5.7% 為負）與常數偏移的範例上重現；在乾淨的窄頻訊號上沒有，那裡它是精確的 |
| NHT 去除負 IF 並優於 HT | 重現（Duffing：負值 0%，rms 由 0.0168 降到 0.0028）；在乾淨訊號上 NHT 略差於 HT |
| DQ 最準確 | 在 Duffing（0.0008 Hz）與 intrawave（0.0115 Hz）上重現；在每週期約 19 個樣本的平滑資料上，除非做 spline 升取樣，**不是**如此 |
| DQ 需要 arctangent 而非 arccosine，median filter 有幫助 | 重現（沒有象限步驟時 49% 為負樣本；加 median 後 0.0015 降到 0.0008） |
| TEO 在振幅與波形失真下失效 | 重現（intrawave 0.6570 Hz；Duffing 上出現零）；TEO 還帶有 $`\sin(\omega\Delta)/\Delta`$ 的有限差分偏差 |
| GZC 是穩健的平均，但沒有 intrawave 細節 | 重現（Duffing 平均 0.0156 對 0.0157；intrawave 標準差 0.75 對 1.77），但在 $`\sigma=0.05`$ 時它是最差的直接方法 |
| Spline envelope 比 $`\|z\|`$ 更平滑、更好 | 在 Duffing 與 intrawave 上重現，在乾淨的 AM-FM 訊號上沒有 |
| 正規化兩到三次內收斂 | 重現（一到兩次） |
| 以能量為基礎的誤差指標只是指引，不是 IF 誤差 | 與這些數字一致 |
| 印出的公式 (23)、(35)、(41) | (23) 與 (35) 需要 3.2 與 4.2 節所述的修正，才與文字及數字相符；(41) 照印出的形式是正確的 |

---

## 7. 對 HHT 的意義

1. **對形態良好的 IMF 用一般的 analytic signal。** 對窄頻 IMF 它是精確的，而正規化的方法只增加小誤差。
   本 repository 的 `hht.instantaneous_frequency` 就是這個選擇。
2. **當波形非線性或振幅有很深的極小時，與 DQ 比較。** Duffing 與 intrawave 的案例顯示了失效模式
   （負 IF、來自 Nuttall 項的系統性誤差）。先做 spline 升取樣（這裡用 8 倍），
   除非資料每個週期有好幾十個樣本（論文自己的但書）。
3. **檢查 Bedrosian 與 Nuttall 指標，但不要把它們當成 IF 誤差。**
   對正規化載波而言，$`E(t)=(|z|-1)^2`$ 是標示可疑區域的廉價局部旗標。
4. **GZC 是 IMF 平均頻率的良好 sanity baseline**；論文也是這樣用它。
5. **負 IF 是症狀**，不是 Gabor 的假象：成因要嘛是兩個過零點之間有多個極值，要嘛是振幅變化違反 Bedrosian。
   它表示資料不是 IMF，或表示應該做正規化。
6. **IF 不是 Fourier 頻率。** 不要期待線譜與 IF 的值吻合；
   諧波與 intrawave modulation 是同一個波形的兩種描述。

---

## 8. 習題

1. 對 $`x=a+\cos\alpha t`$，推導 Eq. (23) 的 analytic-signal IF，並證明其最小值與最大值為 $`\alpha/(1+a)`$ 與
   $`\alpha/(1-a)`$。$`a`$ 為何時 IF 在某處為負？佔多少比例的時間？其平均為何？
2. 推導 $`\sin\phi=\sqrt{1-F^2}`$，並說明為何 $`\sin\phi`$ 的正負號必須另外提供。
   利用所印出的數字，比較 arccosine 與 arctangent 的相位復原，再描述 DQ 的準確度如何隨每週期樣本數改變，
   以及 8 倍升取樣的補救辦法達成了什麼。
3. 對 $`x=\cos\omega t`$ 證明 $`\psi(x)=\omega^2`$ 與 $`\psi(\dot x)=\omega^4`$。接著證明使用中央差分
   （`np.gradient`）時，TEO 回傳的是 $`\sin(\omega\Delta)/\Delta`$ 而不是 $`\omega`$（$`\Delta`$ 為取樣間隔），
   並與數個取樣率下的實測值比較。TEO 對 AM 訊號的表現如何？
4. 利用 GZC 的權重，證明對純弦波每個類別都給出相同的頻率，並說明為何在 intrawave 訊號上 GZC 只回傳平均。
   引用實測的範圍。
5. 為什麼第一次正規化可能留下 $`|y_1|>1`$？為什麼第二次就收斂？利用 AM 與 AM-FM 訊號實測的 $`\max|y_1|`$。
6. 對拍頻對 $`\cos2\pi9t+\cos2\pi11t`$，寫出 AM/FM 形式，說明經驗分解應回傳什麼，
   並解釋為何載波的平均 IF 是 11 Hz 而中位數是 10 Hz。

---

## 9. 解答

### 習題 1

令 $`y=\mathcal H\{x\}=\sin\alpha t`$（常數的 Hilbert transform 為零），
$`z=a+\cos\alpha t+i\sin\alpha t=a+e^{i\alpha t}`$。則
$`\omega=(x\,y'-y\,x')/A^2`$，其中 $`x=a+\cos\alpha t`$、$`x'=-\alpha\sin\alpha t`$、$`y'=\alpha\cos\alpha t`$：

```math
x\,y'-y\,x'=\alpha\bigl(a\cos\alpha t+\cos^2\alpha t+\sin^2\alpha t\bigr)=\alpha\,(1+a\cos\alpha t),
\qquad A^2=1+2a\cos\alpha t+a^2 .
```

令 $`c=\cos\alpha t`$、$`g(c)=\alpha(1+ac)/(1+2ac+a^2)`$。它對 $`c`$ 的導數為
$`\alpha a(a^2-1)/(1+2ac+a^2)^2`$，所以當 $`|a|<1`$（$`a>0`$）時函數對 $`c`$ 單調遞減：
極值發生在 $`c=\pm1`$，得到最小值 $`g(1)=\alpha/(1+a)`$ 與最大值 $`g(-1)=\alpha/(1-a)`$。
$`a>1`$ 時函數遞增（極點 $`c=-(1+a^2)/2a`$ 落在 $`[-1,1]`$ 之外），所以 $`g(-1)=\alpha/(1-a)<0`$
是最小值，$`g(1)`$ 是最大值。

IF 在 $`1+ac<0`$ 處為負，即 $`c<-1/a`$，只有 $`a>1`$ 時才可能。此時負的時間比例就是一個週期中
$`\cos\alpha t<-1/a`$ 所佔的比例，即 $`1-\arccos(-1/a)/\pi`$。$`\dot\theta`$ 在一個週期上的平均，
等於 $`2\pi`$ 乘以 $`z`$ 繞原點的纏繞數再除以週期，所以 $`a<1`$（圓包住原點）時為 $`\alpha`$，
$`a>1`$ 時為 0。

實測（$`\alpha=2\pi`$；表見第 3.2 節）：$`a=0.5`$ 時 IF 的範圍是 4.1889–12.5602 rad/s，
對照 $`\alpha/(1+a)=4.1888`$ 與 $`\alpha/(1-a)=12.5664`$；$`a=1.5`$ 時範圍是 $`-12.5355`$ 到 2.5132
（閉式解 $`-12.5664`$、2.5133），平均 0.0000，負值佔 26.50% 的時間，對照 $`1-\arccos(-2/3)/\pi=26.77\%`$
（差額來自兩端各捨去的 100 個樣本與有限取樣）。只有 $`a=0`$ 才恰好回傳 $`\alpha`$。

### 習題 2

設 $`x=A\cos\phi`$，正規化載波 $`F=\cos\phi`$，則 $`\sin^2\phi=1-F^2`$，所以 $`|\sin\phi|=\sqrt{1-F^2}`$。
平方根只回傳非負的分支，而 $`\sin\phi`$ 在 $`F`$ 下降時為正、上升時為負，
所以正負號必須取自 $`F`$ 的單調區段（demo 用 $`F`$ 的極值來切換）。單用 arccosine 只回傳 $`[0,\pi]`$ 的角度，是同樣的歧義。

在 AM-FM 訊號上實測（$`f_s=200`$ Hz）：arccosine 的 rms 誤差 14.2019 Hz，50.06% 的樣本為負
（unwrapped 相位不遞增）；arctangent 為 0.7974 Hz；arctangent 加三點 median filter 為 0.3956 Hz。

純 FM 的 DQ rms 誤差對取樣率（載波 10.3 Hz，Hz）：

| $`f_s`$ | 每週期樣本數 | DQ 原始 | DQ + median | DQ + median，8 倍升取樣 | NHT |
|---|---|---|---|---|---|
| 400 | 38.8 | 0.5761 | 0.3023 | 0.0104 | 0.0012 |
| 200 | 19.4 | 0.7964 | 0.3939 | 0.0170 | 0.0041 |
| 100 | 9.7 | 1.1225 | 0.6045 | 0.0414 | 0.0107 |
| 60 | 5.8 | 1.3855 | 0.6069 | 0.1325 | 0.0810 |
| 40 | 3.9 | 4.9453 | 4.4953 | 0.5139 | 0.0633 |

取樣越稀疏，誤差穩定地增加；median filter 把它減半；在正規化前先用內插 spline 對資料升取樣，
則去掉其中大部分（每週期 19.4 個樣本時由 0.3939 降到 0.0170）。在這些測試中，對平滑資料而言 NHT 比 DQ 穩定，
這與論文所說 NHT 的數值穩定性略好相符。機制在於 $`\sqrt{1-F^2}`$ 在極值附近的行為：
$`F`$ 在 $`F=1`$ 附近的誤差 $`\epsilon`$ 會變成階數 $`\sqrt{2\epsilon}`$ 的相位誤差。

### 習題 3

對 $`x=\cos\omega t`$：$`\dot x=-\omega\sin\omega t`$、$`\ddot x=-\omega^2\cos\omega t`$，
所以 $`\psi(x)=\omega^2\sin^2\omega t+\omega^2\cos^2\omega t=\omega^2`$。對 $`\dot x`$（振幅 $`\omega`$、頻率 $`\omega`$）
施加 $`\psi`$ 得 $`\omega^2\cdot\omega^2=\omega^4`$，所以 $`\sqrt{\psi(\dot x)/\psi(x)}=\omega`$。

用中央差分時，每次微分把頻率 $`\omega`$ 的弦波乘上 $`\omega s`$（其中 $`s=\sin(\omega\Delta)/(\omega\Delta)`$），而不是 $`\omega`$。
因此 $`\psi(x)=\omega^2s^2`$、$`\psi(\dot x_{\rm est})=\omega^4s^4`$，估計值為 $`\omega s=\sin(\omega\Delta)/\Delta`$。
3 Hz 弦波的實測 IF：200 Hz 取樣為 2.99556 Hz、50 Hz 為 2.92944、20 Hz 為 2.57518，
與預測值 $`\sin(2\pi\,3\Delta)/(2\pi\Delta)`$ 吻合到所印的五位數（2.99556、2.92944、2.57518）。
第 5.1 節中 10.3 Hz 弦波在 200 Hz 取樣下的 0.18 Hz 誤差就是同一個偏差。

對衰減弦波 $`e^{-\gamma t}\cos\omega t`$，連續算子回傳 $`\sqrt{\omega^2+\gamma^2}`$：$`\gamma=0.5`$ 時為 3.00106 Hz；
實測平均 2.9966 Hz，就是它減去 200 Hz 取樣的離散化偏差（$`-0.00444`$ Hz）。

對 AM，TEO 只是近似。AM 1 Hz、$`m=0.5`$、載波 10 Hz 的訊號在 200 Hz 取樣下 IF 介於 9.7102 與 9.8850 Hz
（rms 誤差 0.1613 Hz）；在 2000 Hz 取樣下，離散化偏差幾乎消失，TEO 的 IF 仍然分布在
9.8556–10.0523 Hz（rms 誤差 0.0474 Hz），這個誤差確實來自振幅調變。同一個訊號上，一般 analytic signal 的 rms 為 5.1e-13。

### 習題 4

取 $`x=\sin\omega t`$，週期 $`T=2\pi/\omega`$。上升過零每 $`T`$ 一次，下降過零、極大、極小也是，
所以四個 $`T_{4j}`$ 都給出 $`1/T`$。過零點以間隔 $`T/2`$ 上升／下降交替，極值也以 $`T/2`$ 交替，
所以兩個 $`T_{2j}`$（半週期類別，乘以 2 換算）都給出 $`1/T`$。從極值到相鄰過零需 $`T/4`$，
所以四分之一週期類別（乘以 4 換算）給出 $`1/T`$。權重 4、2、1 與個數 1、2、4 的總權重為 12，
加權平均為 $`(4+2\cdot2+4)/(12\,T)=1/T`$，正是正確的頻率。（對純 10.3 Hz 弦波實測：rms 誤差 0.0020 Hz，最大 0.0030 Hz。）

GZC 只量測關鍵點之間的時間。具有 intrawave modulation 的訊號（這裡是 $`\cos(\varphi+0.5\sin\varphi)`$，
其 IF 在 2.5 與 7.5 Hz 之間擺盪）的極值與過零點，相對於 5 Hz 弦波只是輕微位移，
所以每個區間都接近平均週期。實測：真實 IF 範圍 2.500–7.500 Hz（標準差 1.7678），
GZC 4.444–6.002 Hz（平均 5.0282，標準差 0.7546），DQ 2.541–7.459 Hz（平均 5.0000，標準差 1.7584）。
GZC 復原了平均而丟失大部分的調變；DQ 則幾乎全部保留。

### 習題 5

spline 穿過 $`|y|`$ 的*取樣到的*極大值。在 knot 之間，三次 spline 可能低於資料，尤其是振幅變化快之處，
而且 knot 本身只是取樣到的峰值，不是連續的峰值，所以 $`y_1=x/e_1`$ 有些樣本會超過 1。
實測：$`\max|y_1|=1.0167`$（AM）與 1.0147（AM-FM）。

在第 1 次的 knot 處 $`|y_1|=1`$ 恰好成立，所以過衝只出現在 knot 之間而且很小。因此第二次的 envelope $`e_2`$ 與 1 相差約 0.02 以內。
第二次因此只需去除階數約 0.017 的誤差，剩下的是二階小量，而其後的過衝小於 $`10^{-6}`$：兩種情形下
$`\max|y_2|=1.0000`$（2 次）。振幅本來就固定的純弦波與 intrawave 訊號只需一次（1.0000）。
以 $`e_1e_2`$ 復原的振幅，rms 誤差為 0.0060（AM）與 0.0068（AM-FM），這就是用穿過取樣峰值的 spline 所付出的代價。

### 習題 6

$`\cos2\pi9t+\cos2\pi11t=2\cos2\pi10t\,\cos2\pi t`$（和化積，$`(a+b)/2=10`$ Hz、$`(a-b)/2=1`$ Hz）。
單位振幅載波的 AM/FM 分解為 $`A=|2\cos2\pi t|`$ 與 $`F=\mathrm{sgn}(\cos2\pi t)\cos2\pi10t`$：
包絡必須為正，所以餘弦的正負號被移進載波，載波在 $`\cos2\pi t`$ 的每個零點（每秒兩次）翻轉 $`\pi`$。

實測：正規化 2 次；經驗 AM 在整段記錄上有 20 個極大值，間距 0.4984 s（2.006 Hz），與 $`|2\cos2\pi t|`$ 的 rms 差為 0.0184；
載波的 IF 中位數為 10.0023 Hz，1800 個樣本中有 234 個偏離 10 Hz 超過 1 Hz（正負號翻轉處的尖峰）。
每次翻轉是 $`\pi`$ 的相位跳變，即 $`\pm1/2`$ 個週期；unwrap 把每一個都當成 $`+\pi`$，
使相位的平均斜率每秒多出 $`2\times\tfrac12=1`$ 個週期，所以平均 IF 為 11.0000 Hz（所印的值），
而典型值，即中位數，是載波的 10 Hz。原始和的一般 analytic signal 除了零點之外也是 10 Hz，
在零點處於 $`-44.58`$ 到 60 Hz 之間擺盪（1.72% 的樣本為負）。

---

## 10. 參考文獻

* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* N. E. Huang, Z. Shen, S. R. Long, M. C. Wu, H. H. Shih, Q. Zheng, N.-C. Yen, C. C. Tung, H. H. Liu, "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992). doi:10.1109/5.135376
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946).
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995).
