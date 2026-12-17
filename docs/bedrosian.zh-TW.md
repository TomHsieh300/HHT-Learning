# Bedrosian 定理：調幅波的 Hilbert transform 何時是精確的？

*搭配 [hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)、
[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 與 [imf.zh-TW.md](imf.zh-TW.md) 閱讀。
English primary version: [bedrosian.md](bedrosian.md)。
以下所有數字皆由 [`demo_bedrosian.py`](demo_bedrosian.py) 印出。*

---

## 1. 為什麼要在意

整個 Hilbert–Huang 流程依賴一個看似無害的步驟。EMD 給我們一個 IMF，我們把它*寫成*

```math
c(t)=a(t)\cos\varphi(t),
```

然後計算它的 Hilbert transform，並**宣稱**結果是

```math
\mathcal H\{c\}(t)=a(t)\sin\varphi(t),
```

於是 analytic signal 是 $`z=a\,e^{i\varphi}`$，它的模就是振幅 $`a`$，相位的導數就是瞬時頻率。
Hilbert transform 的定義本身並沒有保證這件事成立；它只在某個條件下成立，
而 **Bedrosian 定理是對這個條件最乾淨的陳述**。條件不成立時，
您讀出的「振幅」與「頻率」就不是您放進去的 $`a`$ 與 $`\dot\varphi`$。

本教材給出定理的敘述、完整證明、定理不適用時誤差的*精確*公式，以及每種情況的數值實驗。

**符號約定。** $`\mathcal H\{x\}`$ 為 Hilbert transform，其 Fourier 乘子為
$`-i\,\mathrm{sgn}(\omega)`$，所以 $`\omega_0>0`$ 時 $`\mathcal H\{\cos\omega_0 t\}=\sin\omega_0 t`$。
Fourier transform 為 $`\hat x(\omega)=\int x(t)e^{-i\omega t}\,dt`$。
「低通」指頻譜限制在 $`|\omega|<\omega_0`$，「高通」指頻譜限制在 $`|\omega|>\omega_0`$。

---

## 2. 定理敘述

> **定理（Bedrosian, 1963）。** 設 $`f`$、$`g`$ 為實數、平方可積的訊號。若
> $`|\omega|>\omega_0`$ 時 $`\hat f(\omega)=0`$（低通），且 $`|\omega|<\omega_0`$ 時
> $`\hat g(\omega)=0`$（高通），則
>
> ```math
> \mathcal H\{f\,g\}=f\,\mathcal H\{g\}.
> ```

白話：*如果慢的因子與快的因子沒有共用任何頻率，Hilbert transform 只作用在快的因子上，
慢的因子則像普通的乘數一樣穿過去。*

對我們重要的特例：$`g(t)=\cos\omega_0 t`$（單一頻率，在截止 $`\omega_0`$ 處自然屬於高通），
且 $`f=a(t)`$ 的頻譜落在 $`|\omega|<\omega_0`$ 內：

```math
\mathcal H\{a(t)\cos\omega_0 t\}=a(t)\sin\omega_0 t\qquad\text{若 }\ \hat a(\omega)=0\ \text{對}\ |\omega|\ge\omega_0 .
```

**條件摘要：** *包絡（envelope）不可含有與載波一樣高的頻率。*
實務上檢查的就是這一句話。

---

## 3. 證明

### 3.1 頻域證明

對乘積取 Fourier transform。時域相乘即頻域卷積：

```math
\widehat{fg}(\omega)=\frac1{2\pi}\int_{-\infty}^{\infty}\hat f(\nu)\,\hat g(\omega-\nu)\,d\nu .
```

因為 $`|\nu|>\omega_0`$ 時 $`\hat f(\nu)=0`$，只有 $`|\nu|\le\omega_0`$ 有貢獻。
因為 $`|\omega-\nu|<\omega_0`$ 時 $`\hat g(\omega-\nu)=0`$，只有 $`|\omega-\nu|\ge\omega_0`$ 有貢獻。
所以每個存活的配對都滿足

```math
|\nu|\le\omega_0\le|\omega-\nu| .
```

**關鍵步驟。** 對這樣的配對，$`\mathrm{sgn}(\omega)=\mathrm{sgn}(\omega-\nu)`$。
因為 $`\omega=(\omega-\nu)+\nu`$，第一項的絕對值不小於第二項，所以和的正負號跟第一項一致。
（兩個邊界情形 $`|\nu|=|\omega-\nu|=\omega_0`$ 在積分中測度為零，不影響結果。）

現在套用 Hilbert 乘子 $`-i\,\mathrm{sgn}(\omega)`$，並在積分內使用關鍵步驟：

```math
\begin{aligned}
\widehat{\mathcal H\{fg\}}(\omega)
&=-i\,\mathrm{sgn}(\omega)\,\frac1{2\pi}\int\hat f(\nu)\,\hat g(\omega-\nu)\,d\nu\\
&=\frac1{2\pi}\int\hat f(\nu)\,\bigl[-i\,\mathrm{sgn}(\omega-\nu)\,\hat g(\omega-\nu)\bigr]\,d\nu\\
&=\frac1{2\pi}\int\hat f(\nu)\,\widehat{\mathcal H\{g\}}(\omega-\nu)\,d\nu\\
&=\widehat{f\,\mathcal H\{g\}}(\omega).
\end{aligned}
```

最後一行又是「頻域卷積 = 時域相乘」。反轉 Fourier transform 得
$`\mathcal H\{fg\}=f\,\mathcal H\{g\}`$。$`\blacksquare`$

假設只在關鍵步驟用到：$`\omega`$ 的正負號可以從乘積的頻率搬到快因子的頻率上。

### 3.2 從 analytic signal 看同一件事（並得到精確誤差公式）

第二種觀點對 HHT 更有用，因為它能處理*非線性相位*，並給出誤差的封閉形式。

把實訊號寫成 $`x=\mathrm{Re}\,u`$，其中 $`u=a\,e^{i\varphi}`$，$`a`$、$`\varphi`$ 為實數。
把 $`u`$ 分成正頻率與負頻率兩部分，$`u=u_++u_-`$（$`u_+`$ 只有 $`\omega>0`$，$`u_-`$ 只有 $`\omega<0`$）。

$`x=\tfrac12(u+\bar u)`$ 的 analytic signal 只保留 $`x`$ 的正頻率那一半並加倍。
共軛 $`\bar u`$ 的頻譜正負翻轉，所以它的正頻率部分是 $`\overline{u_-}`$。因此

```math
z=x+i\,\mathcal H\{x\}=u_++\overline{u_-} .
```

另一方面 $`u=x+i\,a\sin\varphi`$（即 $`a\,e^{i\varphi}`$ 的實部與虛部）。兩式相減：

```math
z-u=\overline{u_-}-u_-=-2i\,\mathrm{Im}\,u_- ,
```

取左側的虛部，也就是 $`\mathcal H\{x\}-a\sin\varphi`$：

```math
\boxed{\ \mathcal H\{a\cos\varphi\}(t)\;-\;a(t)\sin\varphi(t)\;=\;-2\,\mathrm{Im}\,u_-(t)\ },\qquad u=a\,e^{i\varphi}.
```

這是**精確**的。它說：

* Bedrosian 恆等式 $`\mathcal H\{a\cos\varphi\}=a\sin\varphi`$ **若且唯若**
  $`\mathrm{Im}\,u_-\equiv0`$ 時成立，即 $`u=a\,e^{i\varphi}`$ **沒有負頻率成分**（它本身就是 analytic signal）；
* 否則誤差就是 **$`a\,e^{i\varphi}`$ 負頻率尾巴虛部的兩倍**，不多也不少。

對 $`\varphi=\omega_0t`$（純載波），$`u=a\,e^{i\omega_0 t}`$ 的頻譜是 $`\hat a(\omega-\omega_0)`$，
它只落在 $`\omega>0`$，恰好當 $`\nu\le-\omega_0`$ 時 $`\hat a(\nu)=0`$。
因為 $`a`$ 為實數，$`\hat a`$ 的大小對稱，所以這就是 $`|\nu|\ge\omega_0`$ 時 $`\hat a(\nu)=0`$，
即 Bedrosian 的假設。兩種證明一致。

### 3.3 適用於任何包絡的上界

負頻率部分是
$`u_-(t)=\frac1{2\pi}\int_{-\infty}^{0}\hat a(\omega-\omega_0)e^{i\omega t}\,d\omega`$，所以
$`|u_-|\le\frac1{2\pi}\int_{-\infty}^{-\omega_0}|\hat a(\nu)|\,d\nu`$。
利用 $`|\hat a|`$ 的對稱性與上面的誤差公式：

```math
\max_t\bigl|\mathcal H\{a\cos\omega_0t\}-a\sin\omega_0t\bigr|\ \le\ \frac1{\pi}\int_{\omega_0}^{\infty}|\hat a(\nu)|\,d\nu .
```

誤差由**包絡頻譜中有多少落在載波頻率之上**決定。包絡若在 $`\omega_0`$ 之外有尾巴，
誤差小但不為零；頻譜若嚴格限制在 $`\omega_0`$ 之下，誤差為零。

---

## 4. 範例

### 範例 1：餘弦包絡（最乾淨的測試）

令 $`x=(1+m\cos Wt)\cos\omega_0t`$，$`m=0.5`$，載波 $`f_0=20`$ Hz，包絡頻率 $`W`$（Hz）。
展開成三條譜線：

```math
x=\cos\omega_0t+\tfrac m2\cos(\omega_0+\omega_W)t+\tfrac m2\cos(\omega_0-\omega_W)t .
```

* **若 $`W<f_0`$：** 三個頻率都為正，$`\mathcal H`$ 把每個餘弦變成對應的正弦，
  結果是 $`(1+m\cos Wt)\sin\omega_0t`$。精確。
* **若 $`W>f_0`$：** 下旁帶 $`\cos(\omega_0-\omega_W)t`$ 的頻率為*負*。
  作為實餘弦，它與 $`\cos(\omega_W-\omega_0)t`$ 是同一個函數，是正頻率的波，
  所以 $`\mathcal H`$ 給出 $`+\sin(\omega_W-\omega_0)t`$，而不是 Bedrosian 公式預測的
  $`\sin(\omega_0-\omega_W)t=-\sin(\omega_W-\omega_0)t`$。
  這一條旁帶的正負號錯了，因此誤差為

```math
\mathcal H\{x\}-a\sin\omega_0t=m\,\sin\bigl((\omega_W-\omega_0)t\bigr),\qquad\text{振幅 }m .
```

（這也可由框起來的公式得到，因為 $`u_-=\tfrac m2e^{i(\omega_0-\omega_W)t}`$。）

實測（`demo_bedrosian.py`，B1；誤差 = $`\max|\mathcal H\{x\}-a\sin\omega_0t|`$）：

| W (Hz) | 2 | 5 | 10 | 15 | 19 | 20 | 21 | 22 | 25 | 28 |
|---|---|---|---|---|---|---|---|---|---|---|
| 誤差 | 3e-13 | 2e-13 | 2e-13 | 3e-13 | 3e-13 | 3e-13 | **0.500** | **0.499** | **0.500** | **0.499** |
| 預測 | 0 | 0 | 0 | 0 | 0 | 0 | m | m | m | m |

$`W`$ 越過 $`f_0`$ 之前誤差只是捨入誤差，越過後立刻跳到恰好 $`m=0.5`$。
（略去 $`W>30`$ Hz，因為 $`f_0+W`$ 會超過 50 Hz 的 Nyquist 頻率而 alias。）

![spectra](figures/bedrosian_spectra.png)

*左：$`W=10`$ Hz，所有譜線都在正頻率。右：$`W=28`$ Hz，下旁帶 $`f_0-W=-8`$ Hz
折回 $`+8`$ Hz（紅色零線）：這就是誤差的來源。*

### 範例 2：用隨機低通訊號檢驗乘積形式

用原始形式 $`\mathcal H\{fg\}=f\,\mathcal H\{g\}`$ 檢驗，
$`g=\cos 2\pi\,30t`$，$`f`$ 為截止頻率 $`B`$ 的帶限白雜訊（單位變異數）。
相對 RMS 誤差（B2）：

| B (Hz) | 5 | 15 | 25 | 29 | **31** | **40** |
|---|---|---|---|---|---|---|
| rms 誤差 / rms($`fg`$) | 2e-13 | 2e-13 | 2e-13 | 2e-13 | **0.229** | **0.690** |

截止頻率到 29 Hz 為止都精確；一旦雜訊越過 30 Hz 載波立刻出錯，越過得越多越糟。

### 範例 3：平滑（Gaussian）包絡的失敗是漸進的

對 $`a(t)=e^{-t^2/2s^2}`$，$`\hat a(\nu)=s\sqrt{2\pi}\,e^{-s^2\nu^2/2}`$ **永遠不會恰好為零**，
所以定理嚴格說永遠不適用；但 3.3 節的上界可以寫成封閉形式：

```math
\frac1\pi\int_{\omega_0}^{\infty}s\sqrt{2\pi}\,e^{-s^2\nu^2/2}d\nu
=\mathrm{erfc}\!\Bigl(\frac{\omega_0 s}{\sqrt2}\Bigr).
```

5 Hz 載波的實測誤差與此上界（B3）：

| $`\omega_0 s`$ | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 3.5 |
|---|---|---|---|---|---|---|---|
| 實測 | 0.358 | 0.177 | 0.0726 | 0.0242 | 6.5e-3 | 1.4e-3 | 2.4e-4 |
| 上界 erfc | 0.617 | 0.317 | 0.134 | 0.0455 | 0.0124 | 2.7e-3 | 4.7e-4 |
| 比值 | 0.58 | 0.56 | 0.54 | 0.53 | 0.53 | 0.52 | 0.52 |

上界從未被違反，且在約兩倍內緊貼實測。誤差像 Gaussian 的尾巴一樣下降，
從 $`\omega_0 s\approx2.5`$ 起低於 1%，此時包絡的標準差約跨越 0.4 個載波週期
（半高全寬約一個載波週期）。平滑的包絡很寬容。

![gaussian](figures/bedrosian_gaussian.png)

### 範例 4：非線性相位（調頻）

Bedrosian 乘積定理是針對*純載波*陳述的；IMF 的相位是*變動*的。
3.2 節框起來的公式仍然適用。取 $`x=\cos(\omega_0t+\varepsilon\sin\omega_0t)`$，
所以 $`a\equiv1`$，$`u=e^{i\varphi}`$。Jacobi–Anger 展開

```math
e^{i\varepsilon\sin\omega_0 t}=\sum_{n=-\infty}^{\infty}J_n(\varepsilon)\,e^{in\omega_0t}
\ \Longrightarrow\
u=\sum_n J_n(\varepsilon)\,e^{i(1+n)\omega_0t}
```

在頻率 $`(1+n)\omega_0`$ 有成分，其中負頻率者為 $`n\le-2`$。由框起來的公式：

```math
\mathcal H\{x\}-\sin\varphi=-2\sum_{n\le-2}J_n(\varepsilon)\,\sin\bigl((1+n)\omega_0t\bigr).
```

$`\varepsilon`$ 小時 $`J_n(\varepsilon)\approx(\varepsilon/2)^{|n|}/|n|!`$，所以領頭項是 $`n=-2`$，
大小為 $`2J_2(\varepsilon)\approx\varepsilon^2/4`$。誤差因此隨 $`\varepsilon^2`$ 成長：
調變深度減半，誤差降為四分之一。實測（B4，$`f_0=1`$ Hz）：

| $`\varepsilon`$ | 0.1 | 0.2 | 0.4 | 0.8 | 1.5 |
|---|---|---|---|---|---|
| 最大誤差，實測 | 0.00250 | 0.00998 | 0.03969 | 0.15510 | 0.50482 |
| 最大誤差，級數（全部 $`n\le-2`$） | 0.00250 | 0.00998 | 0.03969 | 0.15510 | 0.50482 |
| $`2J_2(\varepsilon)`$（領頭項） | 0.00250 | 0.00997 | 0.03947 | 0.15164 | 0.46418 |
| IF 誤差，實測 (Hz) | 0.0026 | 0.0107 | 0.0452 | 0.1996 | 0.7956 |

級數與實測誤差吻合到 $`3\times10^{-14}`$（$`\varepsilon=0.8`$），證實了精確公式；
$`\varepsilon\lesssim0.5`$ 時領頭項是很好的近似。最後一列是這個誤差造成的瞬時頻率誤差；
其中 $`\varepsilon=0.4`$ 與 $`\varepsilon=0.1`$ 兩欄就是
[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 中引用的誤差底限。

![fm](figures/bedrosian_fm.png)

*實測誤差（灰）與折回旁帶級數（紅色虛線）重合。*

### 範例 5：直接檢查 analytic 性

兩種觀點是同一個陳述。對 $`u=(1+0.5\cos Wt)\,e^{i2\pi\,20t}`$，負頻率的能量比例為（B5）：
$`W=10`$ 時 $`7.8\times10^{-28}`$，$`W=19`$ 時 $`1.1\times10^{-27}`$，
$`W=20`$ 時 $`1.1\times10^{-27}`$，$`W=25`$ 時 **5.6%**。
包絡停留在載波之下時（到捨入誤差為止）為零。

---

## 5. 對 HHT 的意義

1. **IMF 必須相對於自身頻率是窄頻的。** 大致上：包絡頻譜必須低於載波，
   且相位的調變不能強到讓 $`a\,e^{i\varphi}`$ 出現負頻率。
   範例 1 其實是*兩個成分*的拍頻；像 $`(1+0.5\cos 2\pi\,25t)\cos 2\pi\,20t`$ 這樣的訊號
   根本不是「振幅緩慢變化的單一振盪」，analytic signal 無法正確表示它
   （什麼算一個振盪，見 [imf.zh-TW.md](imf.zh-TW.md)）。
2. **Bedrosian 是充分條件，不是必要條件。** 精確的準則是
   「$`a\,e^{i\varphi}`$ 沒有負頻率」；Bedrosian 的版本是純載波下方便的特例。
   一般乘積恆等式的充要條件由 Xu 與 Yan 研究過（見參考文獻）。
3. **誤差是振幅與頻率同時的失真。** 由框起來的公式，假成分出現在*鏡像*頻率
   $`|\omega_0-\omega_W|`$；這就是強調變時誤差在瞬時頻率上表現為漣漪的原因。
4. **一個便宜的診斷。** 重建 $`\mathrm{Re}\,z`$ 並與資料比較什麼也證明不了（永遠相符）。
   要看的是**瞬時頻率為負、或振幅塌向零的樣本所占的比例**；兩者都是違反 Bedrosian 或輸入不是 IMF 的徵兆。
   `hht.hilbert_spectrum` 回傳的 `dropped`（見 [hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md)）
   報告的正是這類無法放上網格的樣本所帶的權重。
5. **取樣也有影響。** 定理要求*所有*旁帶 $`f_0\pm W`$ 都低於 Nyquist 頻率；
   否則 alias 的旁帶會落在不該出現的位置，因另一個原因破壞恆等式。

---

## 6. 習題

1. 不用 Fourier transform，利用積化和差，直接證明 $`\omega_W<\omega_0`$ 時
   $`\mathcal H\{\cos(\omega_W t)\cos(\omega_0 t)\}=\cos(\omega_Wt)\sin(\omega_0t)`$，並找出第一個失敗的 $`\omega_W`$。
2. 令 $`m=1.5`$，使包絡 $`1+m\cos Wt`$ 會變號。$`W<f_0`$ 時恆等式仍成立嗎？
   包絡過零時，$`|z|`$ 與 $`\arg z`$ 對振幅與相位報告了什麼？
3. 對 FM 範例，只保留誤差的 $`n=-2`$ 項，並對 $`\delta\theta\approx\mathrm{err}\cdot\cos\varphi`$ 微分，
   證明瞬時頻率誤差的峰值約為 $`2J_2(\varepsilon)f_0`$。與表中最後一列比較。
4. 把 `demo_bedrosian.py` 的 $`m`$ 從 0.5 改成 0.9。哪些數字會變、哪些不會？
5. 取 Gaussian 包絡且 $`\omega_0s=1`$。包絡的一個標準差內大約容得下幾個載波週期？
   對需要 1% 振幅精度的應用，這個誤差還可以接受嗎？

---

## 7. 參考文獻（已對照出版紀錄核對）

* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308 (an earlier RAND memorandum RM-3439, 1962, covers the same result)
* Y. Xu, D. Yan, "The Bedrosian identity for the Hilbert transform of product functions," *Proc. Am. Math. Soc.* **134**(9) (2006). (volume and issue from the AMS listing; page range not checked)
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376.
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096

*以上文獻細節已對照出版商／索引紀錄核對。本教材中的誤差公式 $`-2\,\mathrm{Im}\,u_-`$ 與
erfc 上界是在此推導並以數值驗證，並非引自參考文獻。*
