# Nuttall 定理：Quadrature 近似錯得有多嚴重？

*搭配 [bedrosian.zh-TW.md](bedrosian.zh-TW.md)、[analytic_signal.zh-TW.md](analytic_signal.zh-TW.md)、
[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 與
[huang_instantaneous_frequency.zh-TW.md](huang_instantaneous_frequency.zh-TW.md) 閱讀。
English primary version: [nuttall.md](nuttall.md)。
以下所有數字皆由 [`demo_nuttall.py`](demo_nuttall.py) 印出。*

---

## 1. 為什麼要在意

[bedrosian.zh-TW.md](bedrosian.zh-TW.md) 回答的是一個全有或全無的問題：若振幅與載波佔據嚴格分離的頻帶，
則 $`\mathcal H\{a\cos\omega_0t\}=a\sin\omega_0t`$ 精確成立。真實的 IMF 從不滿足嚴格的頻帶分離，
而且它的相位也不是純載波。因此實務上重要的問題是定量的：

> 對 $`x=a\cos\varphi`$，*quadrature function* 為 $`q=a\sin\varphi`$。真正的 Hilbert transform 為
> $`\mathcal H\{x\}`$。**兩者相差多少？什麼決定了這個差距？**

Nuttall 與 Bedrosian（1966）研究的正是以能量衡量的這個誤差。本教材以我們能證明也能測試的形式陳述結果，
逐步推導，並在 AM、FM、AM-FM、chirp、Gaussian pulse，以及 Bedrosian 條件嚴重失效的訊號上量測。

**符號約定。** 與 [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 相同：$`\mathcal H`$ 的 Fourier 乘子為
$`-i\,\mathrm{sgn}(\omega)`$，所以 $`\omega_0>0`$ 時 $`\mathcal H\{\cos\omega_0t\}=\sin\omega_0t`$，
且 $`\hat x(\omega)=\int x(t)e^{-i\omega t}dt`$。一對 $`(a,\varphi)`$ 的 quadrature function 為
$`q=a\sin\varphi`$，而 $`u=x+iq=a\,e^{i\varphi}`$。對複數訊號 $`u`$，寫 $`u=u_++u_-`$，
$`u_+`$ 只含 $`\omega>0`$ 的部分，$`u_-`$ 只含 $`\omega<0`$ 的部分
（單一頻率 $`\omega=0`$ 測度為零，連續理論中忽略；3.7 節說明取樣格點上會發生什麼）。
範數為 $`\|f\|^2=\int|f(t)|^2dt`$。

---

## 2. 哪些來自 1966 年的論文，哪些是在此推導的

1966 年的論文：A. H. Nuttall 與 E. Bedrosian，"On the quadrature approximation to
the Hilbert transform of modulated signals," *Proc. IEEE* **54**(10), 1458-1459，
在此並未重現。本教材從中取用的，僅限於 Huang et al. (2009) "On instantaneous frequency"
對它的轉述（整理於 [huang_instantaneous_frequency.zh-TW.md](huang_instantaneous_frequency.zh-TW.md) 第 3.3 節）：

* **Huang 2009 所轉述的。** 對 $`x=a\cos\phi`$，其 Hilbert transform 為 $`x_h`$、quadrature 為 $`x_q`$，
  能量 $`E=\int(x_h-x_q)^2dt`$ 等於複數訊號 $`x+ix_q`$ 負頻率部分能量的兩倍，
  所以 $`E=0`$ 是 Hilbert transform 等於 quadrature 的充分必要條件。Huang 2009 列出此指標的三個缺陷：
  它需要（通常未知的）quadrature；它是單一的全域數字，無法說明誤差出現在哪裡；
  它以能量為基礎，所以不能界定瞬時頻率的誤差。
* **在此推導並展示的。** 精確的逐點恆等式、能量陳述的證明（第 3 節）、AM、FM 與 Gaussian 包絡的封閉形式、
  隨 $`W/f_0`$ 的縮放，以及所有表格中的數字。1966 年論文的公式編號、用詞，以及任何其他條件，在此不予宣稱。

---

## 3. 敘述與逐步推導

> **定理 N（在此推導的 Nuttall 型能量恆等式）。** 設 $`a,\varphi`$ 為實數，
> $`x=a\cos\varphi`$、$`q=a\sin\varphi`$、$`u=a\,e^{i\varphi}`$，且 $`x,q`$ 平方可積。則
>
> ```math
> \mathcal H\{x\}-q=-2\,\mathrm{Im}\,u_-,
> \qquad
> E=\int\bigl(\mathcal H\{x\}-q\bigr)^2dt=2\int|u_-(t)|^2dt=\frac1{\pi}\int_{-\infty}^{0}|\hat u(\omega)|^2d\omega .
> ```
>
> 特別地，$`E=0`$ 若且唯若 $`u`$ 沒有負頻率成分。

白話：*誤差能量是複數訊號 $`a\,e^{i\varphi}`$ 留在負頻率的能量的兩倍。* 證明只有六個短步驟。

### 3.1 步驟 1：拆開複數訊號

因為 $`a`$、$`\varphi`$ 為實數，$`x=\mathrm{Re}\,u`$、$`q=\mathrm{Im}\,u`$。拆成 $`u=u_++u_-`$。

### 3.2 步驟 2：以 $`u_\pm`$ 表示 analytic signal

因為 $`x=\tfrac12(u+\bar u)`$，它的頻譜為
$`\hat x(\omega)=\tfrac12\bigl(\hat u(\omega)+\overline{\hat u(-\omega)}\bigr)`$。
Analytic signal $`z=x+i\mathcal H\{x\}`$ 保留 $`\omega>0`$ 並加倍，所以 $`\omega>0`$ 時
$`\hat z(\omega)=\hat u(\omega)+\overline{\hat u(-\omega)}`$。第一項是 $`u_+`$ 的頻譜。
第二項：$`\omega>0`$ 時 $`\hat u(-\omega)`$ 是 $`u_-`$ 在負頻率 $`-\omega`$ 的頻譜，
對它取共軛並翻轉引數，就是 $`\overline{u_-}`$ 的頻譜（其支撐為 $`\omega>0`$）。因此

```math
z=u_++\overline{u_-} .
```

### 3.3 步驟 3：逐點恆等式

由 $`z`$ 減去 $`u=u_++u_-`$：

```math
z-u=\overline{u_-}-u_-=-2i\,\mathrm{Im}\,u_- .
```

左側為 $`x+i\mathcal H\{x\}-x-iq=i\bigl(\mathcal H\{x\}-q\bigr)`$，是純虛數，除以 $`i`$ 得

```math
\mathcal H\{x\}-q=-2\,\mathrm{Im}\,u_- .
```

這就是 [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 3.2 節已框起來的恆等式。

### 3.4 步驟 4：負頻率訊號與自身的平方正交

主張：$`\int u_-(t)^2dt=0`$。由 Parseval（不取共軛的雙線性形式），

```math
\int u_-(t)^2dt=\frac1{2\pi}\int\hat u_-(\omega)\,\hat u_-(-\omega)\,d\omega .
```

$`\omega>0`$ 時 $`\hat u_-(\omega)`$ 為零，$`\omega<0`$ 時 $`\hat u_-(-\omega)`$ 為零，
所以被積函數處處為零。同樣的論證適用於 $`\overline{u_-}^{\,2}`$（它的共軛）。

### 3.5 步驟 5：能量

寫 $`\mathrm{Im}\,u_-=(u_--\overline{u_-})/(2i)`$ 並平方：

```math
\bigl(\mathrm{Im}\,u_-\bigr)^2=-\tfrac14\Bigl(u_-^2-2|u_-|^2+\overline{u_-}^{\,2}\Bigr).
```

積分，第一項與第三項用步驟 4：

```math
\int\bigl(\mathrm{Im}\,u_-\bigr)^2dt=\tfrac12\int|u_-|^2dt .
```

於是由步驟 3，$`E=4\int(\mathrm{Im}\,u_-)^2dt=2\int|u_-|^2dt`$。最後再用一次 Parseval：
$`\int|u_-|^2dt=\frac1{2\pi}\int_{-\infty}^0|\hat u|^2d\omega`$，就是定理 N 的第三種形式。

### 3.6 步驟 6：推論

1. **若且唯若。** $`E=0`$ 恰好在 $`\omega<0`$ 時 $`\hat u(\omega)=0`$。這就是 Huang 2009
   歸於 Nuttall 的「充分必要」陳述，而且它包含 Bedrosian 定理：對 $`\varphi=\omega_0t`$，
   此條件讀作 $`|\nu|\ge\omega_0`$ 時 $`\hat a(\nu)=0`$。
2. **逐點大小。** $`|\mathcal H\{x\}-q|\le2|u_-|`$，所以能量 $`E`$ 與最大誤差由同一個物件決定。
3. **純載波、任意包絡。** 對 $`\varphi=\omega_0t`$，$`u`$ 的頻譜為 $`\hat a(\omega-\omega_0)`$，
   負頻率部分由包絡頻率 $`\nu<-\omega_0`$ 組成。利用 $`|\hat a|`$ 的對稱性，

```math
E=\frac1{\pi}\int_{\omega_0}^{\infty}|\hat a(\nu)|^2d\nu .
```

   誤差能量是*包絡頻譜在載波之上那段尾巴的能量的兩倍*，是 [bedrosian.zh-TW.md](bedrosian.zh-TW.md)
   中振幅上界 $`\frac1\pi\int_{\omega_0}^\infty|\hat a|d\nu`$ 的能量版本。
4. **Gaussian 包絡（封閉形式）。** 對 $`a=e^{-t^2/2s^2}`$，
   $`|\hat a(\nu)|^2=2\pi s^2e^{-s^2\nu^2}`$，

```math
E=s\sqrt\pi\,\mathrm{erfc}(\omega_0s),
```

   由 $`E=\frac1\pi\cdot2\pi s^2\int_{\omega_0}^\infty e^{-s^2\nu^2}d\nu=2s^2\cdot\frac{\sqrt\pi}{2s}\,\mathrm{erfc}(\omega_0s)`$ 得到。
   訊號能量為 $`\|x\|^2=\tfrac12s\sqrt\pi\bigl(1+e^{-\omega_0^2s^2}\bigr)`$，所以

```math
\frac{E}{\|x\|^2}=\frac{2\,\mathrm{erfc}(\omega_0s)}{1+e^{-\omega_0^2s^2}} .
```

5. **餘弦包絡。** $`u=e^{i\omega_0t}(1+m\cos\omega_Wt)`$ 在 $`\omega_0,\ \omega_0\pm\omega_W`$
   有振幅 $`1,\,m/2,\,m/2`$ 的譜線。下旁帶恰好在 $`\omega_W>\omega_0`$ 時為負，
   所以在長度 $`T`$ 的紀錄上，負頻率能量為 $`T(m/2)^2`$，$`E=m^2T/2`$，
   $`\|x\|^2=\tfrac T2(1+m^2/2)`$，且

```math
\frac{E}{\|x\|^2}=\frac{m^2}{1+m^2/2}\quad(W>f_0),\qquad 0\quad(W\le f_0).
```

6. **FM 單音。** $`u=\sum_nJ_n(\varepsilon)e^{i(1+n)\omega_0t}`$（見
   [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 範例 4）在 $`n\le-2`$ 有負頻率譜線，且 $`J_{-n}^2=J_n^2`$。
   因此 $`E=2T\sum_{n\ge2}J_n(\varepsilon)^2`$。訊號能量為 $`\tfrac T2\bigl(1+J_2(2\varepsilon)\bigr)`$，所以

```math
\frac{E}{\|x\|^2}=\frac{4\sum_{n\ge2}J_n(\varepsilon)^2}{1+J_2(2\varepsilon)}\approx\frac{\varepsilon^4}{16}\quad(\varepsilon\to0),
```

   因為 $`J_2(\varepsilon)\approx\varepsilon^2/8`$。誤差*能量*隨調變深度的四次方縮放（振幅則隨平方縮放）。

### 3.7 取樣資料的但書

在 $`N`$ 點 DFT 格點上，DC bin 與（$`N`$ 為偶數時的）Nyquist bin 不屬於任何一個半線。
只要把這兩個 bin 分開處理，恆等式仍然精確：

```math
\mathcal H\{x\}-q=-2\,\mathrm{Im}\,u_--q_{\mathrm{DC,Ny}},\qquad
E=2E_{\mathrm{neg}}+E_{\mathrm{DC,Ny}},
```

其中 $`u_-`$ 現在收集嚴格高於 Nyquist 的 bin，$`q_{\mathrm{DC,Ny}}`$ 是 $`q`$ 位於 DC 與 Nyquist bin 的部分。
在連續理論中它們測度為零；在 demo 中它們被含在「$`2E_{\mathrm{neg}}`$」那一欄。

---

## 4. 範例

### 範例 1：六種訊號與一個失敗案例上的恆等式

`demo_nuttall.py`，N1（$`f_s=200`$ Hz、$`T=10`$ s）。「$`E`$」為
$`\sum(\mathcal H\{x\}-q)^2/f_s`$。「$`2E_{\rm neg}`$」由 $`u=x+iq`$ 的 FFT 算出，完全不用 $`\mathcal H`$。
殘差為 $`\max|\mathcal H\{x\}-q+2\,\mathrm{Im}\,u_-+q_{\rm DC,Ny}|`$。

| 訊號 | $`E`$ | $`2E_{\rm neg}`$ | 殘差 | $`E/\|x\|^2`$ |
|---|---|---|---|---|
| AM，$`W=2`$、$`f_0=20`$ | 3.79e-26 | 3.79e-26 | 1.1e-15 | 6.7e-27 |
| FM，$`\beta=3`$ | 4.58e-26 | 4.58e-26 | 1.2e-15 | 9.2e-27 |
| AM-FM | 5.20e-26 | 5.20e-26 | 1.4e-15 | 9.2e-27 |
| chirp 5 到 35 Hz | 5.547e-3 | 5.547e-3 | 1.2e-15 | **1.11e-3** |
| Gaussian pulse，$`\omega_0s=2.5`$ | 3.082e-5 | 3.082e-5 | 2.0e-16 | **6.9e-4** |
| 3 Hz 載波上的寬頻包絡 | 1.830 | 1.830 | 1.6e-15 | **0.314** |
| AM，$`W=25>f_0=20`$ | 1.2500 | 1.2500 | 1.1e-15 | **0.222** |

兩個能量欄位在印出的位數內相符，而且每一列的逐點恆等式都成立到 $`10^{-15}`$：定理 N 是精確的代數事實，不是近似。
載波遠離調變的 AM、FM、AM-FM 落在 round-off 底限。chirp 把 0.11% 的訊號能量放進誤差。
最後兩列是失敗案例：「寬頻包絡」那一列使用 3 Hz 載波，其振幅為 $`1+0.5\,w(t)`$，
$`w`$ 是帶限於 10 Hz 的單位變異數雜訊，它把 31% 的訊號能量放進誤差。

![cases](figures/nuttall_cases.png)

### 範例 2：Gaussian pulse，誤差能量與封閉形式

N2（載波 5 Hz、$`f_s=100`$ Hz、$`T=400`$ s；取包絡頻寬為 $`W=1/(2\pi s)`$，使 $`\omega_0s=f_0/W`$）：

| $`W/f_0`$ | 2.00 | 1.00 | 0.667 | 0.500 | 0.400 | 0.333 | 0.286 |
|---|---|---|---|---|---|---|---|
| $`\omega_0s`$ | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 3.5 |
| $`E`$ 實測 | 1.3523e-2 | 8.8688e-3 | 2.8647e-3 | 5.2666e-4 | 5.7208e-5 | 3.7213e-6 | 1.4581e-7 |
| $`s\sqrt\pi\,\mathrm{erfc}(\omega_0s)`$ | 1.3526e-2 | 8.8747e-3 | 2.8685e-3 | 5.2783e-4 | 5.7400e-5 | 3.7390e-6 | 1.4674e-7 |
| 比值 | 0.9998 | 0.9993 | 0.9987 | 0.9978 | 0.9967 | 0.9953 | 0.9937 |
| $`E/\|x\|^2`$ 實測 | 0.539 | 0.230 | 0.0612 | 9.17e-3 | 8.10e-4 | 4.40e-5 | 1.48e-6 |
| $`\dfrac{2\,\mathrm{erfc}}{1+e^{-k^2}}`$ | 0.539 | 0.230 | 0.0613 | 9.19e-3 | 8.12e-4 | 4.42e-5 | 1.49e-6 |

封閉形式在每一欄都吻合到 1% 以內（微小且緩慢增大的不足，來自有限紀錄的頻率格點解析度）。
誤差能量是 $`f_0/W`$ 的 Gaussian 尾巴：包絡頻寬為載波的兩倍時超過 50%，從 $`W/f_0\approx0.5`$ 起低於 1%。

![scaling](figures/nuttall_scaling.png)

*左：相對誤差能量對 $`W/f_0`$，實測（藍）與封閉形式（紅色虛線）。右：範例 3 的餘弦包絡。*

### 範例 3：餘弦包絡，在 $`W=f_0`$ 處的階躍

N3（$`f_0=20`$ Hz、$`m=0.5`$、$`f_s=100`$ Hz、$`T=10`$ s）：$`W=2,5,10,15,19,20`$ Hz 時
$`E/\|x\|^2`$ 介於 $`3.1\times10^{-27}`$ 與 $`4.2\times10^{-27}`$ 之間，
$`W=21,22,25,28`$ 時皆為 $`0.2222`$，即 $`m^2/(1+m^2/2)=0.25/1.125`$。
絕對誤差能量為 $`E=1.2500=m^2T/2`$。與 Gaussian 包絡不同，相對誤差不隨 $`W`$ 平滑增長：
它在 $`W=f_0`$ 處是一個階躍，高度只取決於深度 $`m`$（上圖右）。

### 範例 4：FM 單音，誤差能量隨 $`\varepsilon^4`$ 成長

N4（$`f_0=1`$ Hz、$`T=20`$ s）：

| $`\varepsilon`$ | 0.1 | 0.2 | 0.4 | 0.8 | 1.5 | 3.0 |
|---|---|---|---|---|---|---|
| $`E/\|x\|^2`$ 實測 | 6.2104e-6 | 9.7521e-5 | 1.4545e-3 | 1.8630e-2 | 0.15537 | 1.8556 |
| 3.6 節第 6 項的級數 | 6.2104e-6 | 9.7521e-5 | 1.4545e-3 | 1.8630e-2 | 0.15537 | 1.8556 |
| $`4J_2(\varepsilon)^2`$ | 6.2396e-6 | 9.9335e-5 | 1.5578e-3 | 2.2993e-2 | 0.21546 | 0.94514 |
| $`\varepsilon^4/16`$ | 6.2500e-6 | 1.0000e-4 | 1.6000e-3 | 2.5600e-2 | 0.31641 | 5.0625 |

級數與實測在所有印出的位數相符。實測能量在 $`\varepsilon=0.1`$ 與 $`0.2`$ 之間的 log-log 斜率為 $`3.97`$，接近 4。
領頭近似 $`4J_2^2`$ 在 $`\varepsilon=0.2`$ 以內準確到 2%，$`\varepsilon=0.4`$ 時 7%；
在 $`\varepsilon=3`$，FM 指數遠超出窄頻範圍，它差了一倍，而 $`\varepsilon^4/16`$ 則朝另一方向差了 2.7 倍。
相較於 [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 的振幅結果（誤差 $`\approx\varepsilon^2/4`$），平方並積分就得到四次方。

![fm](figures/nuttall_fm.png)

### 範例 5：負頻率的 $`u`$ 是最壞情況

保持 $`x=\cos2\pi\,5t`$，選相位 $`\varphi=-2\pi\,5t`$（於是 $`q=-\sin2\pi\,5t`$，
$`u=e^{-i2\pi5t}`$ 完全落在負頻率）。N5 (d) 給出 $`E/\|x\|^2=4.0000`$（$`E=20.0000`$、$`\|x\|^2=5.0000`$）：
quadrature function 處處符號相反，$`\mathcal H\{x\}-q=2\mathcal H\{x\}`$。

---

## 5. 對 HHT 的意義

1. **兩個問題，兩個定理。** Bedrosian 以對 $`a`$ 的是非型頻譜條件，回答「載波乘包絡的公式是否精確？」。
   Nuttall 型恆等式則對任意相位回答「對給定的 $`(a,\varphi)`$，有多少能量是錯的？」。
   兩者都化約為 *$`a\,e^{i\varphi}`$ 沒有負頻率*。
2. **這個指標需要 quadrature。** $`E`$ 由 $`u=a\,e^{i\varphi}`$ 算出。只有資料 $`x`$ 時，
   $`a`$ 與 $`\varphi`$ 是未知的；這就是 Huang 2009 所列的第一個缺陷。在 demo 中可以建構 $`q`$，
   在實測資料上不行，這也是 Huang 2009 轉向正規化與 direct-quadrature 方法的原因。
3. **它是全域數字。** $`E`$ 對整段紀錄積分，無法說明誤差在哪裡。逐點恆等式 $`-2\,\mathrm{Im}\,u_-`$ 可以，
   但同樣需要 $`u`$。
4. **$`E`$ 小不代表頻率誤差小。** 能量由紀錄中振幅大的部分主導；
   相對 $`E`$ 很小時，振幅小處仍可能藏著很大的瞬時頻率誤差（Huang 2009 所轉述的 Picinbono 的論點）。
   [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 的 FM 範例展示了振幅誤差如何經由相位變成瞬時頻率誤差。
5. **調幅 IMF 的經驗法則。** 對類 Gaussian 包絡，要使相對誤差能量低於 1%，需要 $`W/f_0\lesssim0.5`$（範例 2），
   即包絡的頻寬不超過載波的一半。

---

## 6. 陷阱

* **$`E`$ 屬於分解，而不屬於訊號。** 同一個 $`x`$ 可以用許多方式寫成 $`a\cos\varphi`$。
  對 $`x=\cos2\pi\,5t`$，$`a=1`$、$`\varphi=2\pi\,5t`$ 給出 $`E/\|x\|^2=3.5\times10^{-28}`$；
  而 $`a=1.5`$ 搭配 $`q=\mathrm{sgn}(\sin2\pi\,5t)\sqrt{1.5^2-x^2}`$（同一個 $`x`$，
  另一組同樣合法的振幅與相位）給出 $`E/\|x\|^2=1.007`$（N5 b），而逐點恆等式仍成立到 $`1.7\times10^{-15}`$。
  Hilbert transform 挑出某一個特定的分解；$`E`$ 衡量*您的*分解離它多遠。
* **$`E=0`$ 不代表 $`|z|`$ 是您所寫的振幅。** 取 $`a=1+1.5\cos2\pi\,2t`$（在 26.0% 的取樣點為負）、載波 20 Hz，
  $`E/\|x\|^2=3.7\times10^{-27}`$，但 $`\max\bigl||z|-a\bigr|=1.000`$，
  $`\max\bigl||z|-|a|\bigr|=1.7\times10^{-13}`$（N5 a）：analytic signal 報告的是 $`|a|`$，不是 $`a`$。
* **常數相位偏移不花代價。** 在 $`\varphi`$ 上加 $`0.7`$ rad，
  $`E/\|x\|^2`$ 仍為 $`3.6\times10^{-27}`$（N5 c）：偏移只是旋轉整個 $`u`$，不會把能量移過零頻率。
* **取樣資料。** DC 與 Nyquist bin 需要 3.7 節的另外處理；而有限紀錄只能解析包絡尾巴到一個頻率 bin 的寬度
  （範例 2 中 $`\omega_0s=3.5`$ 處 0.6% 的不足）。
* **不要把 $`E`$ 讀成瞬時頻率誤差的上界。** 見第 5 節第 4 點。

---

## 7. 習題

1. 以具體例子證明第 3 節的步驟 4：對 $`u_-=\tfrac m2e^{-i\Omega t}`$，在整數個週期上證明
   $`\int u_-^2dt=0`$，然後用步驟 3 到 5，計算 $`m=0.5`$、$`T=10`$ s 時的 $`E`$。
2. 對 $`m=0.9`$ 的餘弦包絡，預測 $`W>f_0`$ 時的 $`E`$ 與 $`E/\|x\|^2`$，並與執行結果比較。
3. 對 Gaussian 包絡，$`\omega_0s`$ 要多大（等價地，$`W/f_0`$ 要多小）才能使 $`E/\|x\|^2\le10^{-2}`$ 與 $`\le10^{-3}`$？
4. 證明在 $`x`$ 無 DC 成分時，取 $`\varphi\to-\varphi`$ 會得到 $`E=4\|x\|^2`$，並說明這對 $`(a,\varphi)`$ 的選擇意味著什麼。
5. 對 FM 單音，利用級數與 $`\varepsilon^4/16`$ 近似，求使 $`E/\|x\|^2`$ 達到 $`10^{-3}`$ 與 $`10^{-2}`$ 的調變深度 $`\varepsilon`$。
6. 取包絡 $`a=1+1.5\cos2\pi\,2t`$，說明為何 $`a`$ 變號而 $`E=0`$，以及 $`|z|`$ 與 $`\arg z`$ 報告了什麼。

---

## 8. 解答

### 習題 1

$`\int_0^Tu_-^2dt=\tfrac{m^2}{4}\int_0^Te^{-2i\Omega t}dt=\tfrac{m^2}{4}\cdot\frac{1-e^{-2i\Omega T}}{2i\Omega}=0`$，
只要 $`\Omega T`$ 是 $`\pi`$ 的整數倍（整數個半週期），這是「Parseval 和的被積函數為零」的離散對應。
然後 $`\mathrm{Im}\,u_-=-\tfrac m2\sin\Omega t`$，所以 $`\mathcal H\{x\}-q=m\sin\Omega t`$，

```math
E=\int_0^Tm^2\sin^2\Omega t\,dt=\frac{m^2T}2=\frac{0.25\cdot10}{2}=1.25 ,
```

這等於 $`2\int|u_-|^2dt=2\cdot\tfrac{m^2}4T=1.25`$，也是範例 3 的實測值
（$`1.2500`$，範例 1 中 $`W=25`$ 的「$`2E_{\rm neg}`$」欄也是 $`1.2500`$）。

### 習題 2

$`m=0.9`$：$`E=m^2T/2=0.81\cdot10/2=4.050`$，
$`E/\|x\|^2=0.81/(1+0.405)=0.5765`$。$`W=21,25,28`$ Hz（$`f_0=20`$、$`T=10`$）的實測：
每一個的 $`E=4.0500`$、$`E/\|x\|^2=0.57651`$，預測為 $`0.57651`$。
$`m=0.5`$ 時同樣的計算給出 $`E=1.2500`$、$`E/\|x\|^2=0.2222`$（實測 $`1.2500`$、$`0.2222`$）。

### 習題 3

以二分法解 $`2\,\mathrm{erfc}(k)/(1+e^{-k^2})=\delta`$，$`k=\omega_0s`$：
$`\delta=10^{-2}`$ 時 $`k=1.980`$，$`\delta=10^{-3}`$ 時 $`k=2.461`$。
以 $`k=f_0/W`$ 即 $`W/f_0=0.505`$ 與 $`0.406`$。與範例 2 的表一致：
$`k=2.0`$ 時相對誤差為 $`9.2\times10^{-3}`$，$`k=2.5`$ 時為 $`8.1\times10^{-4}`$。

### 習題 4

若 $`\varphi\to-\varphi`$，則 $`x`$ 不變、$`q\to-q`$，所以 $`u\to\bar u`$，其頻譜為鏡像。
設 $`x`$ 無 DC 成分，且原本的分解中 $`q=\mathcal H\{x\}`$，因此 $`u`$ 是 analytic 的，$`E=0`$。
那麼 $`\bar u`$ *只有*負頻率，$`u_-=\bar u`$，
$`E=2\|\bar u\|^2=2\bigl(\|x\|^2+\|q\|^2\bigr)=4\|x\|^2`$，因為無 DC 時 $`\|\mathcal H\{x\}\|=\|x\|`$。
等價地，$`\mathcal H\{x\}-(-q)=2\mathcal H\{x\}`$，能量為 $`4\|x\|^2`$。
實測（範例 5）：$`20.0000=4\cdot5.0000`$。啟示：相位的正負號很重要，
一個分解只有在其 $`u`$ 沒有負頻率時，才與 Hilbert transform 相容。

### 習題 5

由級數：$`E/\|x\|^2=10^{-3}`$ 在 $`\varepsilon=0.363`$，$`10^{-2}`$ 在 $`\varepsilon=0.671`$。
這兩個深度上 $`\varepsilon^4/16`$ 給出 $`1.08\times10^{-3}`$ 與 $`1.27\times10^{-2}`$，即偏大 $`8\%`$ 與 $`27\%`$。
直接量測：$`\varepsilon=0.4`$ 為 $`1.4545\times10^{-3}`$（級數 $`1.4545\times10^{-3}`$，如範例 4）；
$`0.3`$ 為 $`4.79\times10^{-4}`$；$`0.5`$ 為 $`3.38\times10^{-3}`$。
因此 1% 的能量預算可用到約 $`0.67`$ 的 FM 深度，但 $`\varepsilon^4/16`$ 公式超過 $`0.4`$ 後就不太安全。

### 習題 6

定理 N 約束的是 $`u=a\,e^{i\omega_0t}`$ 的頻譜，其中 $`a=1+1.5\cos\omega_Wt`$、$`W=2`$ Hz、$`f_0=20`$ Hz。
譜線在 $`20`$ 與 $`20\pm2`$ Hz，全為正，所以 $`u_-=0`$、$`E=0`$，與 $`a`$ 的正負號無關。
實測 $`E/\|x\|^2=3.7\times10^{-27}`$。但 $`a<0`$ 處（26.0% 的取樣點）
$`z=a\,e^{i\omega_0t}=|a|\,e^{i(\omega_0t+\pi)}`$，所以 $`|z|=|a|`$，且 $`\arg z`$ 在每個過零點跳 $`\pi`$。
實測：$`\max\bigl||z|-a\bigr|=1.000`$、$`\max\bigl||z|-|a|\bigr|=1.7\times10^{-13}`$。
$`E=0`$ 只證明 $`\mathcal H\{x\}=a\sin\omega_0t`$，除此之外什麼都不保證；
它不保證 $`|z|`$ 與 $`\arg z`$ 就是您所指定的振幅與相位。

---

## 9. 參考文獻

* A. H. Nuttall, E. Bedrosian, "On the quadrature approximation to the Hilbert transform of modulated signals," *Proc. IEEE* **54**(10), 1458-1459 (1966). doi:10.1109/PROC.1966.5138
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868-869 (1963). doi:10.1109/PROC.1963.2308
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177-229 (2009). doi:10.1142/S1793536909000096
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520-538 (1992). doi:10.1109/5.135376
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995).
* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
