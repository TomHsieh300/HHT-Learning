# Hilbert Transform：定義、性質與範例

*搭配 [hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)（離散與實務面）、
[analytic_signal.zh-TW.md](analytic_signal.zh-TW.md) 與 [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 閱讀。
English primary version: [hilbert_transform_basics.md](hilbert_transform_basics.md)。
以下所有數字皆由 [`demo_hilbert_theory.py`](demo_hilbert_theory.py) 印出。*

---

## 1. 為什麼「90 度相位移器」很重要

Hilbert transform $`\mathcal H`$ 接收一個實數訊號，回傳另一個實數訊號，其中**每個正頻率成分都被延遲四分之一週期，振幅則完全不變**。
cosine 變成 sine，sine 變成負的 cosine：

```math
\mathcal H\{\cos\omega_0 t\}=\sin\omega_0 t,\qquad
\mathcal H\{\sin\omega_0 t\}=-\cos\omega_0 t\qquad(\omega_0>0).
```

這個運算在三個地方就是整件事的重點：

* **單邊帶（SSB）調變。** 設 $`m(t)`$ 為訊息、$`\omega_c`$ 為載波，則
  $`m\cos\omega_ct-\mathcal H\{m\}\sin\omega_ct=\mathrm{Re}\bigl[(m+i\mathcal H\{m\})e^{i\omega_ct}\bigr]`$
  只含上邊帶：正交項把下邊帶抵消了。
* **窄頻訊號的包絡與相位。** 把 $`x`$ 與 $`\mathcal H\{x\}`$ 配成 analytic signal $`z=x+i\mathcal H\{x\}`$，
  其模是包絡，其相位的導數是瞬時頻率。這正是 Hilbert–Huang 分析的核心步驟，詳見
  [analytic_signal.zh-TW.md](analytic_signal.zh-TW.md)。
* **Kramers–Kronig 關係。** 任何因果系統頻率響應的實部與虛部是一對 Hilbert pair（第 5 節）：
  吸收決定色散，反之亦然。

本教材**單獨**從第一原理處理 $`\mathcal H`$：定義、為何需要 principal value、其 Fourier multiplier、
每個代數性質的證明、閉式解對照，以及積分定義與 `hht.hilbert` 中 FFT 程式碼之間的關聯。
離散轉換的實作細節（DFT 作法、end effect、FIR 近似）在
[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)，此處不重複。

**慣例。** Fourier transform 為 $`\hat x(\omega)=\int x(t)e^{-i\omega t}\,dt`$，反轉換為
$`x(t)=\frac1{2\pi}\int\hat x(\omega)e^{i\omega t}\,d\omega`$，且 $`\mathrm{sgn}(0)=0`$。

---

## 2. 定義

### 2.1 積分形式

```math
\mathcal H\{x\}(t)=\frac1\pi\,\mathrm{PV}\!\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau
=\Bigl(x*h\Bigr)(t),\qquad h(t)=\frac1{\pi t},
```

其中 $`\mathrm{PV}`$ 是 Cauchy principal value：

```math
\mathrm{PV}\!\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau
=\lim_{\varepsilon\to0^+}\int_{|t-\tau|>\varepsilon}\frac{x(\tau)}{t-\tau}\,d\tau .
```

### 2.2 為什麼需要 principal value

核 $`1/(t-\tau)`$ 在 $`\tau=t`$ 處不可積：$`\int_0^{1}ds/s`$ 以對數方式發散，所以即使 $`x`$ 很平滑，只要 $`x(t)\neq0`$，
$`\int x(\tau)/(t-\tau)\,d\tau`$ 也不存在於一般（Lebesgue）積分的意義下。救回這個積分的是抵消：奇異性是奇函數，
$`\tau<t`$ 與 $`\tau>t`$ 兩側的貢獻符號相反。令 $`\tau=t\mp s`$ 並把兩側配對，

```math
\mathcal H\{x\}(t)=\frac1\pi\int_0^\infty\frac{x(t-s)-x(t+s)}{s}\,ds ,
```

只要 $`x`$ 在 $`t`$ 可微（$`x(t-s)-x(t+s)\approx-2sx'(t)`$），被積函數在 $`s=0`$ 附近就是有界的。
principal value 正是這種對稱地移除奇異點的做法。若挖掉的是*不對稱*的鄰域 $`(t-\varepsilon_1,t+\varepsilon_2)`$，
結果會改變 $`\frac1\pi x(t)\ln(\varepsilon_2/\varepsilon_1)`$，這就是為什麼對稱的取法必須寫進定義。

### 2.3 Fourier multiplier $`-i\,\mathrm{sgn}(\omega)`$

**宣稱。** $`\widehat{\mathcal H\{x\}}(\omega)=-i\,\mathrm{sgn}(\omega)\,\hat x(\omega)`$。

因為 $`\mathcal H\{x\}=x*h`$，卷積變成乘法，我們需要 $`\hat h`$。函數 $`1/(\pi t)`$ 在無窮遠處也不可積，
所以用極限來算它的轉換。先在頻域取一個有衰減的正則化 multiplier
$`m_\varepsilon(\omega)=-i\,\mathrm{sgn}(\omega)e^{-\varepsilon|\omega|}`$，求其反轉換：

```math
\begin{aligned}
h_\varepsilon(t)&=\frac1{2\pi}\int_{-\infty}^{\infty}(-i)\,\mathrm{sgn}(\omega)\,e^{-\varepsilon|\omega|}e^{i\omega t}\,d\omega\\
&=\frac{-i}{2\pi}\Bigl[\int_0^\infty e^{-(\varepsilon-it)\omega}d\omega-\int_0^\infty e^{-(\varepsilon+it)\omega}d\omega\Bigr]\\
&=\frac{-i}{2\pi}\Bigl[\frac1{\varepsilon-it}-\frac1{\varepsilon+it}\Bigr]
=\frac{-i}{2\pi}\cdot\frac{2it}{\varepsilon^2+t^2}
=\frac1\pi\,\frac{t}{t^2+\varepsilon^2}.
\end{aligned}
```

現在令 $`\varepsilon\to0^+`$。對測試函數 $`\varphi`$（平滑且衰減），

```math
\int\frac{t}{t^2+\varepsilon^2}\,\varphi(t)\,dt=\int_0^\infty\frac{t^2}{t^2+\varepsilon^2}\,\frac{\varphi(t)-\varphi(-t)}{t}\,dt
\;\longrightarrow\;\int_0^\infty\frac{\varphi(t)-\varphi(-t)}{t}\,dt=\mathrm{PV}\!\!\int\frac{\varphi(t)}{t}\,dt ,
```

這由 dominated convergence 得到（因子 $`t^2/(t^2+\varepsilon^2)\le1`$ 趨近 1，而
$`(\varphi(t)-\varphi(-t))/t`$ 在 0 附近有界）。所以 $`h_\varepsilon\to\mathrm{PV}\,1/(\pi t)`$，
取轉換後 $`\hat h(\omega)=\lim m_\varepsilon(\omega)=-i\,\mathrm{sgn}(\omega)`$。$`\blacksquare`$

這個 multiplier 有兩個直接的解讀。第一，

```math
-i\,\mathrm{sgn}(\omega)=e^{-i\frac\pi2\mathrm{sgn}(\omega)} ,
```

所以正頻率乘上 $`e^{-i\pi/2}`$（延遲四分之一週期），負頻率乘上 $`e^{+i\pi/2}`$；除了 $`\omega=0`$ 之外模處處為 1。
第二，把它作用在 $`\cos\omega_0t=\tfrac12(e^{i\omega_0t}+e^{-i\omega_0t})`$（$`\omega_0>0`$）：

```math
\mathcal H\{\cos\omega_0t\}=\tfrac12\bigl(-i\,e^{i\omega_0t}+i\,e^{-i\omega_0t}\bigr)=\sin\omega_0t ,
```

這就是本套件全程使用的慣例。這個 multiplier 正是 `hht.hilbert` 對樣本的 DFT 所做的運算
（並把 DC 與 Nyquist bin 設為零）。

---

## 3. 性質與各自的證明

所有證明都使用 multiplier $`m(\omega)=-i\,\mathrm{sgn}(\omega)`$，以及下列事實：$`\omega\ne0`$ 時 $`|m|=1`$，
$`m(-\omega)=-m(\omega)`$，$`\omega\ne0`$ 時 $`m(\omega)^2=-1`$。

**P1. 線性。** $`\mathcal H\{\alpha x+\beta y\}=\alpha\mathcal H\{x\}+\beta\mathcal H\{y\}`$。
*證明：* 積分（或 multiplier）對 $`x`$ 是線性的。

**P2. 時間平移。** $`\mathcal H\{x(\cdot-t_0)\}(t)=\mathcal H\{x\}(t-t_0)`$。
*證明：* 平移後的訊號轉換為 $`e^{-i\omega t_0}\hat x(\omega)`$；multiplier 與這個純量可交換，
所以輸出的轉換為 $`e^{-i\omega t_0}m(\omega)\hat x(\omega)`$，即 $`\mathcal H\{x\}(t-t_0)`$ 的轉換。
（$`\mathcal H`$ 是卷積，所以與任何平移可交換。）

**P3. 伸縮。** 對實數 $`a\ne0`$，令 $`x_a(t)=x(at)`$，

```math
\mathcal H\{x_a\}(t)=\mathrm{sgn}(a)\,\mathcal H\{x\}(at).
```

*證明：* $`\hat x_a(\omega)=\frac1{|a|}\hat x(\omega/a)`$。因為
$`\mathrm{sgn}(\omega)=\mathrm{sgn}(a)\,\mathrm{sgn}(\omega/a)`$，

```math
m(\omega)\hat x_a(\omega)=\mathrm{sgn}(a)\cdot\frac1{|a|}\,m(\omega/a)\,\hat x(\omega/a)
=\mathrm{sgn}(a)\cdot\widehat{\bigl(\mathcal H\{x\}\bigr)_a}(\omega),
```

此即所求。$`\blacksquare`$ 重點在符號：負的 $`a`$ 會反轉時間，因此交換正負頻率，使四分之一週期位移的符號翻轉。

**P4. 時間反轉。** 在 P3 取 $`a=-1`$：$`\mathcal H\{x(-t)\}=-\mathcal H\{x\}(-t)`$。

**P5. $`\mathcal H^2=-\mathcal I`$（DC 除外）。** $`\mathcal H\mathcal H`$ 的 multiplier 是
$`m^2=-\mathrm{sgn}^2(\omega)`$，$`\omega\ne0`$ 時等於 $`-1`$，$`\omega=0`$ 時等於 $`0`$。
在 $`L^2(\mathbb R)`$ 中單一頻率的測度為零，所以 $`\mathcal H\{\mathcal H\{x\}\}=-x`$。
對*確實*含有 DC 成分的訊號（週期訊號，或任何有限長度的 DFT 記錄），DC bin 以 multiplier $`0`$ 留下：

```math
\mathcal H\{\mathcal H\{x\}\}=-(x-\bar x),\qquad \bar x=x\text{ 的平均值} .
```

對偶數長度記錄的 DFT，Nyquist bin 也會被歸零，所以 $`\mathcal H^2x=-(x-\bar x-x_{\mathrm{Nyq}})`$，其中 $`x_{\mathrm{Nyq}}`$ 是
$`(-1)^n`$ 成分。

**P6. 能量守恆。** 只要 $`\hat x(0)=0`$，就有 $`\|\mathcal H\{x\}\|_2=\|x\|_2`$。
*證明：* Plancherel 給出 $`\|\mathcal H x\|^2=\frac1{2\pi}\int|m|^2|\hat x|^2\,d\omega`$，且 $`\omega\neq0`$ 時 $`|m|=1`$。
若訊號含 DC，DC 的能量會被移除：對 $`N`$ 個樣本、無 Nyquist 成分的 DFT 記錄，
$`\|\mathcal Hx\|^2=\|x\|^2-N\bar x^2`$。

**P7. $`x`$ 與 $`\mathcal H\{x\}`$ 正交。** 對實數 $`x`$，$`\langle x,\mathcal H\{x\}\rangle=0`$。
*證明：*

```math
\langle x,\mathcal Hx\rangle=\frac1{2\pi}\int\overline{\hat x(\omega)}\,(-i\,\mathrm{sgn}\,\omega)\,\hat x(\omega)\,d\omega
=\frac{-i}{2\pi}\int\mathrm{sgn}(\omega)\,|\hat x(\omega)|^2\,d\omega=0 ,
```

因為實數 $`x`$ 的 $`|\hat x|^2`$ 是偶函數，而 $`\mathrm{sgn}`$ 是奇函數。$`\blacksquare`$ 因此在 Hilbert 空間的意義下，
$`x`$ 與 $`\mathcal H\{x\}`$ 互相垂直且等長：它們是 analytic signal 一個向量的實部與虛部。

**P8. 反自伴（anti-self-adjoint）。** 對實數 $`x,y`$，$`\langle\mathcal H\{x\},y\rangle=-\langle x,\mathcal H\{y\}\rangle`$。
*證明：* $`\langle\mathcal Hx,y\rangle=\frac1{2\pi}\int\overline{m\hat x}\,\hat y=\frac1{2\pi}\int\bar m\,\overline{\hat x}\,\hat y`$，
而 $`m`$ 為純虛數，故 $`\bar m=-m`$；右式即
$`-\frac1{2\pi}\int m\,\overline{\hat x}\,\hat y=-\langle x,\mathcal Hy\rangle`$。$`\blacksquare`$ 配合 P5，
$`\mathcal H^{\mathsf T}\mathcal H=-\mathcal H^2=\mathcal I`$（對零平均訊號），所以 $`\mathcal H`$ 是正交映射；P7 是 $`y=x`$ 的特例。

**P9. 與微分可交換。** $`\mathcal H\{x'\}=\bigl(\mathcal H\{x\}\bigr)'`$。
*證明：* multiplier $`i\omega`$ 與 $`m(\omega)`$ 都是純量，所以 $`i\omega\,m\,\hat x=m\,(i\omega\hat x)`$。
（更一般地，$`\mathcal H`$ 與任何卷積型運算子可交換。）

**P10. 偶函數與奇函數。** $`\mathcal H`$ 把偶函數映到奇函數，把奇函數映到偶函數。
*證明：* 若 $`x`$ 為偶函數，$`x(-t)=x(t)`$，由 P4 得 $`\mathcal Hx(t)=-\mathcal Hx(-t)`$，即奇函數；若 $`x`$
為奇函數，$`x(-t)=-x(t)`$，由 P4 與線性得 $`\mathcal Hx(t)=\mathcal Hx(-t)`$，即偶函數。

**量測**（`hht.hilbert`，$`N=4096`$ 個樣本的隨機序列；代數恆等式先移除 DC 與 Nyquist bin，否則 P5 與 P6 會恰好差被移除的成分，見第 7 節）：

| 性質 | 量 | 量測值 |
|---|---|---|
| P1 | $`\max\lvert\mathcal H(2x+3y)-2\mathcal Hx-3\mathcal Hy\rvert`$ | $`6.2\times10^{-15}`$ |
| P2 | $`\max\lvert\mathcal H(x\text{ 平移 }37)-(\mathcal Hx)\text{ 平移}\rvert`$ | $`2.0\times10^{-15}`$ |
| P4 | $`\max\lvert\mathcal H(x(-t))+(\mathcal Hx)(-t)\rvert`$ | $`1.8\times10^{-15}`$ |
| P5 | $`\max\lvert\mathcal H(\mathcal Hx)+x\rvert`$ | $`2.7\times10^{-15}`$ |
| P6 | $`\lvert\sum(\mathcal Hx)^2/\sum x^2-1\rvert`$ | $`4.4\times10^{-16}`$ |
| P7 | $`\sum x\,\mathcal Hx/\sum x^2`$ | $`2.7\times10^{-19}`$ |
| P8 | $`\sum x\,\mathcal Hy+\sum\mathcal Hx\,y`$（一般輸入） | $`-7.1\times10^{-14}`$ |
| P9 | $`\max\lvert\mathcal H(x')-(\mathcal Hx)'\rvert`$（頻譜微分） | $`3.3\times10^{-15}`$ |
| P10 | 偶 $`\to`$ 奇、奇 $`\to`$ 偶 | $`1.1\times10^{-15}`$、$`1.0\times10^{-15}`$ |

另外 P3，取 $`x=1/(1+t^2)`$（故 $`\mathcal H\{x\}(s)=s/(1+s^2)`$，見第 4.2 節），視窗 $`L=400`$：
在 $`|t|\le5`$ 上的最大誤差，$`a=2`$ 與 $`a=-2`$ 皆為 $`1.28\times10^{-5}`$，$`a=0.5`$ 與 $`a=-0.5`$ 皆為
$`5.13\times10^{-5}`$。$`a`$ 與 $`-a`$ 的誤差相同，是因為 $`x`$ 為偶函數，$`x(at)=x(-at)`$；
帶有因子 $`\mathrm{sgn}(a)`$ 的閉式解在兩種情況下都吻合。

---

## 4. 閉式解對照

### 4.1 Sine 與 cosine

已在第 2.3 節推導。對於記錄中含整數個週期的單頻，量測得 $`\max\lvert\mathcal H[\cos]-\sin\rvert=6.9\times10^{-14}`$，
$`\max\lvert\mathcal H[\sin]+\cos\rvert=6.9\times10^{-14}`$。

### 4.2 Lorentzian：$`\dfrac1{1+t^2}\to\dfrac{t}{1+t^2}`$

$`x=1/(1+t^2)`$ 的轉換為 $`\hat x(\omega)=\pi e^{-|\omega|}`$。套用 multiplier 後反轉換，

```math
\frac1{2\pi}\int(-i\pi)\,\mathrm{sgn}(\omega)\,e^{-|\omega|}e^{i\omega t}\,d\omega
=\frac{-i}{2}\Bigl[\frac1{1-it}-\frac1{1+it}\Bigr]=\frac{-i}{2}\cdot\frac{2it}{1+t^2}=\frac{t}{1+t^2}.
```

（這個計算與第 2.3 節取 $`\varepsilon=1`$ 時相同：Lorentzian 正是正則化後的核，而 $`t/(1+t^2)`$ 是它的共軛。）
檢查：這一對是偶 $`\to`$ 奇（P10），且 $`\mathcal H\mathcal H=-\mathcal I`$ 給出 $`\mathcal H\{t/(1+t^2)\}=-1/(1+t^2)`$。

### 4.3 Sinc：$`\dfrac{\sin t}{t}\to\dfrac{1-\cos t}{t}`$

$`\hat x(\omega)=\pi\,\mathbf 1_{|\omega|<1}`$。再由
$`\int_{-1}^{1}\mathrm{sgn}(\omega)e^{i\omega t}d\omega=2i\int_0^1\sin\omega t\,d\omega=2i(1-\cos t)/t`$，

```math
\mathcal H\{x\}(t)=\frac1{2\pi}(-i\pi)\cdot2i\,\frac{1-\cos t}{t}=\frac{1-\cos t}{t}.
```

### 4.4 矩形脈衝與對數核

令 $`x=\mathbf 1_{(-1,1)}`$。直接由定義計算（只有 $`|t|<1`$ 時才碰到奇異點，此時才真正需要 principal value）：

```math
\mathcal H\{x\}(t)=\frac1\pi\,\mathrm{PV}\!\!\int_{-1}^{1}\frac{d\tau}{t-\tau}
=\frac1\pi\Bigl[-\ln|t-\tau|\Bigr]_{\tau=-1}^{\tau=1}
=\frac1\pi\ln\left|\frac{t+1}{t-1}\right| .
```

它在兩個邊緣 $`t=\pm1`$ 處無界（對數發散）：Hilbert transform 不會把有界函數映到有界函數，
$`x`$ 的跳躍會在 $`\mathcal Hx`$ 變成對數尖峰。遠處 $`\ln|(t+1)/(t-1)|\approx2/t`$，即
$`\mathcal Hx\approx\frac{\int x}{\pi t}`$：脈衝像是強度 $`\int x=2`$ 的點源，透過核 $`1/(\pi t)`$ 被看到。

### 4.5 與閉式解的數值比較，以及視窗的影響

`hht.hilbert` 以 FFT 處理有限長度記錄，所以記錄隱含地是**週期的**：視窗以外 $`x`$ 的尾巴被記錄的環繞複本取代。
取 $`f_s=20`$、視窗 $`[-L,L)`$，量測 $`|t|\le5`$ 上的最大誤差（脈衝的閉式解在 $`\pm1`$ 奇異，
因此只在 $`|t|\le5`$ 且遠離邊緣處量測，$`\lvert\,\lvert t\rvert-1\rvert\ge0.5`$）：

| $`L`$ | $`1/(1+t^2)`$ | $`\sin t/t`$ | rect | $`\cos3t`$ | 含整數週期的 cosine |
|---|---|---|---|---|---|
| 25 | $`6.5\times10^{-3}`$ | $`6.1\times10^{-3}`$ | $`4.2\times10^{-3}`$ | $`1.7\times10^{-3}`$ | $`2.6\times10^{-15}`$ |
| 100 | $`4.1\times10^{-4}`$ | $`4.1\times10^{-4}`$ | $`7.5\times10^{-4}`$ | $`2.6\times10^{-4}`$ | $`1.9\times10^{-15}`$ |
| 400 | $`2.6\times10^{-5}`$ | $`2.6\times10^{-5}`$ | $`8.3\times10^{-4}`$ | $`1.5\times10^{-6}`$ | $`2.2\times10^{-15}`$ |
| 1600 | $`1.6\times10^{-6}`$ | $`1.6\times10^{-6}`$ | $`8.3\times10^{-4}`$ | $`3.6\times10^{-7}`$ | $`2.4\times10^{-15}`$ |

這張表告訴我們：

* **Lorentzian 與 sinc。** $`L`$ 每增加 4 倍，誤差下降 16 倍，所以誤差約按 $`L^{-2}`$ 縮小（第二張圖的左圖）。
  兩個訊號的衰減都是 $`1/t^2`$ 或更快；一個合理的解讀是，尾巴的環繞複本貢獻了幾乎互相抵消的
  $`1/(\pi t)`$ 項，留下 $`L^{-2}`$ 的餘量。$`\sin t/t`$ 這一對是帶限的（$`|\omega|<1`$，遠低於 Nyquist
  $`\omega=\pi f_s=62.8`$），所以沒有其他誤差來源；$`1/(1+t^2)`$ 的頻譜
  $`\pi e^{-|\omega|}`$ 在 Nyquist 處約為 $`10^{-27}`$。
* **Cosine。** 行為取決於記錄是否含整數個週期。頻率選成視窗恰好容納整數個週期時，誤差是 round-off
  （$`\sim2\times10^{-15}`$）。對於放不進去的 $`\cos3t`$，誤差來自週期延拓出現跳躍，
  且隨 $`L`$ 不規則地下降（嚴格說不是單調的：它取決於環繞點的相位失配）。
* **矩形脈衝。** 在 $`f_s=20`$、$`L\ge400`$ 時，誤差停在 $`8.3\times10^{-4}`$ 不再改善，
  因為它受限於取樣後的邊緣（不連續）如何表示，而不是視窗。固定 $`L=100`$，改用 $`f_s=10,20,40,80,160`$，得到
  $`3.9\times10^{-3},\ 7.5\times10^{-4},\ 2.6\times10^{-4},\ 2.6\times10^{-4},\ 2.6\times10^{-4}`$，
  所以 $`f_s=40`$ 以上就只剩視窗（$`L=100`$）的限制。靠近邊緣時對數奇異點很難重現：
  在離 $`t=1`$ 距離 $`d=0.05`$ 處，閉式解為 $`1.1821`$，數值為
  $`1.2680`$（誤差 $`8.6\times10^{-2}`$）；$`d=0.25`$ 時誤差為 $`4.1\times10^{-3}`$，$`d=0.5`$ 時為
  $`5.8\times10^{-4}`$，$`d=1`$ 時為 $`2.2\times10^{-4}`$。

![closed-form pairs](figures/hilbert_basics_pairs.png)

![errors against window length, Kramers-Kronig, truncated kernel](figures/hilbert_basics_convergence.png)

---

## 5. Kramers–Kronig 關係

**敘述。** 設 $`x(t)`$ 為實數且**因果**，即 $`t<0`$ 時 $`x(t)=0`$，轉換為
$`X(\omega)=R(\omega)+iI(\omega)`$（$`R=\mathrm{Re}\,X`$，$`I=\mathrm{Im}\,X`$）。則（此處 $`\mathcal H`$
作用在 $`\omega`$ 的函數上）

```math
I=-\mathcal H\{R\},\qquad R=\mathcal H\{I\}.
```

**證明。** 因果性表示 $`x(t)=\mathrm{sgn}(t)\,x(t)`$（$`t>0`$ 時兩邊都是 $`x(t)`$，$`t<0`$ 時兩邊都是 $`0`$）。
取轉換：乘積變成卷積再除以 $`2\pi`$，而
$`\widehat{\mathrm{sgn}}(\omega)=-2i\,\mathrm{PV}\frac1\omega`$（把第 2.3 節倒過來看：$`h`$ 的轉換是
$`-i\,\mathrm{sgn}`$，由對偶性，$`\mathrm{sgn}`$ 的轉換是 $`-2i\,\mathrm{PV}(1/\omega)`$）。於是

```math
X(\omega)=\frac1{2\pi}\Bigl(-2i\,\mathrm{PV}\frac1\omega\Bigr)*X
=-\frac{i}{\pi}\,\mathrm{PV}\!\!\int\frac{X(\nu)}{\omega-\nu}\,d\nu=-i\,\mathcal H\{X\}(\omega).
```

寫 $`X=R+iI`$ 並利用 $`\mathcal H`$ 對實數線性：
$`R+iI=-i(\mathcal HR+i\,\mathcal HI)=\mathcal HI-i\,\mathcal HR`$。比較實部與虛部：
$`R=\mathcal H\{I\}`$ 且 $`I=-\mathcal H\{R\}`$。$`\blacksquare`$

在物理中，$`R`$ 與響應函數的色散部分有關，$`I`$ 與吸收部分有關：因果介質不能獨立地選擇兩者。
在訊號處理中，它是第 1 節時域敘述在頻域的孿生：頻譜只在 $`\omega>0`$ 有支撐的函數，
其實部與虛部構成 Hilbert pair（即 analytic signal）；只在 $`t>0`$ 有支撐的函數，
其頻譜的實部與虛部構成 Hilbert pair。

**範例。** $`x(t)=e^{-t}u(t)`$ 的 $`X(\omega)=1/(1+i\omega)=(1-i\omega)/(1+\omega^2)`$，所以
$`R=1/(1+\omega^2)`$，$`I=-\omega/(1+\omega^2)`$。由第 4.2 節，$`\mathcal H\{R\}=\omega/(1+\omega^2)=-I`$，
這是第一個關係；再由 P5，$`\mathcal H\{I\}=-\mathcal H\{\mathcal H\{R\}\}=R`$，這是第二個。數值上
（沿 $`\omega`$ 軸對 $`\omega\in(-W,W)`$、每單位 40 點取樣的序列使用 `hht.hilbert`，
誤差在 $`|\omega|\le20`$ 上量測）：

| $`W`$ | $`\max\lvert I+\mathcal H\{R\}\rvert`$ | $`\max\lvert R-\mathcal H\{I\}\rvert`$ |
|---|---|---|
| 50 | $`6.7\times10^{-3}`$ | $`2.6\times10^{-2}`$ |
| 200 | $`4.1\times10^{-4}`$ | $`6.0\times10^{-3}`$ |
| 800 | $`2.6\times10^{-5}`$ | $`1.5\times10^{-3}`$ |
| 3200 | $`1.6\times10^{-6}`$ | $`3.7\times10^{-4}`$ |

第一欄按 $`W^{-2}`$ 下降（如第 4.5 節的 Lorentzian：$`R`$ 以 $`1/\omega^2`$ 衰減），第二欄按 $`W^{-1}`$ 下降：
$`I=-\omega/(1+\omega^2)`$ 只以 $`1/\omega`$ 衰減，不可積，所以把 $`I`$ 截斷到視窗內代價大得多。
求積分驗證了轉換本身：$`X(2)=0.20005-0.39990i`$，對照 $`1/(1+2i)=0.20000-0.40000i`$（在 $`[0,60]`$ 上用梯形法則）。

**因果性不可或缺。** 對非因果的 $`x=e^{-|t|}`$，$`X=2/(1+\omega^2)`$ 是實數，$`I=0`$，但
在 $`|\omega|\le20`$ 上 $`\max\lvert\mathcal H\{R\}\rvert=1.000`$（不是 $`0`$）：這個關係不成立。

---

## 6. Hilbert transform 作為卷積：截斷核

定義 $`\mathcal H\{x\}=x*h`$（$`h(t)=1/(\pi t)`$）暗示一種有限脈衝響應（FIR）作法：對 $`h`$ 取樣，保留
$`|k|\le K`$ 個 tap，然後做卷積。有兩件事要決定：離散核長什麼樣，以及截斷要付出什麼代價。

**離散化。** 取樣間隔為 $`\Delta t`$ 時，$`\mathcal H\{x\}(n\Delta t)\approx\sum_mx[m]\,h[n-m]`$，
對連續核而言權重為 $`\Delta t\cdot\frac1{\pi k\Delta t}=\frac1{\pi k}`$（$`k\ne0`$），且 $`h[0]=0`$（principal value）。
這個核的頻率響應是

```math
-2i\sum_{k\ge1}\frac{\sin k\omega}{\pi k}=-i\,\frac{\pi-\omega}{\pi}=-i\Bigl(1-\frac{\omega}{\pi}\Bigr),\qquad0<\omega<\pi,
```

使用了 $`\sum_{k\ge1}\sin(k\omega)/k=(\pi-\omega)/2`$。它只在 $`\omega\to0`$（嚴重過取樣的訊號）時才正確：
增益是 $`1-\omega/\pi`$ 而不是 $`1`$，這個誤差**不會因為 tap 變多而縮小**。
只保留奇數 $`k`$、權重 $`2/(\pi k)`$ 可以抵消它：$`-2i\sum_{k\ \mathrm{odd}}\frac{2\sin k\omega}{\pi k}=-i\frac4\pi\cdot\frac\pi4=-i`$，在
$`0<\omega<\pi`$ 上成立（方波級數 $`\sum_{k\,\mathrm{odd}}\sin(k\omega)/k=\pi/4`$）。奇數 tap 的核才是正確的
離散 Hilbert 核；FIR 設計用的就是它（見
[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)）。

**實驗。** $`x=g(t)\cos2\pi t`$，$`g`$ 是標準差 $`8`$ s、中心在 $`t=100`$ s 的 Gaussian，
$`f_s=20`$，4096 個樣本。由 Bedrosian 定理（[bedrosian.zh-TW.md](bedrosian.zh-TW.md)；此處 $`\omega_0\sigma=50`$），精確
結果是 $`g(t)\sin2\pi t`$；`hht.hilbert` 重現它的誤差為 $`1.2\times10^{-13}`$。卷積以
`np.convolve(x, kernel)[K:K+n]` 計算，它回傳與 $`x`$ 相同的長度，並把記錄以外視為零：

| $`K`$（單側樣本數） | naive $`1/(\pi k)`$ | 奇數 $`2/(\pi k)`$ |
|---|---|---|
| 10 | $`7.7\times10^{-2}`$ | $`1.8\times10^{-1}`$ |
| 50 | $`6.2\times10^{-2}`$ | $`3.9\times10^{-2}`$ |
| 200 | $`1.0\times10^{-1}`$ | $`5.4\times10^{-3}`$ |
| 1000 | $`1.0\times10^{-1}`$ | $`1.0\times10^{-3}`$ |
| 4000 | $`1.0\times10^{-1}`$ | $`1.2\times10^{-13}`$ |

naive 核停在 $`0.1`$：載波在 $`\omega=2\pi/20=0.314`$ rad/sample，而
$`1-\omega/\pi=0.9`$，即 10% 的振幅誤差（習題 6 對數個頻率量測了這一點）。奇數核會收斂，
在 $`K=4000`$（比記錄中帶有脈衝的部分更長）時精確到 round-off。
對純粹、未局部化的 cosine，奇數核在記錄中間一半的截斷誤差，在 $`K=50,200,1000`$ 分別為
$`4.1\times10^{-2},\ 1.0\times10^{-2},\ 2.1\times10^{-3}`$：按 $`1/K`$ 縮小。這就是核的慢速 $`1/t`$ 衰減的實際意義：
輸出的每個樣本都明顯依賴遠處的樣本，而截斷核造成的誤差只與保留的長度成反比
（第二張圖的第三個子圖）。

---

## 7. 陷阱

1. **不同書的符號慣例不同。** 本文的 $`\mathcal H`$ 核為 $`+1/(\pi t)`$，multiplier 為
   $`-i\,\mathrm{sgn}(\omega)`$，且 $`\mathcal H\{\cos\}=\sin`$（Oppenheim 與 Schafer 的離散 Hilbert
   transformer 在 $`0<\omega<\pi`$ 的響應為 $`-i`$，相同）。Bracewell 的書使用相反的符號，所以引用它的公式時必須取負號，
   而不同的 Fourier transform 符號慣例（正轉換用 $`e^{+i\omega t}`$）也會翻轉 multiplier 的符號。
   在把閉式解與程式碼比對之前，先測 $`\cos\to\pm\sin`$。
2. **DC 與 Nyquist。** $`\mathrm{sgn}(0)=0`$，所以 $`\mathcal H`$ 會消去平均值，偶數長度 DFT 的 Nyquist bin 也一樣。
   一個平均 $`0.4839`$、Nyquist 成分 $`|X[N/2]|/N=0.0112`$（$`N=4096`$）的隨機記錄：
   $`\max\lvert\mathcal H(\mathcal Hx)+x\rvert=0.495`$，且
   $`\sum(\mathcal Hx)^2/\sum x^2=0.8094`$，而不是 $`0`$ 與 $`1`$；同時
   $`\max\lvert\mathcal H(\mathcal Hx)+(x-\text{mean}-\text{Nyq})\rvert=2.2\times10^{-15}`$。再看一個單頻加偏移的檢查：
   $`x=2+\cos+0.5\sin`$ 使 $`\mathcal H(\mathcal Hx)+x`$ 在每個樣本都是 $`2.000000`$，且 $`\sum(\mathcal Hx)^2=10000`$ 等於
   $`\sum(x-2)^2`$，而不是 $`\sum x^2=74000`$。正交性（P7）與反自伴（P8）不受 DC 與 Nyquist 影響：
   在一般記錄上量測得 $`-2.1\times10^{-18}`$ 與 $`-7.1\times10^{-14}`$。
   $`\mathcal H[3]=0`$ 與 $`\mathcal H[(-1)^n]=0`$ 皆精確成立。
3. **慢速 $`1/t`$ 衰減代表需要長視窗。** 無界的核加上 FFT 的週期延拓，使誤差依賴視窗長度
   （第 4.5 節：衰減為 $`1/t^2`$ 的訊號為 $`L^{-2}`$，截斷核作用在 cosine 上為 $`1/K`$）。
4. **非整數週期與不連續。** 不含整數個週期的記錄在環繞處會有跳躍，而真正的不連續會使輸出在邊緣處
   出現對數奇異（第 4.4 節）；兩處附近都預期有類 Gibbs 的誤差。轉換的 end effect 量化見
   [hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)。
5. **一般而言 $`\mathcal H`$ 不與慢變因子的乘法可交換。** 這正是 Bedrosian 定理在頻譜不重疊時所修補的
   （[bedrosian.zh-TW.md](bedrosian.zh-TW.md)）。

---

## 8. 習題

1. 利用 P9 與第 4.2 節求 $`-2t/(1+t^2)^2`$ 的 Hilbert transform，再求 $`(1-t^2)/(1+t^2)^2`$ 的 $`\mathcal H`$。
   並以數值檢查。
2. 證明對週期訊號 $`\mathcal H\{\mathcal H\{x\}\}=-(x-\bar x)`$，並對
   $`x=2+\cos(2\pi\cdot120\,n/N)+0.5\sin(2\pi\cdot280\,n/N)`$、$`N=16000`$，求
   $`\mathcal H(\mathcal Hx)+x`$ 以及 $`\mathcal Hx`$ 的能量。
3. 利用伸縮性質推導 $`a>0`$ 時 $`\mathcal H\{1/(a^2+t^2)\}=t/\bigl(a(a^2+t^2)\bigr)`$，並對 $`a=0.5,2,3`$ 檢查。
4. 因果訊號 $`x(t)=t\,e^{-t}u(t)`$ 的 $`X(\omega)=1/(1+i\omega)^2`$。以解析方式（利用習題 1）與數值方式
   驗證它的 Kramers–Kronig 關係。
5. 利用 P6 證明 $`\int(\sin t/t)^2dt=\int\bigl((1-\cos t)/t\bigr)^2dt=\pi`$，並量測兩個積分隨視窗變化的情形。
6. 計算核 $`h[k]=1/(\pi k)`$（$`k\ne0`$，$`h[0]=0`$）的頻率響應，並預測 $`\omega`$ rad/sample 的 cosine 經過它後的振幅。
   以 $`K=4000`$ 個 tap 對 $`\omega\approx0.126,0.314,0.628,1.571`$ 量測。

---

## 9. 解答

### 習題 1

第 4.2 節給出 $`\mathcal H\{1/(1+t^2)\}=t/(1+t^2)`$。對 $`x=1/(1+t^2)`$ 用 P9，兩邊微分：

```math
x'=-\frac{2t}{(1+t^2)^2},\qquad\Bigl(\frac{t}{1+t^2}\Bigr)'=\frac{(1+t^2)-2t^2}{(1+t^2)^2}=\frac{1-t^2}{(1+t^2)^2}.
```

因此 $`\mathcal H\{-2t/(1+t^2)^2\}=(1-t^2)/(1+t^2)^2`$。再作用一次 $`\mathcal H`$ 並用 P5
（這些函數可積，沒有 DC），$`\mathcal H\{(1-t^2)/(1+t^2)^2\}=-\bigl(-2t/(1+t^2)^2\bigr)=2t/(1+t^2)^2`$。

數值（$`f_s=20`$，$`L=400`$，$`|t|\le5`$ 上的誤差）：第一個為 $`5.1\times10^{-6}`$，第二個為 $`3.4\times10^{-8}`$。

### 習題 2

*證明。* 把週期訊號寫成 Fourier 級數 $`x=\sum_kc_ke^{ik\omega_1t}`$。$`\mathcal H`$ 對第 $`k`$ 項的 multiplier 是
$`-i\,\mathrm{sgn}(k)`$，所以 $`\mathcal H^2`$ 把它乘上 $`-\mathrm{sgn}^2(k)`$：
$`k\ne0`$ 時為 $`-1`$，$`k=0`$ 時為 $`0`$。$`x`$ 中 $`k=0`$ 唯一留下的項是 $`c_0=\bar x`$，所以 $`\mathcal H^2x=-(x-\bar x)`$。$`\blacksquare`$

對給定的 $`x`$，平均值為 $`2`$，且沒有 Nyquist 成分，所以 $`\mathcal H(\mathcal Hx)+x=\bar x=2`$ 在每個樣本都成立。量測：
$`\mathcal H(\mathcal Hx)+x`$ 的最小值與最大值皆為 $`2.000000`$。能量：$`\sum(\mathcal Hx)^2=10000.0`$，
$`\sum x^2=74000.0`$，$`\sum(x-2)^2=10000.0`$。由 P6，$`\|\mathcal Hx\|^2=\|x-\bar x\|^2`$：$`N=16000`$ 時 cosine
貢獻 $`N/2=8000`$，振幅 $`0.5`$ 的 sine 貢獻 $`N/8=2000`$，合計 $`10000`$；DC 部分使 $`\sum x^2`$ 多出 $`4N=64000`$，
得 $`74000`$。

### 習題 3

令 $`x(t)=1/(1+t^2)`$，則 $`1/(a^2+t^2)=a^{-2}x(t/a)`$，即 P3 中伸縮因子為 $`1/a`$ 的 $`x_{1/a}`$ 再乘上 $`a^{-2}`$。
由線性與 P3（伸縮因子 $`1/a>0`$，故 $`\mathrm{sgn}=+1`$），

```math
\mathcal H\Bigl\{\frac1{a^2+t^2}\Bigr\}=\frac1{a^2}\cdot\frac{t/a}{1+t^2/a^2}=\frac{t}{a\,(a^2+t^2)} .
```

量測（$`L=400`$，$`|t|\le5`$）：$`5.1\times10^{-5}`$（$`a=0.5`$）、$`1.3\times10^{-5}`$（$`a=2`$）、$`8.5\times10^{-6}`$（$`a=3`$）。

### 習題 4

解析：$`X=(1-i\omega)^2/(1+\omega^2)^2=\bigl((1-\omega^2)-2i\omega\bigr)/(1+\omega^2)^2`$，所以
$`R=(1-\omega^2)/(1+\omega^2)^2`$，$`I=-2\omega/(1+\omega^2)^2`$。由習題 1（變數改記為 $`\omega`$），
$`\mathcal H\{R\}=2\omega/(1+\omega^2)^2=-I`$，這是第一個關係。對 $`I=-\mathcal H\{R\}`$ 作用 $`\mathcal H`$ 並用 P5，
得 $`\mathcal H\{I\}=-\mathcal H\mathcal H\{R\}=R`$，這是第二個。

數值（$`\omega\in(-400,400)`$，每單位 40 點，$`|\omega|\le20`$）：$`\max\lvert I+\mathcal H\{R\}\rvert=1.4\times10^{-7}`$，
$`\max\lvert R-\mathcal H\{I\}\rvert=5.1\times10^{-6}`$。對 $`X`$ 本身的求積分檢查：
$`X(2)=-0.12005-0.16000i`$，對照 $`1/(1+2i)^2=-0.12000-0.16000i`$。

### 習題 5

兩個轉換都有界。$`\widehat{\sin t/t}=\pi\,\mathbf 1_{|\omega|<1}`$，所以由 Plancherel，
$`\int(\sin t/t)^2dt=\frac1{2\pi}\int\pi^2\mathbf 1_{|\omega|<1}d\omega=\frac{\pi^2\cdot2}{2\pi}=\pi`$。
單一頻率 $`\omega=0`$ 在 $`L^2(\mathbb R)`$ 中不攜帶能量，所以 P6 給出 $`\|\mathcal Hx\|^2=\|x\|^2=\pi`$，因此
$`\int\bigl((1-\cos t)/t\bigr)^2dt=\pi`$ 亦成立。

以 $`f_s=20`$ 量測（矩形法則，視窗 $`[-L,L)`$），對照 $`\pi=3.14159`$：

| $`L`$ | $`\int(\sin t/t)^2`$ | $`\int((1-\cos t)/t)^2`$ |
|---|---|---|
| 25 | 3.10183 | 3.02269 |
| 100 | 3.13164 | 3.11176 |
| 400 | 3.13909 | 3.13412 |
| 1600 | 3.14097 | 3.13972 |

（對取樣後的 sinc 以 $`L=1600`$ 使用 `hht.hilbert`，$`\int(\mathcal Hx)^2`$ 為 $`3.13788`$。）缺額按 $`1/L`$ 縮小，
因為兩個被積函數的尾巴都以 $`1/t^2`$ 衰減，被省略的能量約為 $`\int_L^\infty t^{-2}dt`$。

### 習題 6

響應為 $`\sum_kh[k]e^{-ik\omega}=-2i\sum_{k\ge1}\frac{\sin k\omega}{\pi k}`$。利用
$`0<\omega<2\pi`$ 時 $`\sum_{k\ge1}\sin(k\omega)/k=(\pi-\omega)/2`$：

```math
H(\omega)=-i\Bigl(1-\frac\omega\pi\Bigr),\qquad0<\omega<\pi ,
```

所以振幅 1、頻率 $`\omega`$ 的 cosine 變成 $`(1-\omega/\pi)\sin\omega n`$（忽略截斷）。

在 32768 個樣本的記錄上量測（$`K=4000`$，增益由記錄中段對 $`\sin\omega n`$ 做投影得到）：

| $`\omega`$（rad/sample） | 量測增益 | $`1-\omega/\pi`$ |
|---|---|---|
| 0.1256 | 0.9588 | 0.9600 |
| 0.3141 | 0.8995 | 0.9000 |
| 0.6284 | 0.7998 | 0.8000 |
| 1.5708 | 0.4999 | 0.5000 |

在最低頻率，$`K=4000`$ 的截斷仍有影響（和的尾巴量級為 $`1/(K\omega)`$）；其餘各列吻合到小數點後三到四位。
在 $`\omega=\pi/2`$，輸出的振幅只有應有值的一半。

---

## 10. 參考文獻

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* E. C. Titchmarsh, *Introduction to the Theory of Fourier Integrals* (Oxford University Press, 1948).
* R. N. Bracewell, *The Fourier Transform and Its Applications*, 3rd ed. (McGraw-Hill, 2000).
* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995), chapter 2.
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992). doi:10.1109/5.135376
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
