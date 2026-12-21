# Analytic signal：實數訊號的複數表示

*搭配 [hilbert_transform_basics.zh-TW.md](hilbert_transform_basics.zh-TW.md)、
[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)、[bedrosian.zh-TW.md](bedrosian.zh-TW.md) 與
[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 閱讀。
English primary version: [analytic_signal.md](analytic_signal.md)。
以下所有數字皆由 [`demo_analytic_signal.py`](demo_analytic_signal.py) 印出。*

---

## 1. 為什麼要用複數訊號

實數訊號 $`x(t)`$ 的 Fourier transform $`\hat x(\omega)=\int x(t)e^{-i\omega t}dt`$ 具有對稱性

```math
\hat x(-\omega)=\overline{\hat x(\omega)} .
```

負頻率那一半是正頻率那一半的複共軛，本身不帶任何額外資訊。$`N`$ 個實數取樣的 DFT 只有
$`N`$ 個實數自由度，bin $`k=N/2+1,\dots,N-1`$ 是 bin $`1,\dots,N/2-1`$ 的鏡像。
在 $`N=2048`$ 的白雜訊記錄上量測：$`\max_k|X[N-k]-\overline{X[k]}|=3.4\times10^{-14}`$。

實數單頻波顯示了這種冗餘的代價。$`\cos(\omega_0t+\theta)`$ 是兩個反向旋轉的複指數之和，

```math
\cos(\omega_0t+\theta)=\tfrac12e^{i(\omega_0t+\theta)}+\tfrac12e^{-i(\omega_0t+\theta)},
```

而我們想要的量，振幅 $`1`$ 與相位 $`\omega_0t+\theta`$，只要保留**其中一個**就能直接讀出：
$`e^{i(\omega_0t+\theta)}`$ 的模是 $`1`$，輻角是 $`\omega_0t+\theta`$。**Analytic signal** 的想法是對每一個
訊號一次做到這件事：丟掉負頻率，把正頻率加倍（使實部仍然是 $`x`$），得到複數訊號

```math
z(t)=x(t)+i\,y(t),\qquad y=\mathcal H\{x\},
```

它的模與輻角是瞬時振幅與瞬時相位的自然候選。本教材從第一原理推導 $`z`$、證明它的性質、
說明「讀成振幅／相位」在哪裡精確、在哪裡不精確，並涵蓋離散（FFT）版本。
Hilbert transform 本身是 [hilbert_transform_basics.zh-TW.md](hilbert_transform_basics.zh-TW.md) 的主題；
離散轉換的取樣與端點效應細節在 [hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)。

**慣例。** $`\hat x(\omega)=\int x(t)e^{-i\omega t}dt`$，
$`x(t)=\frac1{2\pi}\int\hat x(\omega)e^{i\omega t}d\omega`$。$`\mathrm{sgn}(\omega)`$ 對
$`\omega>0,\,=0,\,<0`$ 分別為 $`1,\,0,\,-1`$，$`U(\omega)=\tfrac12\bigl(1+\mathrm{sgn}\,\omega\bigr)`$ 是單位步階（
$`U(0)=\tfrac12`$）。Hilbert transform $`\mathcal H`$ 的 Fourier multiplier 是 $`-i\,\mathrm{sgn}(\omega)`$，故
$`\omega_0>0`$ 時 $`\mathcal H\{\cos\omega_0t\}=\sin\omega_0t`$；在時域
$`\mathcal H\{x\}(t)=\frac1\pi\,\mathrm{PV}\!\int\frac{x(s)}{t-s}\,ds`$。

---

## 2. 構造

### 2.1 在頻域

**定義。** 實數 $`x`$ 的 analytic signal 是頻譜為下式的複數訊號

```math
\hat z(\omega)=2\,U(\omega)\,\hat x(\omega)=\bigl(1+\mathrm{sgn}\,\omega\bigr)\hat x(\omega),
```

也就是：把 $`\hat x`$ 的正頻率那一半加倍、負頻率那一半移除，$`\omega=0`$ 的成分只保留一次。等價地

```math
z(t)=\frac1{\pi}\int_0^{\infty}\hat x(\omega)\,e^{i\omega t}\,d\omega ,
```

其中 $`\hat x`$ 在 $`\omega=0`$ 的點質量（$`x`$ 的常數部分）只算一次，不加倍。

### 2.2 與 $`x+i\mathcal H\{x\}`$ 等價

**命題。** $`z=x+i\,\mathcal H\{x\}`$，即 $`\mathrm{Re}\,z=x`$ 且 $`\mathrm{Im}\,z=\mathcal H\{x\}`$。

*證明。* 一個方向：取 $`x+i\mathcal H\{x\}`$ 並做轉換，其頻譜是

```math
\hat x(\omega)+i\bigl(-i\,\mathrm{sgn}\,\omega\bigr)\hat x(\omega)=\bigl(1+\mathrm{sgn}\,\omega\bigr)\hat x(\omega)=2U(\omega)\hat x(\omega),
```

這就是定義。反方向：從定義出發，讀出 $`z`$ 的兩個部分。$`\bar z`$ 的頻譜是
$`\overline{\hat z(-\omega)}=2U(-\omega)\,\overline{\hat x(-\omega)}=2U(-\omega)\hat x(\omega)`$，
用到第 1 節的對稱性。因此

```math
\widehat{\mathrm{Re}\,z}=\tfrac12\bigl(\hat z+\widehat{\bar z}\bigr)=\bigl(U(\omega)+U(-\omega)\bigr)\hat x(\omega)=\hat x(\omega),
```

因為 $`U(\omega)+U(-\omega)=1`$，而

```math
\widehat{\mathrm{Im}\,z}=\frac1{2i}\bigl(\hat z-\widehat{\bar z}\bigr)=\frac{U(\omega)-U(-\omega)}{i}\,\hat x(\omega)=\frac{\mathrm{sgn}\,\omega}{i}\,\hat x(\omega)=-i\,\mathrm{sgn}(\omega)\,\hat x(\omega),
```

正是 Hilbert multiplier。$`\blacksquare`$

在時域，同一個敘述是 $`z=x*\bigl(\delta+\tfrac{i}{\pi t}\bigr)`$：analytic signal 是 $`x`$ 與一個複數核的卷積，
該核的實部是單位脈衝，虛部是 Hilbert 核 $`1/(\pi t)`$。

數值結果（`demo_analytic_signal.py`，S1；$`N=2048`$ 白雜訊，`hht.analytic_signal`）：
以權重 $`h=1+\mathrm{sgn}`$ 計，$`\max|z-\mathrm{ifft}(h\hat x)|=0`$，
$`\max|\mathrm{Re}\,z-x|=1.3\times10^{-15}`$，$`\max|\mathrm{Im}\,z-\mathcal H x|=1.3\times10^{-15}`$，
$`z`$ 在負頻率的能量比例為 $`4.6\times10^{-32}`$。

---

## 3. 性質與證明

### 3.1 頻譜是單邊的

依構造，$`\omega<0`$ 時 $`\hat z(\omega)=2U(\omega)\hat x(\omega)=0`$。反過來，頻譜在 $`\omega<0`$ 處為零的複數
訊號稱為 **analytic**。這是定義性質：以下的一切都由它推出。

### 3.2 實部就是訊號；虛部由它決定

$`\mathrm{Re}\,z=x`$ 已在 2.2 節證明。更強的敘述是唯一性結果。

> **命題（單邊延拓的唯一性）。** 若 $`w`$ 是複數訊號，滿足
> $`\mathrm{Re}\,w=x`$ 且 $`\omega<0`$ 時 $`\hat w(\omega)=0`$，則 $`w=z`$（至多差一個虛數常數，
> 對 $`w\in L^2`$ 而言該常數不可見）。

*證明。* $`\hat x=\tfrac12(\hat w(\omega)+\overline{\hat w(-\omega)})`$。$`\omega>0`$ 時，
第二項牽涉 $`\hat w`$ 在 $`-\omega<0`$ 處的值，為零，所以 $`\hat w(\omega)=2\hat x(\omega)`$。
$`\omega<0`$ 時依假設 $`\hat w(\omega)=0`$。單一點 $`\omega=0`$ 對 $`w\in L^2`$ 無關緊要（對於帶有常數部分的訊號，
$`x`$ 只固定了 $`\mathrm{Re}\,\hat w(0)=\hat x(0)`$，這就是虛數常數的自由度）。所以 $`\hat w=2U\hat x=\hat z`$。$`\blacksquare`$

因此，把實數訊號補成沒有負頻率的複數訊號只有唯一一種方式，就是 $`z=x+i\mathcal H\{x\}`$。數值上（S6），
在 $`z`$ 上加一個負頻率項 $`0.3e^{-i2\pi\,2t}`$ 會使 $`\mathrm{Re}\,z`$ 改變 $`0.30`$，結果就不再是 $`x`$ 的延拓。

### 3.3 $`|z|\ge|x|`$，以及何時取等號

由於 $`|z|^2=x^2+(\mathcal H x)^2`$，

```math
|z(t)|\ \ge\ |x(t)|,\qquad\text{with equality at }t\text{ if and only if }\ \mathcal H\{x\}(t)=0 .
```

若處處相等，則必有 $`\mathcal H x\equiv0`$，即 $`i\,\mathrm{sgn}(\omega)\hat x=0`$，所以 $`\hat x`$ 支撐在
$`\omega=0`$：$`x`$ 是常數（若 $`x\in L^2`$ 則 $`x=0`$）。特別是**每個非常數訊號都有 $`|z|>|x|`$ 的點**：
$`|z|`$ 是一個包絡，只在正交分量過零的地方碰到 $`|x|`$。對 $`x=\cos\omega_0t`$，$`\mathcal H x=\sin\omega_0t`$ 在
$`x`$ 的極值處為零，那裡 $`|z|=|x|=1`$，而 $`|z|`$ 處處為 $`1`$。

量測（S1）：對白雜訊（$`N=2048`$），每個取樣點都有 $`|z|\ge|x|`$，
$`\min(|z|-|x|)=9.6\times10^{-9}`$；對 $`\cos 2\pi\,8t`$，$`|z|=1.000000`$ 處處成立，在
$`t=0.3125`$ s（此處 $`\mathcal H x=7.7\times10^{-17}`$）$`|z|-|x|=0`$；對常數 $`3`$，$`\mathcal H x=0`$ 且
$`|z|=|x|=3`$。

### 3.4 Idempotence

因為 $`\mathrm{Re}\,z=x`$，「取實部再形成 analytic signal」就是恆等運算：

```math
\mathcal A\{\mathrm{Re}\,z\}=\mathcal A\{x\}=z ,
```

其中 $`\mathcal A`$ 表示 analytic-signal 運算子。反向也有用：*任何*頻譜為單邊的複數訊號都是它自己實部的 analytic
signal（由 3.2 的命題）。量測：$`\max|\mathcal A\{\mathrm{Re}\,z\}-z|=1.5\times10^{-15}`$（S1）。

### 3.5 和、縮放、微分、平移、反向

這些都來自 $`\mathcal A`$ 是把頻譜乘上固定函數 $`2U(\omega)`$，以及唯一性命題。

| 對 $`x`$ 的運算 | 對 $`z`$ 的效果 | 原因 |
|---|---|---|
| $`x+y`$ | $`z_x+z_y`$ | multiplier 是線性的 |
| $`\alpha x`$，$`\alpha`$ 為實數 | $`\alpha z`$ | multiplier 是線性的 |
| $`x'`$ | $`z'`$ | $`2U(\omega)\,i\omega\hat x=i\omega\,\hat z`$ |
| $`x(t-t_0)`$ | $`z(t-t_0)`$ | multiplier 與 $`e^{-i\omega t_0}`$ 可交換 |
| $`x(ct)`$，$`c>0`$ | $`z(ct)`$ | 頻譜被拉伸但正頻率仍為正 |
| $`x(ct)`$，$`c<0`$ | $`\overline{z(ct)}`$ | $`x(ct)`$ 的正頻率來自 $`x`$ 的負頻率 |
| $`\mathrm{Re}(e^{i\alpha}z)=\cos\alpha\,x-\sin\alpha\,\mathcal H x`$ | $`e^{i\alpha}z`$ | $`e^{i\alpha}z`$ 是單邊的；套用唯一性命題 |

最後一列說的是：把 phasor 旋轉一個固定角度，得到的是旋轉後實部的 analytic signal；對 $`\alpha=\pi/2`$，
$`\mathcal A\{-\mathcal H x\}=iz`$。注意 $`\mathcal A`$ 只在**實數**上是線性的：對複數 $`\alpha`$，$`\mathcal A\{\alpha x\}=\alpha z`$
是錯的（輸入必須是實數）。

在頻帶受限的雜訊上量測（S2；$`N=4096`$，bin $`1..N/4`$，所以沒有 DC 或 Nyquist 成分），
所有恆等式都在捨入誤差內成立：

| 性質 | 最大誤差 |
|---|---|
| 和 $`\mathcal A\{x+y\}-(z_x+z_y)`$ | $`4.1\times10^{-17}`$ |
| 實數縮放（$`-2.5`$） | $`8.3\times10^{-17}`$ |
| 微分 $`\mathcal A\{x'\}-z'`$ | $`5.1\times10^{-17}`$ |
| 循環平移 37 個取樣 | $`3.6\times10^{-17}`$ |
| 反向 $`\mathcal A\{x(-t)\}-\overline{z(-t)}`$ | $`3.6\times10^{-17}`$ |
| $`\mathrm{Re}\,z-x`$ | $`2.4\times10^{-17}`$ |
| $`\mathcal A\{\mathrm{Re}\,z\}-z`$ | $`3.0\times10^{-17}`$ |
| 旋轉 $`\mathcal A\{-\mathcal H x\}-iz`$ | $`3.1\times10^{-17}`$ |

這張表**沒有**說的是：和的模不是模的和。$`z_{x+y}=z_x+z_y`$ 精確可加，但 $`|z_x+z_y|`$ 不可加，
這正是第 5 節雙音例子有趣之處。

### 3.6 在上半平面解析之函數的邊界值

把定義中的積分的時間變數延拓到複平面，$`\zeta=t+iy`$：

```math
Z(\zeta)=\frac1\pi\int_0^\infty\hat x(\omega)\,e^{i\omega\zeta}\,d\omega
=\frac1\pi\int_0^\infty\hat x(\omega)\,e^{i\omega t}e^{-\omega y}\,d\omega .
```

當 $`y>0`$，因子 $`e^{-\omega y}`$ 使積分收斂（被積函數對 $`\zeta`$ 解析），只要 $`\hat x`$ 的成長是溫和的，
所以 $`Z`$ 在**上半平面 $`y>0`$ 解析**，而 $`z(t)=\lim_{y\downarrow0}Z(t+iy)`$ 是它的邊界值。
負頻率項本來會是 $`e^{-i|\omega|\zeta}=e^{-i|\omega|t}e^{+|\omega|y}`$，在上半平面會發散：
這就是為什麼 analytic signal 保留的*恰好*是能向上解析延拓的那一半頻譜。

與 Cauchy 積分的關係是 Plemelj（Sokhotski）公式。對 $`\mathrm{Im}\,\zeta>0`$ 定義

```math
F(\zeta)=\frac1{2\pi i}\int_{-\infty}^{\infty}\frac{x(s)}{s-\zeta}\,ds .
```

它從上方的邊界值是 $`F(t+i0)=\tfrac12x(t)+\frac1{2\pi i}\,\mathrm{PV}\!\int\frac{x(s)}{s-t}ds`$，
而因為 $`\frac1{2\pi i}\mathrm{PV}\!\int\frac{x(s)}{s-t}ds=\frac{i}{2\pi}\mathrm{PV}\!\int\frac{x(s)}{t-s}ds=\tfrac12i\,\mathcal H\{x\}(t)`$，

```math
2F(t+i0)=x(t)+i\,\mathcal H\{x\}(t)=z(t).
```

所以 analytic signal 是 $`x`$ 的 Cauchy 積分邊界值的兩倍，而
$`\mathrm{Re}\,Z(t+iy)`$ 是 $`x`$ 向半平面的 Poisson（調和）延拓。關係
$`\mathrm{Im}\,z=\mathcal H\{\mathrm{Re}\,z\}`$ 是 Cauchy–Riemann 方程在邊界上的版本。（這只是草稿式的說明：積分
需要 $`x`$ 衰減，或以分佈處理；完整敘述見 Titchmarsh 或 Bracewell。）

### 3.7 因果訊號

不要混淆「因果」的兩種用法。時間與頻率扮演對偶的角色：

* 若 $`x(t)=0`$（$`t<0`$）（**因果訊號**），則 $`\hat x(\omega)`$ 是在 $`\omega`$ 平面*下*半部解析之函數的邊界值。
  於是 $`\mathrm{Re}\,\hat x`$ 與 $`\mathrm{Im}\,\hat x`$
  是**頻率**變數上的 Hilbert 對（Kramers–Kronig 關係）。
* Analytic signal 是鏡像的敘述：$`z(t)`$ 是在**時間**平面上半部解析之函數的邊界值，而 $`\mathrm{Re}\,z`$、$`\mathrm{Im}\,z`$ 是
  **時間**變數上的 Hilbert 對。

**因果訊號的 analytic signal 不是因果的。** 事實上，沒有非零訊號能同時是 analytic 且因果的：若 $`z`$ 在 $`t<0`$ 處為零，則 $`\hat z`$ 是
在下半平面解析之函數的邊界值，而它又在半直線 $`\omega<0`$ 上為零；
在半平面解析、且邊界值在一個區間上為零的函數恆為零（邊界值的一個經典唯一性定理）。因此若 $`x\ne0`$ 因果，則 $`\mathcal H x`$ 不能在 $`t<0`$ 處為零：
analytic signal 在訊號開始之前就有「前回聲」。對 $`x(t)=e^{-t}u(t)`$ 與 $`t<0`$，
Hilbert 積分沒有奇異點，給出

```math
\mathcal H\{x\}(t)=-\frac1\pi\int_0^\infty\frac{e^{-s}}{s+|t|}\,ds=-\frac1\pi\,e^{|t|}E_1(|t|),\qquad E_1(\tau)=\int_\tau^\infty\frac{e^{-u}}{u}\,du .
```

當 $`|t|`$ 大時，衰減只有 $`-1/(\pi|t|)`$。量測（S7；$`f_s=50`$，視窗 $`|t|<400`$）：

| $`t`$ | $`-1`$ | $`-2`$ | $`-4`$ | $`-8`$ |
|---|---|---|---|---|
| $`\mathcal H x`$，FFT | $`-0.18978`$ | $`-0.11499`$ | $`-0.06567`$ | $`-0.03572`$ |
| $`-\frac1\pi e^{\tau}E_1(\tau)`$ | $`-0.18982`$ | $`-0.11501`$ | $`-0.06568`$ | $`-0.03574`$ |

$`z`$ 的能量中位於 $`t<0`$ 的比例是 $`0.2487`$（視窗 $`|t|<100`$）與
$`0.2497`$（視窗 $`|t|<400`$），儘管 $`x`$ 本身在那裡沒有能量。FFT 計算的是積分的週期版本，並且對 $`t=0`$ 的跳變取樣；表中最大差異為 $`4.6\times10^{-5}`$。
兩個視窗下 $`\sum(\mathcal H x)^2/\sum x^2`$ 分別為 $`0.9900`$ 與 $`0.9975`$：有限視窗所缺少的能量就是緩慢的 $`1/t`$ 尾巴。
這就是 analytic signal 不能不經延遲而即時計算的原因（7.5 節）。

---

## 4. 振幅與相位：標準的那一對不是唯一的一對

由 $`z`$ 我們定義

```math
a(t)=|z(t)|,\qquad \varphi(t)=\arg z(t)\ (\text{unwrapped}),\qquad x=a\cos\varphi,\qquad \dot\varphi/2\pi=\text{instantaneous frequency}.
```

**這是標準（canonical）的選擇，但不是把 $`x`$ 寫成 $`a\cos\varphi`$ 的唯一方式。** 給定
*任何*振幅 $`a(t)\ge|x(t)|`$，相位 $`\varphi=\arccos(x/a)`$ 都精確滿足
$`a\cos\varphi=x`$。即使 $`a\equiv1`$，$`\varphi\to-\varphi`$ 也是第二個解。所以
「振幅乘以相位的餘弦」這個表示本身並不決定那一對，需要一個定義。三個觀察可以整理這個討論。

1. **Analytic 性挑出一對。** 由唯一性命題（3.2），在滿足 $`\mathrm{Re}\,u=x`$ 的複數訊號
   $`u=ae^{i\varphi}`$ 中，至多有一個沒有負頻率，就是 $`u=z`$。
   要求 $`u`$ 為 analytic 就是 Gabor 與 Ville 的定義。它也消除了正負號的歧義：
   $`(1,-2\pi t)`$ 與 $`(1,2\pi t)`$ 都給出 $`\cos2\pi t`$，但 $`e^{-i2\pi t}`$ 的全部能量都在負頻率。
2. **其他的對可能是完全合理的 $`x`$ 表示，但作為「頻率」卻是錯的。**
   對 $`x=\cos2\pi t`$ 量測（S6）：標準的對有 $`|z|=1`$，負頻率
   能量比例為 $`3.5\times10^{-32}`$。對 $`a=1.5+0.4\cos6\pi t`$、$`\varphi=\arccos(x/a)`$，
   它重現 $`x`$ 到 $`3.3\times10^{-16}`$，然而它的「頻率」$`\dot\varphi/2\pi`$ 範圍是
   $`-1.24`$ 到 $`1.24`$ Hz、平均 $`0`$，它的相位從不纏繞（停留在 $`[0.940,\,2.712]`$ rad），且 $`ae^{i\varphi}`$ 的能量有 $`13.6\%`$
   位於負頻率。「$`x=a\cos\varphi`$」本身並不禁止這一對；只有單邊性要求禁止。
3. **標準的對不一定等於您原本意圖的那一對。** 若訊號是*用*已知的 $`(a,\varphi)`$ 建造成
   $`a\cos\varphi`$，則 analytic signal 恰好在 $`ae^{i\varphi}`$ 沒有負頻率時才還給您那一對；否則它還給另一對。對 AM
   訊號 $`(1+0.5\cos2\pi\,14t)\cos2\pi\,10t`$，那一對 $`(a,2\pi\,10t)`$ 精確重現 $`x`$，
   但 $`ae^{i\varphi}`$ 有 $`5.6\%`$ 的能量在負頻率，且
   $`\max|z-ae^{i\varphi}|=0.499`$（S3 與 S6），所以 analytic signal **不會**還給它。當
   條件成立時，$`z=ae^{i\varphi}`$ 精確成立：
   [bedrosian.zh-TW.md](bedrosian.zh-TW.md) 陳述並證明該條件（Bedrosian 定理），並給出條件不成立時
   誤差的精確公式。

歷史上：Gabor（1946）引入 $`x+i\mathcal H\{x\}`$ 作為與實數訊號相配的複數訊號；
Ville（1948）把它發展成「analytic signal」，並用它的相位導數作為
瞬時頻率；Bedrosian（1963）給出乘積定理，說明何時
振幅／相位的讀法是精確的。Cohen（*Time-Frequency Analysis*，第 2 章）與 Boashash（1992）
討論了為什麼振幅／相位對不唯一、什麼條件使 analytic signal 的
那一對是合理的，以及條件失敗時出現的悖論（負頻率、
落在頻譜之外的頻率）；Huang 等人（2009）針對 HHT 討論同樣的問題。另一條
取得振幅與頻率而不使用 Hilbert transform 的路是 Maragos、Kaiser 與 Quatieri（1993）的 energy
separation 演算法。瞬時頻率本身在 [instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 中處理。

---

## 5. 具有精確 analytic signal 的範例

S3 全部使用 $`f_s=100`$ Hz 與 $`T=20`$ s，兩端各修剪一秒（FFT 假設
週期性；見 7.4 節）。

**單頻波。** $`x=A\cos(\omega_0t+\theta)`$ 給出 $`z=Ae^{i(\omega_0t+\theta)}`$（$`\omega_0>0`$）：一個長度
固定、以固定速度旋轉的 phasor。對 $`2\cos(2\pi\,5t+0.7)`$ 量測：
$`\max|z-2e^{i(\cdot)}|=2.9\times10^{-13}`$。

**調幅（何時精確）。** 當 $`a`$ 的頻譜停留在 $`\omega_0`$ 以下時（Bedrosian），$`x=a(t)\cos\omega_0t`$ 的
$`z=a(t)e^{i\omega_0t}`$ 精確成立。取 $`a=1+0.5\cos2\pi t`$ 與 $`f_0=10`$ Hz：
$`3.8\times10^{-13}`$。取 $`a=1+0.5\cos2\pi\,14t`$（其頻譜越過 $`f_0`$）：
$`0.499`$，也就是調變深度 $`m=0.5`$（下旁帶 $`f_0-14=-4`$ Hz 折回）。

**線性 chirp。** $`x=\cos\varphi`$，$`\varphi=2\pi(3t+0.25t^2)`$，掃頻 $`3\to13`$ Hz。
$`e^{i\varphi}`$ 的頻譜分佈在 $`3`$ 到 $`13`$ Hz，在 $`0`$ 以下只有很小的尾巴，所以
$`z\approx e^{i\varphi}`$：$`\max|z-e^{i\varphi}|=9.6\times10^{-4}`$，相對於 $`3+0.5t`$ 的瞬時頻率
誤差為 $`1.0\times10^{-2}`$ Hz。它很小但不為零，因為 $`e^{i\varphi}`$
並非精確單邊。

**Gaussian 窗的單頻波。** $`x=g(t)\cos\omega_0t`$，$`g=e^{-t^2/2s^2}`$，其頻譜為
$`\hat g(\omega)=s\sqrt{2\pi}e^{-s^2\omega^2/2}`$，在 $`\omega_0`$ 以下從不精確為零，所以
$`z=ge^{i\omega_0t}`$ 只是近似成立。由於 $`\mathrm{Re}\,z=x=\mathrm{Re}(ge^{i\omega_0t})`$，
誤差就是 Bedrosian 誤差 $`|\mathcal H x-g\sin\omega_0t|`$，以 $`\mathrm{erfc}(\omega_0s/\sqrt2)`$ 為界
（[bedrosian.zh-TW.md](bedrosian.zh-TW.md)，3.3 節）。對 1 Hz 單頻波在整段記錄上量測：

| $`\omega_0s`$ | 1.571 | 3.142 | 4.712 | 6.283 |
|---|---|---|---|---|
| $`s`$（以週期計） | 0.25 | 0.50 | 0.75 | 1.00 |
| $`\max\lvert z-ge^{i\omega_0t}\rvert`$ | $`6.3\times10^{-2}`$ | $`8.6\times10^{-4}`$ | $`1.2\times10^{-6}`$ | $`1.4\times10^{-10}`$ |
| 上界 $`\mathrm{erfc}(\omega_0s/\sqrt2)`$ | $`1.2\times10^{-1}`$ | $`1.7\times10^{-3}`$ | $`2.4\times10^{-6}`$ | $`3.3\times10^{-10}`$ |
| 比值 | 0.54 | 0.51 | 0.48 | 0.43 |

誤差如 Gaussian 尾巴般下降：一旦標準差達到載波週期的一半
（$`\omega_0s\approx3.1`$），analytic signal 作為 Gaussian 調變的 phasor 就好於 $`10^{-3}`$（量測 $`8.6\times10^{-4}`$）。

**雙音：不是單一 phasor。** 令 $`x=\cos\omega_1t+b\cos\omega_2t`$，$`b>0`$ 且
$`\omega_2>\omega_1>0`$。兩個成分都在正頻率，所以精確地

```math
z=e^{i\omega_1t}+b\,e^{i\omega_2t}=e^{i\omega_1t}\bigl(1+b\,e^{i\Delta t}\bigr),\qquad\Delta=\omega_2-\omega_1 .
```

這是**兩個** phasor 之和，不是一個模緩慢變化的 phasor。於是
（第二個公式在習題 3 推導）

```math
|z|^2=1+b^2+2b\cos\Delta t,\qquad
f(t)=\frac{\dot\varphi}{2\pi}=f_1+\Delta f\,\frac{b^2+b\cos\Delta t}{1+b^2+2b\cos\Delta t},
```

結論：

* 振幅在 $`|1-b|`$ 與 $`1+b`$ 之間**拍頻**。
* 瞬時頻率在振幅峰值（$`\cos\Delta t=1`$）處為 $`f_1+\Delta f\,\dfrac{b}{1+b}`$，在
  振幅谷值（$`\cos\Delta t=-1`$）處為 $`f_1-\Delta f\,\dfrac{b}{1-b}`$。$`b<1`$ 時谷值**低於 $`f_1`$**，即
  落在區間 $`[f_1,f_2]`$ 之外；$`b>1`$ 時它**高於 $`f_2`$**，因為 $`b/(b-1)>1`$。
  訊號在那些頻率上沒有能量：瞬時頻率是複數曲線 $`z(t)`$ 的性質，
  不是頻譜的性質。
* 一個拍週期內 $`f(t)`$ 的平均，在 $`b<1`$ 時是 $`f_1`$，在 $`b>1`$ 時是 $`f_2`$：曲線
  $`1+be^{i\Delta t}`$ 是以 $`1`$ 為圓心、半徑 $`b`$ 的圓，每個拍週期繞原點一圈
  僅當 $`b>1`$；纏繞數決定了長時間的相位追隨哪一個單頻的頻率。
  在 $`b=1`$ 時圓通過原點：$`|z|`$ 達到 $`0`$，相位跳變 $`\pi`$。

量測（S4；$`f_1=10`$、$`f_2=12`$ Hz，$`f_s=1000`$ Hz，$`T=20`$ s）：

| $`b`$ | $`\lvert z\rvert`$ 範圍 | 預測 | IF 最小 | IF 最大 | 預測 IF 範圍 | 平均 IF |
|---|---|---|---|---|---|---|
| 0.5 | 0.500 .. 1.500 | 0.50 .. 1.50 | 8.00 | 10.67 | 8.00 .. 10.67 | 10.000 |
| 2.0 | 1.000 .. 3.000 | 1.00 .. 3.00 | 11.33 | 14.00 | 11.33 .. 14.00 | 12.000 |

（所測的每個 $`b`$，$`\max|z-(e^{i\omega_1t}+be^{i\omega_2t})|`$ 至多為 $`1.3\times10^{-12}`$）。$`b=0.5`$ 時
瞬時頻率降到 $`8`$ Hz，低於兩個單頻；$`b=2`$ 時升到 $`14`$ Hz，
高於兩個單頻。六個 $`b`$ 值的完整表格在習題 3，而
phasor 圖在圖 1。這個例子就是
[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md) 中警告的背後依據：相位導數
只對單一振盪（IMF）才有意義。

![two tones](figures/analytic_two_tone.png)

*圖 1。左：$`b=0.5`$（不包圍原點）與
$`b=2`$（包圍原點）的 $`ze^{-i\omega_1t}=1+be^{i\Delta t}`$。中：瞬時頻率離開 $`[10,12]`$ Hz。右：振幅拍頻。*

---

## 6. Analytic signal 與 complex demodulation

**Complex demodulation** 在參考頻率 $`\omega_0`$ 處把 $`x`$ 乘上 $`2e^{-i\omega_0t}`$
再做低通濾波。對 $`x=\mathrm{Re}\,u`$，$`u=a(t)e^{i(\omega_0t+\theta_0)}`$，

```math
2x\,e^{-i\omega_0t}=\underbrace{a\,e^{i\theta_0}}_{\text{baseband}}+\underbrace{a\,e^{-i\theta_0}\,e^{-2i\omega_0t}}_{\text{image at }-2\omega_0},
```

基頻項的頻譜在 $`|\omega|\le W`$（$`W`$ 為 $`a`$ 的頻寬），而 image 以
$`-2\omega_0`$ 為中心，半寬相同。截止頻率為 $`\omega_c`$ 的理想低通濾波器恰好還給
$`ae^{i\theta_0}`$，**若且唯若 $`W\le\omega_c\le2\omega_0-W`$**，這個視窗只有在
$`W\le\omega_0`$ 時才非空。

**等價性。** 向下平移後的 analytic signal 給出同樣的基頻，
$`z\,e^{-i\omega_0t}=ae^{i\theta_0}`$，恰好在 $`W<\omega_0`$（Bedrosian 條件）時成立。更一般地，
對 $`\omega_c<\omega_0`$，低通後乘積的頻譜是 $`2\hat x(\omega+\omega_0)`$ 限制在
$`|\omega|<\omega_c`$，這是**帶通濾波後**的 $`x`$（頻帶
$`\omega_0\pm\omega_c`$）的 analytic signal 向下平移 $`\omega_0`$：

```math
\mathrm{LP}_{\omega_c}\{2x\,e^{-i\omega_0t}\}=e^{-i\omega_0t}\,\mathcal A\{\mathrm{BP}_{\omega_0\pm\omega_c}\,x\} .
```

所以兩種程序是同一個運算，只是 demodulation 包含頻帶選擇而 analytic
signal 不含。量測（S5；$`x=(1+0.5\cos2\pi\,0.5t)\cos(2\pi\,10t+0.3)`$，$`T=40`$ s，每個頻率都是
精確的 FFT bin，誤差是相對於真值 $`(1+0.5\cos2\pi\,0.5t)e^{0.3i}`$）：

| 方法 | $`f_c`$（Hz） | 最大誤差 |
|---|---|---|
| analytic signal，平移 | 無 | $`9.8\times10^{-13}`$ |
| demodulation | 0.25 | $`0.500`$ |
| | 0.40 | $`0.500`$ |
| | 0.60 | $`2.7\times10^{-13}`$ |
| | 1.0 | $`2.9\times10^{-13}`$ |
| | 5 | $`5.3\times10^{-13}`$ |
| | 10 | $`7.7\times10^{-13}`$ |
| | 15 | $`8.5\times10^{-13}`$ |
| | 19 | $`8.0\times10^{-13}`$ |
| | 19.6 | $`0.250`$ |
| | 21 | $`1.500`$ |

上面預測的視窗是 $`W=0.5<f_c<2f_0-W=19.5`$ Hz：在視窗之外，不是包絡的一條旁帶被切掉
（$`W`$ 以下誤差為 $`0.5`$），就是 image 旁帶漏進來（漏進一條為 $`0.25`$，三條譜線全漏為 $`1.5`$）。
以失諧的頻率 demodulate（9.5 Hz 而非 10 Hz，$`f_c=3`$ Hz）會得到
平移後的 analytic signal，誤差 $`6.2\times10^{-13}`$，與公式預測一致。

**何時不同。** 取兩個單頻 $`\cos2\pi\,10t+0.5\cos2\pi\,14t`$。

* 在 $`10`$ Hz 以 $`f_c=2`$ Hz demodulate，只保留 $`10`$ Hz 的單頻：$`|b|=1.0000`$，IF
  $`=10.0000`$ Hz。
* Analytic signal 兩者都保留：以 100 Hz 取樣時，$`|z|`$ 範圍為 $`0.508`$ 到 $`1.500`$，瞬時頻率為 $`6.38`$ 到
  $`11.33`$ Hz；取樣得到的最小值沒碰到只持續一瞬間的精確值 $`|z|=0.500`$ 與
  $`f_1-\Delta f\,b/(1-b)=6.00`$ Hz（又是第 5 節的雙音圖像）。

因此 demodulation *要求您*指定哪個頻帶、哪個載波；analytic signal 什麼都不問，
照單全收頻譜中存在的任何內容，包括那些「振幅與頻率」
沒有意義的內容。這就是為什麼 HHT 先用 EMD 一次把一個振盪交給 Hilbert transform
（[imf.zh-TW.md](imf.zh-TW.md)）。實務上 demodulation 也使用因果的低通
濾波器，帶有過渡帶與延遲，而理想的 analytic signal 是非因果的
（3.7 節、7.5 節）。

---

## 7. 離散 analytic signal

### 7.1 FFT 權重

對 $`N`$ 個取樣，DFT multiplier $`1+\mathrm{sgn}`$ 變成權重向量 $`h[k]`$，在反 FFT 之前乘到
$`X[k]`$ 上。Bin $`1\le k<N/2`$ 是正頻率並被加倍；
$`N/2`$ 以上的 bin 是負頻率並被丟棄；DC 與（偶數 $`N`$ 的）Nyquist 只保留一次：

```math
h[k]=\begin{cases}1&k=0,\\2&1\le k<N/2,\\1&k=N/2\ (N\text{ even}),\\0&\text{otherwise.}\end{cases}
```

程式（`hht.analytic_signal`）印出，例如 $`N=8`$ 時 $`h=[1,2,2,2,1,0,0,0]`$，
$`N=9`$ 時 $`h=[1,2,2,2,2,0,0,0,0]`$。這些權重等於 $`1+\mathrm{sgn}`$，其中 DC 與 Nyquist 處
$`\mathrm{sgn}=0`$（S1，$`\max|h-(1+\mathrm{sgn})|=0`$）。

### 7.2 為什麼 DC 與 Nyquist 權重是 1，以及 Nyquist 做了什麼

bin $`k`$ 的鏡像是 bin $`N-k`$。Bin $`0`$ 與 $`N/2`$ 是它們自己的鏡像，
而對實數訊號 $`X[0]`$ 與 $`X[N/2]`$ 是實數。沒有「另一半」可以折疊進來，所以把它們加倍會多加一份
假的複本。量測（S8，$`N=2048`$，白雜訊）：正確權重下 $`\max|\mathrm{Re}\,z-x|=0`$，
但 DC 權重為 $`2`$ 時是 $`0.012`$，Nyquist 權重為 $`2`$ 時是 $`0.012`$，兩者都為 $`2`$ 時是 $`0.025`$：此時實部不再是 $`x`$。

Nyquist bin 還有另一個特點：取樣後的正弦 $`\cos(\pi n+\phi)=\cos\phi\,(-1)^n`$
**沒有可觀測的相位**，因為 $`\sin(\pi n+\phi)=\sin\phi\cdot(-1)^n`$ 是同一個交替
序列，只是振幅不同。所以離散 Hilbert transform 把 Nyquist
成分送到 $`0`$，與 DC 相同。量測：$`\cos(\pi n+0.3)`$ 與 $`\cos(\pi n+1.2)`$ 的
$`\max|\mathcal H x|\le1.1\times10^{-12}`$，且 $`|z|=0.9553=|\cos0.3|`$，$`0.3624=|\cos1.2|`$（相位遺失：$`|z|=|x|`$）。在 bin $`1020`$ 與 $`1023`$（正好低於 Nyquist bin $`1024`$，$`N=2048`$）的單頻波
精確到 $`7.5\times10^{-13}`$ 與 $`1.3\times10^{-12}`$。

### 7.3 偶數與奇數 $`N`$

奇數 $`N`$ 沒有 Nyquist bin：bin $`1,\dots,(N-1)/2`$ 是正頻率，
$`(N+1)/2,\dots,N-1`$ 是負頻率，權重為 $`2`$ 與 $`0`$。上面所述全部不變地成立。
對 $`N=2047`$ 量測：$`\max|\mathrm{Re}\,z-x|=1.8\times10^{-15}`$，負頻率能量 $`7.1\times10^{-32}`$。一個精確的恆等式（習題 5）把
$`z`$ 的能量與 $`x`$ 的能量連起來：

```math
\sum_n|z[n]|^2=2\sum_nx[n]^2-\frac{X[0]^2}{N}-\frac{X[N/2]^2}{N}\quad(N\text{ even; omit the last term for }N\text{ odd}).
```

數值上，$`N=2048`$ 兩邊都是 $`3927.851131`$，$`N=2047`$ 是 $`4234.652667`$。係數
$`2`$ 說的是 analytic signal 的能量是 $`x`$ 的兩倍（虛部帶有
與實部一樣多的能量，除了 DC 與 Nyquist 項）。

### 7.4 週期性環繞的端點效應

FFT 把記錄視為週期訊號的一個週期，所以離散的 $`z`$ 只對在記錄上週期的
訊號才精確；否則最前與最後幾個週期會被破壞。這個
效應、它的大小，以及該修剪多少，在 [hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md) 處理，
此處不重複。上面的雙音、demodulation 與離散權重實驗用包含整數個週期的記錄，
或以修剪來避開它。

### 7.5 因果 FIR 近似是不同的東西

理想的 Hilbert 濾波器的脈衝響應在奇數 $`k`$ 為 $`h[k]=2/(\pi k)`$、偶數
$`k`$ 為 $`0`$，延伸到 $`\pm\infty`$；它是非因果的。一個奇數長度 $`L`$ 的有限脈衝響應近似，
以窗函數截斷（此處用 Hamming）並延遲 $`D=(L-1)/2`$ 個取樣，就是
因果的。它與 FFT 的 analytic signal 有三處不同。

1. **延遲。** 輸出 $`\mathrm{Im}\,z`$ 落後 $`D`$ 個取樣，所以實部必須延遲相同
   的量。（S9：$`L=63`$ 個係數的因果使用等於置中濾波器延遲 $`D=31`$ 個取樣，差為 $`0`$。）
2. **邊緣。** 奇數長度的反對稱濾波器有 $`A(\omega)=2\sum_{k>0}h[k]\sin\omega k`$，在
   $`\omega=0`$ 與 $`\omega=\pi`$ 為 $`0`$；這與理想響應在這兩點相符，但理想響應緊鄰它們就跳到 $`\pm1`$，
   有限濾波器需要過渡帶。在 DC 與 Nyquist 附近，
   FIR「analytic signal」有振幅誤差。
3. **長度。** 過渡帶寬度依 $`1/L`$ 縮放。

量測的振幅響應 $`A(f)`$（理想值 $`1`$），以及所得單位振幅單頻波的 analytic signal 誤差
$`\max|z_{\mathrm{FIR}}-z_{\mathrm{FFT}}|`$（S9；兩端各修剪 $`L`$ 長度）：

| $`L`$ | $`A`$ 於 $`f=0.02`$ | $`0.05`$ | $`0.10`$ | $`0.25`$ | $`0.45`$ | $`0.49`$ |
|---|---|---|---|---|---|---|
| 15 | 0.3018 | 0.6723 | 0.9597 | 0.9925 | 0.6723 | 0.1535 |
| 31 | 0.5937 | 0.9781 | 1.0012 | 0.9968 | 0.9781 | 0.3192 |
| 63 | 0.9303 | 1.0011 | 0.9994 | 0.9984 | 1.0011 | 0.6080 |
| 127 | 1.0023 | 0.9994 | 1.0011 | 0.9992 | 0.9994 | 0.9362 |
| 255 | 1.0023 | 1.0010 | 0.9998 | 0.9996 | 1.0010 | 1.0019 |

| $`L`$ | 誤差於 $`f=0.02`$ | $`0.05`$ | $`0.10`$ | $`0.25`$ | $`0.45`$ | $`0.49`$ |
|---|---|---|---|---|---|---|
| 15 | 0.6979 | 0.3272 | 0.0400 | 0.0075 | 0.3272 | 0.8463 |
| 31 | 0.4059 | 0.0217 | 0.0012 | 0.0032 | 0.0217 | 0.6805 |
| 63 | 0.0694 | 0.0011 | 0.0005 | 0.0016 | 0.0011 | 0.3915 |
| 127 | 0.0023 | 0.0006 | 0.0011 | 0.0008 | 0.0006 | 0.0635 |
| 255 | 0.0023 | 0.0010 | 0.0003 | 0.0004 | 0.0010 | 0.0018 |

在頻帶中段，$`L=31`$ 時誤差已接近 $`10^{-3}`$，但在 DC 或 Nyquist 附近，誤差是 $`1-A`$：除非
$`L`$ 很長，否則很大。FFT 版本沒有這種隨頻率變化的誤差，代價是非因果
且為週期的。

---

## 8. Phasor 圖像

Analytic signal 是複數平面上的一個點 $`z(t)`$。它的模是到
原點的距離，輻角是極角，所以只有一個振盪的訊號描出一條螺旋，
其半徑是振幅，角速度是 $`2\pi`$ 乘以瞬時頻率。
原始訊號 $`x=\mathrm{Re}\,z`$ 是這個旋轉的點在實軸上的**影子**；$`\mathcal H x=\mathrm{Im}\,z`$ 是它在虛軸上的影子，
相差四分之一圈，落後或領先。圖 2 使用
$`x=\sin^2(\pi t/4)\,(1+0.4\cos2\pi\,0.7t)\cos\bigl(2\pi(3t+0.4t^2)\bigr)`$，這是一個從 $`3`$ 到 $`6.2`$ Hz 的 chirp，
外加平滑的包絡。

![phasor](figures/analytic_phasor.png)

*圖 2。左：實數訊號的頻譜是對稱的。中：analytic signal 的正半邊加倍，負頻率沒有任何東西。
右：複數平面上的 $`z(t)`$，起點與
終點都在原點；半徑是 $`|z|`$，角度是 $`\arg z`$。*

從圖中可以讀出三種情況（對照 [imf.zh-TW.md](imf.zh-TW.md) 中的圖）。
*單一振盪*給出一條繞原點、永遠朝同一方向轉的螺旋。*大而慢的圈上騎著小而快的圈*
會使 $`z(t)`$ 本身向後繞，這時相位導數變為
負：在 $`b=0.9`$ 的雙音例子中，旋轉座標系的圓 $`1+0.9e^{i\Delta t}`$ 並不
包圍原點，而 $`z`$ 的瞬時頻率達到 $`-7.91`$ Hz。通過原點的曲線（如第 5 節
$`b=1`$ 的情形）相位未定義。這些是「訊號不是
一個振盪」的幾何形式。

---

## 9. 習題

1. 證明 $`|z(t)|=|x(t)|`$ 在某點成立若且唯若 $`\mathcal H\{x\}(t)=0`$，並證明對非零的
   $`x\in L^2`$，不等式 $`|z|>|x|`$ 在一個正測度集合上成立。對 $`x=\cos2\pi\,8t`$，哪裡
   $`|z|=|x|`$？對白雜訊，取樣點能多接近等號？
2. 證明 3.2 節的唯一性命題。接著用一個顯式的對
   $`(a,\varphi)`$（$`a\ne1`$）說明 $`x=\cos2\pi t`$ 還有其他精確的振幅／相位表示，
   並計算該對的「頻率」與負頻率能量。
3. 對雙音訊號，推導 $`|z|`$、瞬時頻率公式、其極值，以及頻率的拍週期平均（包括對 $`b<1`$ 或 $`b>1`$ 的依賴）。
   對 $`b=0.25,\,0.5,\,0.9,\,1.1,\,2,\,4`$ 用量測來檢查。
4. 對 $`x(t)=e^{-t}u(t)`$，證明 $`z`$ 不是因果的，推導 $`t<0`$ 時的 $`\mathcal H x(t)`$，並用數值檢查
   $`t=-1`$ 的值。
5. 證明偶數 $`N`$ 的能量恆等式 $`\sum|z|^2=2\sum x^2-(X[0]^2+X[N/2]^2)/N`$。若 DC 與 Nyquist 的權重是 $`2`$ 而不是 $`1`$，
   能量會怎樣？
6. 要用一個 Hamming 窗、奇數長度的 FIR Hilbert transformer 來得到 $`z`$。利用
   7.5 節的表格，找出最小的表列長度 $`L`$，使單位振幅單頻波的振幅誤差在 $`f=0.05`$、$`f=0.02`$ 與 $`f=0.49`$ 每取樣週期數處低於
   $`1\%`$，並說明 $`L`$ 如何隨單頻波與 DC 或 Nyquist 的距離縮放。

---

## 10. 解答

### 習題 1

**取等號。** 由 2.2 節，$`z=x+i\mathcal H x`$，兩部分皆為實數，所以 $`|z|^2-|x|^2=(\mathcal H x)^2\ge0`$。
因此 $`|z(t)|=|x(t)|`$ 恰好在 $`\mathcal H x(t)=0`$ 時成立。若 $`|z|=|x|`$ 對幾乎每個 $`t`$ 成立，則
$`\mathcal H x=0`$ a.e.，故 $`\|x\|_2=\|\mathcal H x\|_2=0`$（Hilbert transform 在 $`L^2`$ 上是
等距算子，因為其 multiplier 除了 $`\omega=0`$ 外模皆為 $`1`$），所以 $`x=0`$。因此
對 $`x\ne0`$，$`\mathcal H x\ne0`$ 在一個正測度集合上成立，那裡 $`|z|>|x|`$。（對週期或取樣訊號，
同樣的論證說明處處相等會迫使 $`x`$ 為常數。）

**量測。** 對 $`x=\cos2\pi\,8t`$，$`\mathcal H x=\sin2\pi\,8t`$ 在 $`x`$ 的極值處為零（每 $`1/16`$ s 一次），那裡
$`|z|=|x|=1`$；其他地方 $`|z|=1>|x|`$。程式印出 $`|z|=1.000000`$ 處處成立，且在
$`t=0.3125`$ s 處 $`\mathcal H x=7.7\times10^{-17}`$，$`|z|-|x|=0`$。對白雜訊（$`N=2048`$），
不等式在所有取樣點成立，$`\min(|z|-|x|)=9.6\times10^{-9}`$，且 $`2048`$ 個取樣點中有 $`60`$ 個與
等號相差在 $`10^{-3}`$ 以內，也就是靠近 $`\mathcal H x`$ 的過零點。

### 習題 2

**唯一性。** 令 $`\mathrm{Re}\,w=x`$ 且 $`\omega<0`$ 時 $`\hat w(\omega)=0`$。由於 $`x=\tfrac12(w+\bar w)`$，
$`\hat x(\omega)=\tfrac12\bigl(\hat w(\omega)+\overline{\hat w(-\omega)}\bigr)`$。$`\omega>0`$ 時 $`-\omega<0`$，所以
$`\hat w(-\omega)=0`$ 而 $`\hat w(\omega)=2\hat x(\omega)`$。$`\omega<0`$ 時 $`\hat w=0`$。對 $`w\in L^2`$，點 $`\omega=0`$ 的
測度為零（對於常數部分，$`x`$ 只固定了 $`\hat w(0)`$ 的實部）。
所以 $`\hat w=2U\hat x=\hat z`$。$`\blacksquare`$ 因此
在所有滿足 $`a\cos\varphi=x`$ 的對 $`(a,\varphi)`$ 中，至多有一個使
$`ae^{i\varphi}`$ 為單邊，並且它給出 $`ae^{i\varphi}=z`$。

**另一個表示。** 取 $`x=\cos2\pi t`$，$`T=10`$ s，$`f_s=100`$ Hz，
$`a=1.5+0.4\cos6\pi t`$（所以 $`a\ge1.1>|x|`$），$`\varphi=\arccos(x/a)`$。則 $`a\cos\varphi=x`$ 恆成立。
S6 印出：

```python
import numpy as np
from hht import analytic_signal
fs = 100.0
t = np.arange(0, 10, 1 / fs)
x = np.cos(2*np.pi*t)
a = 1.5 + 0.4*np.cos(2*np.pi*3*t)
phi = np.arccos(x / a)
u = a*np.exp(1j*phi)
print(np.max(np.abs(u.real - x)))                  # 3.3e-16
f = np.gradient(phi) * fs / (2*np.pi)
print(f.min(), f.max(), f.mean())                  # -1.24 1.24 -0.000
U = np.fft.fft(u); k = np.arange(u.size)
print(np.sum(np.abs(U[k > u.size//2])**2) / np.sum(np.abs(U)**2))   # 0.136
```

這個表示是精確的（$`3.3\times10^{-16}`$），但 $`\varphi`$ 被限制在 $`[0.940,2.712]`$ rad，所以它從不纏繞（平均「頻率」$`0`$，
範圍 $`-1.24`$ 到 $`1.24`$ Hz），且 $`ae^{i\varphi}`$ 的能量有 $`13.6\%`$ 位於負頻率。正負號翻轉
$`(1,-2\pi t)`$ 同樣重現 $`x`$（誤差 $`0`$），其負頻率比例為 $`1.00`$。
標準的對有 $`|z|=1`$ 且比例為 $`3.5\times10^{-32}`$。挑出標準的對的是單邊性要求；
單靠振幅／相位的形式並不能。

### 習題 3

**振幅。** $`|z|^2=|1+be^{i\Delta t}|^2=1+b^2+2b\cos\Delta t`$，所以 $`|z|`$ 的範圍是 $`|1-b|`$ 到 $`1+b`$。

**頻率。** $`\varphi=\omega_1t+\arg(1+be^{i\Delta t})`$，且
$`\dfrac{d}{dt}\arg w=\mathrm{Im}\,\dfrac{\dot w}{w}`$，其中 $`w=1+be^{i\Delta t}`$，$`\dot w=i\Delta be^{i\Delta t}`$：

```math
\dot\varphi=\omega_1+\Delta\,\mathrm{Re}\,\frac{be^{i\Delta t}}{1+be^{i\Delta t}}
=\omega_1+\Delta\,\frac{b^2+b\cos\Delta t}{1+b^2+2b\cos\Delta t},
```

這是把分子與分母同乘以 $`1+be^{-i\Delta t}`$ 得到的。該分式在 $`[-1,1]`$ 上對
$`\cos\Delta t`$ 單調（它對 $`c=\cos\Delta t`$ 的導數的符號與 $`b(1+b^2+2bc)-2b(b^2+bc)\propto b(1-b^2)`$ 相同），所以極值在 $`c=\pm1`$：

```math
c=+1:\ \frac{b(1+b)}{(1+b)^2}=\frac b{1+b},\qquad c=-1:\ \frac{b(b-1)}{(1-b)^2}=-\frac b{1-b}.
```

因此 IF 在兩端取值 $`f_1+\Delta f\,\dfrac b{1+b}`$ 與 $`f_1-\Delta f\,\dfrac b{1-b}`$；
$`b<1`$ 時第二個是最小值且低於 $`f_1`$；$`b>1`$ 時 $`-b/(1-b)=b/(b-1)>1`$，所以第二個是最大值且高於 $`f_2`$。（$`b<1`$ 時
導數符號為正，所以較大值在 $`c=+1`$；$`b>1`$ 時單調性反轉，
較小值在 $`c=+1`$。）

**拍週期平均。** $`b<1`$ 時 $`\dfrac{be^{i\Delta t}}{1+be^{i\Delta t}}`$ 展開為
$`\sum_{n\ge1}(-1)^{n-1}b^ne^{in\Delta t}`$，其在一個拍週期內的平均為 $`0`$，所以平均 IF 是 $`f_1`$。$`b>1`$ 時把它寫成
$`\dfrac1{1+b^{-1}e^{-i\Delta t}}=\sum_{n\ge0}(-b^{-1})^ne^{-in\Delta t}`$，其平均為 $`1`$，所以平均 IF 是 $`f_1+\Delta f=f_2`$。

**量測**（S4；$`f_s=1000`$ Hz，$`T=20`$ s，修剪 1 s；$`f_1=10`$，$`f_2=12`$）：

| $`b`$ | $`\lvert z\rvert`$ 範圍 | IF 最小 | IF 最大 | 預測 IF 範圍 | 平均 IF |
|---|---|---|---|---|---|
| 0.25 | 0.750 .. 1.250 | 9.33 | 10.40 | 9.33 .. 10.40 | 10.000 |
| 0.5 | 0.500 .. 1.500 | 8.00 | 10.67 | 8.00 .. 10.67 | 10.000 |
| 0.9 | 0.100 .. 1.900 | $`-7.91`$ | 10.95 | $`-8.00`$ .. 10.95 | 10.000 |
| 1.1 | 0.100 .. 2.100 | 11.05 | 31.88 | 11.05 .. 32.00 | 12.000 |
| 2.0 | 1.000 .. 3.000 | 11.33 | 14.00 | 11.33 .. 14.00 | 12.000 |
| 4.0 | 3.000 .. 5.000 | 11.60 | 12.67 | 11.60 .. 12.67 | 12.000 |

量測的極值在取樣能解析窄凹陷的範圍內達到公式值，$`b`$ 接近 $`1`$ 時有些差距（$`-7.91`$ 對 $`-8.00`$，
$`f_s=1000`$ Hz 下 $`31.88`$ 對 $`32.00`$）。$`b=0.9`$ 時瞬時頻率是**負的**，而
訊號只含 $`10`$ 與 $`12`$ Hz。

### 習題 4

**不是因果的。** 設 $`x\ne0`$ 為實數且因果。若 $`z=x+i\mathcal H x`$ 也是因果的，則 $`\hat z`$
作為因果函數的轉換，是在 $`\omega`$ 下半平面解析之函數的邊界值，
且因為 $`z`$ 是單邊的，$`\omega<0`$ 時 $`\hat z(\omega)=0`$。在
半平面解析、邊界值在一個區間上為零的函數恆為零，這給出 $`z=0`$，矛盾。
所以 $`\mathcal H x`$ 在某些 $`t<0`$ 處非零。

**該值。** 對 $`t<0`$，被積函數 $`x(s)/(t-s)`$ 無奇異點（$`s>0>t`$），所以

```math
\mathcal H x(t)=\frac1\pi\int_0^\infty\frac{e^{-s}}{t-s}\,ds=-\frac1\pi\int_0^\infty\frac{e^{-s}}{s+\tau}\,ds,\quad\tau=-t>0,
```

代換 $`u=s+\tau`$ 得到 $`-\frac1\pi e^{\tau}\int_\tau^\infty e^{-u}u^{-1}du=-\frac1\pi e^{\tau}E_1(\tau)`$。在 $`t=-1`$：
$`E_1(1)=0.219384`$（程式以數值積分算出），所以 $`-e\cdot0.219384/\pi=-0.18982`$，而 FFT 值為
$`-0.18978`$（S7；視窗 $`|t|<400`$，$`f_s=50`$）；在 $`-2,-4,-8`$ 做同樣比較得到
$`-0.11499/-0.11501`$、$`-0.06567/-0.06568`$ 與 $`-0.03572/-0.03574`$。前回聲只以 $`1/(\pi|t|)`$ 衰減。
$`z`$ 的能量中約有 $`0.25`$ 位於 $`t<0`$（視窗 $`|t|<400`$ 量測為 $`0.2497`$）。

### 習題 5

對偶數 $`N`$ 與實數 $`x`$，Parseval 給出 $`\sum_n|z[n]|^2=\dfrac1N\sum_k|h[k]X[k]|^2`$ 與
$`\sum x^2=\dfrac1N\sum_k|X[k]|^2`$。把 bin 分成 DC、Nyquist、正頻率與負頻率；由對稱性
$`|X[N-k]|=|X[k]|`$：

```math
\sum x^2=\frac1N\Bigl(X[0]^2+X[N/2]^2+2\sum_{k=1}^{N/2-1}|X[k]|^2\Bigr),\qquad
\sum|z|^2=\frac1N\Bigl(X[0]^2+X[N/2]^2+4\sum_{k=1}^{N/2-1}|X[k]|^2\Bigr),
```

所以 $`\sum|z|^2=2\sum x^2-\dfrac{X[0]^2+X[N/2]^2}N`$。$`\blacksquare`$（奇數 $`N`$ 去掉 $`X[N/2]`$。）數值上，$`N=2048`$ 兩邊皆為
$`3927.851131`$，$`N=2047`$ 為 $`4234.652667`$。若 DC 與 Nyquist 的權重是
$`2`$，對應的項會乘以 $`4`$ 而不是 $`1`$，這些 bin 的反 FFT 實部會是 $`2X[0]/N`$ 與
$`2(-1)^nX[N/2]/N`$，而不是 $`X[0]/N`$ 與 $`(-1)^nX[N/2]/N`$，且 $`\mathrm{Re}\,z=x+X[0]/N+(-1)^nX[N/2]/N\ne x`$。
量測（S8）：$`\max|\mathrm{Re}\,z-x|=0.012`$（DC 加倍），$`0.012`$（Nyquist 加倍），
$`0.025`$（兩者），而正確權重為 $`0`$。

### 習題 6

讀 7.5 節的誤差表（誤差低於 $`0.01`$）：

* $`f=0.05`$：$`L=31`$ 給出 $`0.0217`$（太大）；$`L=63`$ 給出 $`0.0011`$。最小：**63**。
* $`f=0.02`$：$`L=63`$ 給出 $`0.0694`$；$`L=127`$ 給出 $`0.0023`$。最小：**127**。
* $`f=0.49`$（距 Nyquist 下方 $`0.01`$）：$`L=127`$ 給出 $`0.0635`$；$`L=255`$ 給出 $`0.0018`$。最小：**255**。

**縮放。** 以 $`\delta`$ 表示單頻波到 DC 與 Nyquist 中較近者的距離，長度
$`63,\,127,\,255`$ 對應 $`L\delta=3.15,\,2.54,\,2.55`$，而失敗的長度
（$`31,\,63,\,127`$）給出 $`1.55,\,1.26,\,1.27`$。所以對這個窗，在所測的情形中需要 $`L\delta\gtrsim2.5`$：
長度依 $`1/\delta`$ 增長，與寬度 $`\propto1/L`$ 的過渡帶相符。從 $`L=127`$ 起，$`f=0.02`$ 處的誤差停在 $`0.0023`$（Hamming 窗的
通帶漣波大小與此相當）。量測的誤差約為 $`|1-A|`$（在 $`L=15`$、$`f=0.02`$：$`1-A=0.6982`$，量測 $`0.6979`$）。

---

## 11. 參考文獻

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). English translation: RAND Corp. T-92 (1958).
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992). doi:10.1109/5.135376; "Part 2: Algorithms and applications," ibid. 540–568.
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995), chapter 2.
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* E. C. Titchmarsh, *Introduction to the Theory of Fourier Integrals* (Oxford: Clarendon Press, 1937; 2nd ed., 1948).
* R. N. Bracewell, *The Fourier Transform and Its Applications*, 3rd ed. (McGraw-Hill, 2000).
* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
