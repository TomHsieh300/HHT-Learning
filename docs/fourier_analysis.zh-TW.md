# Fourier 分析：從級數到 Short-Time Transform

[English](fourier_analysis.md)

Fourier transform 是本 repo 中其他所有方法拿來比較的工具，也是 Hilbert–Huang transform 想要改進的對象。這份教材從頭推導它，說明它擅長什麼，並停在它不再適用的地方。下一份教材談
[wavelets](wavelet_analysis.zh-TW.md)，從這裡接續，最後一份在相同的訊號上把三種方法與 HHT 做比較（[比較](fourier_wavelet_hht.zh-TW.md)）。

圖由 [demo_fourier.py](demo_fourier.py) 產生，文中與解答中的數字由 [solutions/fourier_analysis.py](solutions/fourier_analysis.py) 產生。

## 1. 基本想法

把訊號寫成一些行為已知的簡單成分之和，這裡就是正弦波
$`\cos(2\pi f t)`$ 與 $`\sin(2\pi f t)`$。對不隨時間改變的 linear 系統，正弦波是很自然的成分：這樣的系統會把正弦波映成同頻率的正弦波，只是被縮放並產生相位位移，所以用正弦波描述輸入，就同時描述了輸出。
問題在於訊號含有多少各個頻率的成分。

## 2. Fourier series

令 $`x(t)`$ 的週期為 $`T`$，並記 $`\omega_0=2\pi/T`$。要主張的是

```math
x(t)=\frac{a_0}{2}+\sum_{k=1}^{\infty}\Big(a_k\cos k\omega_0 t+b_k\sin k\omega_0 t\Big).
```

**Orthogonality。** 在一個週期內，對整數 $`m,n\ge1`$，

```math
\int_0^T\cos m\omega_0 t\,\cos n\omega_0 t\,dt=\frac T2\,\delta_{mn},\qquad
\int_0^T\sin m\omega_0 t\,\sin n\omega_0 t\,dt=\frac T2\,\delta_{mn},\qquad
\int_0^T\cos m\omega_0 t\,\sin n\omega_0 t\,dt=0.
```

這些可由乘積公式得到，例如
$`\cos m\omega_0 t\cos n\omega_0 t=\tfrac12[\cos(m-n)\omega_0 t+\cos(m+n)\omega_0 t]`$，它在一個週期內的積分除非 $`m=n`$，否則為零。

**係數。** 把級數乘以 $`\cos n\omega_0 t`$ 並在一個週期內積分。由 orthogonality，除了一項之外每一項都消失，留下

```math
a_n=\frac2T\int_0^T x(t)\cos n\omega_0 t\,dt,\qquad
b_n=\frac2T\int_0^T x(t)\sin n\omega_0 t\,dt .
```

**複數形式。** 用 $`\cos\theta=\tfrac12(e^{i\theta}+e^{-i\theta})`$，級數變成
$`x(t)=\sum_{k=-\infty}^{\infty}c_k e^{ik\omega_0 t}`$，其中 $`c_k=\frac1T\int_0^T x(t)e^{-ik\omega_0 t}dt`$，
且 $`k\ge1`$ 時 $`|c_k|=\tfrac12\sqrt{a_k^2+b_k^2}`$。**Parseval 恆等式**說兩種描述下的功率相同：$`\frac1T\int_0^T|x|^2dt=\sum_k|c_k|^2`$。

**範例：方波（square wave）。** 對 $`x(t)=\mathrm{sign}\sin 2\pi t`$（$`T=1`$），積分給出
奇數 $`k`$ 時 $`b_k=\frac{4}{\pi k}`$，其餘為零（習題 1），所以

```math
x(t)=\frac4\pi\Big(\sin\omega_0 t+\tfrac13\sin3\omega_0 t+\tfrac15\sin5\omega_0 t+\cdots\Big).
```

![方波 Fourier series 的部分和](figures/fourier_series.png)

**Gibbs phenomenon。** 在跳變附近，部分和會 overshoot，而且增加項數時 overshoot 並不會變小，只有它佔據的區域變窄。對跳變量為 2 的情形，超出水準 1 的 overshoot 在取到 9 次 harmonic 時為 0.1823，取到 49 次為 0.1791，取到 199 次為 0.1790，取到 999 次為
0.1790。極限是 $`\frac2\pi\mathrm{Si}(\pi)-1=0.1790`$，約為跳變量的 9 %
（習題 2）。尖銳的邊緣需要所有的 harmonics，被截斷的級數無法在沒有 ringing 的情況下表示它。

## 3. Fourier transform

非週期的訊號可以看成 $`T\to\infty`$ 的極限。頻率 $`k/T`$ 的間距
$`\Delta f=1/T`$ 趨近於零，對 $`k`$ 的求和變成積分。
令 $`X(f)=\lim_{T\to\infty}T\,c_k`$，$`f=k/T`$，便得到這一對式子

```math
X(f)=\int_{-\infty}^{\infty}x(t)\,e^{-2\pi i f t}\,dt,\qquad
x(t)=\int_{-\infty}^{\infty}X(f)\,e^{2\pi i f t}\,df .
```

$`|X(f)|`$ 是頻率 $`f`$ 處的振幅密度，$`\arg X(f)`$ 是相位。全文都會用到的性質：

| 性質 | 時間域 | 頻率域 |
|---|---|---|
| linearity | $`ax+by`$ | $`aX+bY`$ |
| 時間位移 | $`x(t-t_0)`$ | $`X(f)\,e^{-2\pi i f t_0}`$（振幅不變） |
| 頻率位移 | $`x(t)\,e^{2\pi i f_0 t}`$ | $`X(f-f_0)`$ |
| 縮放 | $`x(at)`$ | $`\frac1{\|a\|}X(f/a)`$ |
| convolution | $`(x*h)(t)`$ | $`X(f)\,H(f)`$ |
| 乘積 | $`x(t)\,w(t)`$ | $`(X*W)(f)`$ |
| Parseval | $`\int\|x\|^2dt`$ | $`\int\|X\|^2df`$ |

有三對值得記住：tone $`\cos 2\pi f_0 t`$ 變成 $`\pm f_0`$ 處的兩根 spike；寬度為 $`T`$ 的
矩形變成 $`T\mathrm{sinc}(fT)`$（sinc 定義為
$`\sin\pi u/\pi u`$）；Gaussian 變成 Gaussian，在一個域中窄、在另一個域中就寬。

**Linearity 是要牢記的性質。** 和的轉換等於各轉換之和，是精確成立的（在
[比較](fourier_wavelet_hht.zh-TW.md)中，兩個 tone 在浮點數下誤差為 $`3\times10^{-13}`$）。HHT 沒有這個性質。

## 4. 取樣與離散轉換

以每 $`1/f_s`$ 秒取樣、共 $`N`$ 個樣本的紀錄，長度為 $`T=N/f_s`$。它的 discrete Fourier
transform 是

```math
X_k=\sum_{n=0}^{N-1}x_n\,e^{-2\pi i kn/N},\qquad k=0,\dots,N-1,
```

即這段有限紀錄的 discrete-time Fourier transform 在 $`f_k=kf_s/N=k/T`$ 處的取樣。
只有當訊號在時間上限於這段紀錄、且近似頻寬限制在 $`|f|<f_s/2`$ 時，它才近似於
$`f_s\,X(f_k)`$（$`X`$ 為連續 Fourier transform）。所以 bin 的間距是 $`1/T`$，
也就是紀錄長度的倒數，任何方法的選擇都不能改變它。振幅為 $`A`$ 的實數 tone
落在某個 bin 上時，呈現為 $`|X_k|=AN/2`$，因此振幅頻譜以 $`2|X_k|/N`$ 作圖。Fast
Fourier transform（Cooley 與 Tukey，1965）以 $`O(N\log N)`$ 次運算算出全部 $`N`$ 個值，
而不是 $`O(N^2)`$。

**Aliasing。** 對整數 $`m`$，$`e^{2\pi i (f+mf_s)n/f_s}=e^{2\pi i fn/f_s}`$：在取樣時刻，
相差取樣頻率整數倍的頻率無法區分。頻率為 $`f`$ 的 tone 因此出現在它到最近的 $`f_s`$ 整數倍的距離處，折疊進
$`[0,f_s/2]`$。以 10 Hz 取樣的 9 Hz tone 出現在 1 Hz，它的樣本與 1 Hz tone 的樣本相差
$`8\times10^{-14}`$，只是捨入誤差（習題 5）。只有低於 Nyquist
頻率 $`f_s/2`$ 的頻率才能被表示，如果訊號含有更高的頻率，取樣前必須先做 low-pass filter。

## 5. Leakage 與 window

有限長度的紀錄是無限長訊號乘上一個矩形，所以由乘積規則，它的頻譜是真實頻譜與矩形的轉換（一個 sinc）的 convolution。如果 tone 的頻率恰好落在某個 bin 上，sinc 就在它的零點被取樣，所有 sidelobes 都消失。
如果落在兩個 bin 之間，就不會消失，能量會**洩漏（leak）**到相鄰的 bin，並損失一部分峰值。

![tone 在 bin 上與在兩個 bin 之間，使用 rectangular 與 Hann window 的頻譜](figures/fourier_leakage.png)

**Window** $`w(t)`$ 在兩端平滑地降到零，能減少 leakage，代價是 main lobe 變寬。對 100 Hz 取樣、4 s 資料中的單位 tone（不做 zero padding）：

| window | 峰值，tone 在 bin 上 | 峰值，tone 在兩個 bin 之間 | 30 Hz 處的位準，tone 在兩個 bin 之間 |
|---|---|---|---|
| rectangular | 1.0000 | 0.6440 | −40.2 dB |
| Hann | 1.0000 | 0.8495 | −130.1 dB |

bin 之間的損失（scalloping loss）從 36 % 降到 15 %，遠處的 leakage 從峰值的 1 % 降到 $`3\times10^{-7}`$。
window 的選擇是在 main lobe 的寬度與 sidelobes 的高度之間取折衷（Harris，1978）。

## 6. 解析度（Resolution）

距離小於約 bin 間距 $`1/T`$ 的兩個 tone 無法被看成兩個。這是紀錄長度的性質，不是演算法的性質：**zero padding** 是在同樣的資訊之間做內插，
得到看起來較平滑的曲線，卻沒有把任何東西分開。

![相距 0.4 Hz 的兩個 tone，資料長度 1 s、2 s 與 8 s](figures/fourier_resolution.png)

取兩個等振幅的 tone，頻率為 5.0 與 5.4 Hz（$`1/\Delta f=2.5`$ s）。頻譜是否顯示兩個峰
（zero padding 16 倍）取決於 window 與紀錄長度：

| 紀錄長度 | 1 s | 1.5 s | 1.75 s | 2 s | 2.5 s | 4 s |
|---|---|---|---|---|---|---|
| rectangular | 一個峰 | 一個峰 | 兩個峰 | 兩個峰 | 兩個峰 | 兩個峰 |
| Hann | 一個峰 | 一個峰 | 一個峰 | 兩個峰 | 兩個峰 | 兩個峰 |

所以 1/T 是經驗法則，不是明確的界線：這裡兩個峰首次出現的紀錄長度，介於 0.6/Δf 與 0.7/Δf 之間（rectangular）或介於 0.7/Δf 與 0.8/Δf 之間（Hann）。兩個 tone 的相對相位也有影響：資料長 1.5 s、第二個
tone 的相位為 0、$`\pi/2`$ 與 $`\pi`$ 時，rectangular window 頻譜分別有 1、2 與 3 個 local maxima
（習題 4）。關於解析度的陳述必須說明如何偵測「分離」。

## 7. Fourier 沒有說的事

$`X(f)`$ 是整筆紀錄的性質。它說明有哪些頻率存在，卻沒說它們何時存在。把
脈衝在時間上移動，只有 $`X`$ 的相位改變；把 chirp 反向，$`|X|`$ 不變
（最大差異為 $`8\times10^{-17}`$，見 [non-linear 與 non-stationary
教材](nonlinear_nonstationary.zh-TW.md)）。對 stationary 訊號這不算損失。對頻率會改變的訊號，資訊在 $`X`$ 的相位裡，很難讀出。

## 8. Uncertainty principle

一個函數能同時在時間與頻率上被定位到什麼程度？令 $`g`$ 為實數，且
$`\int g^2dt=1`$，並定義展寬 $`\sigma_t^2=\int t^2g^2dt`$（以 0 為中心）與
$`\sigma_\omega^2=\int\omega^2|G(\omega)|^2\frac{d\omega}{2\pi}=\int g'(t)^2dt`$（Parseval，因為
$`g'`$ 的轉換是 $`i\omega G`$）。由 Cauchy–Schwarz 不等式，

```math
\sigma_t^2\,\sigma_\omega^2=\int(tg)^2dt\int(g')^2dt\ \ge\ \Big(\int t\,g\,g'\,dt\Big)^2 .
```

分部積分，$`\int t\,g\,g'dt=\tfrac12\int t\,(g^2)'dt=-\tfrac12\int g^2dt=-\tfrac12`$（對會衰減的函數，邊界項消失），所以

```math
\sigma_t\,\sigma_\omega\ \ge\ \tfrac12 ,
```

等號只在 Gaussian 時成立。數值上，Gaussian 的乘積為 0.5000，Hann window 為 0.5131（習題 6）。訊號不可能同時短又窄頻：這就是下一節要做折衷的原因，它也限制了每一種 linear time-frequency 方法
（Gabor，1946）。

## 9. Short-time Fourier transform

要看出頻率隨時間的變化，就用以時間 $`\tau`$ 為中心的 window $`w`$ 把紀錄切成短片段，並分別轉換：

```math
S(\tau,f)=\int x(t)\,w(t-\tau)\,e^{-2\pi i f t}\,dt,
```

並畫出 $`|S|^2`$，即 **spectrogram**。window 長度 $`L`$ 決定時間上的一個解析度（約 $`L`$）與頻率上的一個解析度（約 $`1/L`$），在整個平面上處處相同。圖中是一個
chirp 後面接著 10 s 處的短 burst，使用三種 window。

![chirp 加 burst 的 spectrogram，window 為 0.25 s、1 s 與 4 s](figures/fourier_stft_tradeoff.png)

* **0.25 s：** burst 在時間上很銳利，但 chirp 被模糊到好幾 Hz 的範圍。
* **4 s：** chirp 在頻率上是一條細線，但 burst 被抹開約 4 s。
* **1 s：** 兩者都不好。

一個 window 必須服務整個平面，而 uncertainty principle 禁止一個 window 在兩方面都好。頻率移動得比 window 能跟上的速度更快時，不會被追蹤到；重複得比 window 更快的模式，例如失真波形在一個週期內的頻率變化，會被平均掉。Wavelet transform 讓 window 依頻率而定，解除了第一項限制。

## 10. 習題

1. 以數值計算單位方波的 Fourier 係數 $`b_k`$，並與
   $`4/(\pi k)`$ 比較。
2. 求第 2 節級數的部分和在水準 1 之上的最大值，harmonics 取到
   9、49、199 與 999。與 $`\frac2\pi\mathrm{Si}(\pi)-1`$ 比較。
3. 對以 100 Hz 取樣 4 s 的單位 tone，在 tone 落在 bin 上（5 Hz）與偏離半個 bin（5.125 Hz）時，求使用
   rectangular 與 Hann window 的振幅頻譜峰值。
   tone 在兩個 bin 之間時，30 Hz 處的位準是多少？
4. 對 5.0 與 5.4 Hz 的兩個等振幅 tone，求使用 rectangular 與 Hann window 時，能得到兩個頻譜峰的最短紀錄。證明 1.5 s 時答案取決於相對
   相位。
5. 9、4、13 與 60 Hz 的 tone 分別以 10、10、10 與 100 Hz 取樣時，出現什麼頻率？
   比較 9 Hz 與 1 Hz tone 在 10 Hz 取樣下的樣本。
6. 計算 Gaussian 與 Hann window 的 $`\sigma_t\sigma_\omega`$，並與 1/2 比較。

## 11. 解答

數字來自 [solutions/fourier_analysis.py](solutions/fourier_analysis.py)。

**習題 1。** 對 $`k=1,2,3,5,7`$，在一個週期內積分 $`x(t)\sin 2\pi kt`$ 得到 1.273240、0、0.424413、0.254648
與 0.181891，奇數 $`k`$ 時等於 $`4/(\pi k)`$，偶數 $`k`$ 時為 0。推導：位移半個週期會使 $`\sin2\pi kt`$ 乘上 $`(-1)^k`$，所以奇數 $`k`$ 時兩個半週期
貢獻相同，$`b_k=2\int_0^1\mathrm{sign}(\sin2\pi t)\sin2\pi kt\,dt=4\int_0^{1/2}\sin2\pi kt\,dt=\frac{2(1-\cos\pi k)}{\pi k}=\frac4{\pi k}`$；
偶數 $`k`$ 時兩者抵消。

**習題 2。** 0.18233、0.17911、0.17899 與 0.17898；極限為 0.178980。部分和的第一個最大值與跳變點的距離為 $`1/K`$ 的量級，它的值
趨近於 $`\frac2\pi\mathrm{Si}(\pi)`$，其中 $`\mathrm{Si}(\pi)=\int_0^\pi\sin u/u\,du=1.8519`$（script
以數值積分求得）。

**習題 3。** 峰值：rectangular 為 1.0000 與 0.6440，Hann 為 1.0000 與 0.8495。tone 在兩個 bin 之間時 30 Hz 處的位準：rectangular 為 −40.2 dB，Hann 為 −130.1 dB。

**習題 4。** 兩個 tone 相距 0.4 Hz。Rectangular：從 1.75 s 起有兩個峰。Hann：從 2 s 起。
在 1.5 s 使用 rectangular window 時，第二個 tone 的相位 0、$`\pi/2`$、$`\pi`$ 分別給出 1、2 與 3
個 local maxima。

**習題 5。** 10 Hz 取樣的 9 Hz 出現在 1 Hz；10 Hz 取樣的 4 Hz 仍是 4 Hz；10 Hz 取樣的 13 Hz 出現
在 3 Hz；100 Hz 取樣的 60 Hz 出現在 40 Hz。9 Hz 與 1 Hz tone 的樣本相差
$`8\times10^{-14}`$，是捨入誤差。

**習題 6。** Gaussian 為 0.5000，Hann window 為 0.5131；兩者都至少是 1/2。

## 12. 參考文獻

* J. W. Cooley, J. W. Tukey, "An algorithm for the machine calculation of complex Fourier series," *Math. Comp.* **19**, 297–301 (1965). doi:10.1090/S0025-5718-1965-0178586-1
* F. J. Harris, "On the use of windows for harmonic analysis with the discrete Fourier transform," *Proc. IEEE* **66**(1), 51–83 (1978). doi:10.1109/PROC.1978.10837
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. IEE* **93** (Part III), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
