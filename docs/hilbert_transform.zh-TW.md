# Hilbert Transform 與 Analytic Signal

*`hht` 套件的 from-scratch 教材（繁體中文版）。*
*English (primary): [hilbert_transform.md](hilbert_transform.md)*
*下一份：[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)。背景：[why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md)。*

下文每個數字，都由 [`demo_hilbert_if.py`](demo_hilbert_if.py) 使用
`src/hht/hilbert.py` 的程式碼產生：

```powershell
python docs/demo_hilbert_if.py     # 印出數值並產生 docs/figures/*.png
```

**讀完之後您應該能夠：** 精確說出 `hilbert(x)` 算了什麼、為什麼它能把實數訊號變成旋轉的複數、
離散版本在哪裡會丟失資訊（DC、Nyquist、紀錄兩端）、什麼時候結果*不是*您預期的（Bedrosian），
以及 causal 的 real-time 版本與 FFT 版本有何不同。

---

## 1. 它要解決的問題

實數訊號 $`x(t)`$ 在每個時刻只有一個數字。要在那一刻談*振幅*與*相位*，我們需要**兩個**數字：
圓上的一個點。Hilbert transform 補上缺少的第二個座標，也就是 **quadrature**（相差 90°）的搭檔
$`y(t)=\mathcal H[x](t)`$ ，於是

```math
z(t)=x(t)+i\,y(t)=a(t)\,e^{i\theta(t)} .
```

此時 $`a=|z|`$ 是瞬時振幅， $`\theta=\arg z`$ 是瞬時相位， $`\dot\theta`$ 是 instantaneous frequency
（見[下一份教材](instantaneous_frequency.zh-TW.md)）。

如果沒有規則，把 $`x=a\cos\theta`$ 拆開的方式**並不唯一**：有無限多組 $`(a,\theta)`$ 給出同一個 $`x`$ 。
Hilbert transform 就是其中一條特定的規則；本文其餘部分說明這條規則是什麼、代價是什麼。

---

## 2. 定義

```math
\mathcal H[x](t)=\frac1\pi\,\mathrm{P.V.}\!\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau
=\Bigl(x * \tfrac{1}{\pi t}\Bigr)(t).
```

它是與 $`1/(\pi t)`$ 的**卷積**。這個 kernel 在 $`\tau=t`$ 處不可積分（像 $`1/u`$ 一樣發散），
所以積分取 *principal value*：以奇異點為中心取對稱區間再讓區間縮小，使正負無窮互相抵消。

在做任何代數之前，先記下兩個結論：

* Kernel 只以 $`1/t`$ 衰減，所以**每一個**樣本都會影響其他所有樣本。這個轉換是*全域*且
  *non-causal* 的（用到未來）。這是 end effect（第 6 節）與 real-time 困難（第 7 節）的根源。
* 因為是卷積，它是**線性且時不變**的：輸入平移，輸出同樣平移。

---

## 3. 在頻率域：一個 90° 相移器

$`\mathrm{P.V.}\,1/(\pi t)`$ 的 Fourier transform 是 $`-i\,\mathrm{sgn}(\omega)`$ ，所以

```math
\widehat{\mathcal H[x]}(\omega)=-i\,\mathrm{sgn}(\omega)\,\hat x(\omega),
\qquad
-i\,\mathrm{sgn}(\omega)=\begin{cases}-i=e^{-i\pi/2}&\omega>0\\[2pt]+i=e^{+i\pi/2}&\omega<0\end{cases}
```

各處的大小都是 1（只有 $`\omega=0`$ 處為 0），相位對正頻率為 $`-90^\circ`$ ，對負頻率為 $`+90^\circ`$ 。
實數訊號是成對的 $`e^{i\omega t}+e^{-i\omega t}`$ 之和，所以這個轉換把每個正頻率成分旋轉 $`-90^\circ`$ 、
其鏡像旋轉 $`+90^\circ`$ ：

```math
\mathcal H[\cos\omega t]=\sin\omega t,\qquad
\mathcal H[\sin\omega t]=-\cos\omega t .
```

（驗算： $`\cos\omega t=\tfrac12(e^{i\omega t}+e^{-i\omega t})\mapsto \tfrac12(-ie^{i\omega t}+ie^{-i\omega t})=\sin\omega t`$ 。）

**每個頻率都被平移相同的 90°，與頻率高低無關。** 這正是 $`z`$ 好用的原因，而且這*不是*時間延遲
（時間延遲造成的相移會與頻率成正比）。

### 性質（都在 `tests/test_hilbert.py` 或示範腳本中驗證過）

| 性質 | 敘述 | 備註 |
|---|---|---|
| 線性、時不變 | $`\mathcal H[\alpha x+\beta u]=\alpha\mathcal Hx+\beta\mathcal Hu`$ | 卷積 |
| 振幅平坦 | $`\lvert\widehat{\mathcal H}\rvert=1`$ （ $`\omega\ne0`$ ） | $`y`$ 的能量等於 $`x`$ 的能量（扣掉 DC） |
| $`x\perp\mathcal Hx`$ | $`\int x\,\mathcal Hx\,dt=0`$ | quadrature |
| 作用兩次 | $`\mathcal H[\mathcal H[x]]=-x`$ | 僅適用於沒有 DC 的訊號（離散時還要沒有 Nyquist） |
| 消去 DC | $`\mathcal H[\text{const}]=0`$ | $`\omega=0`$ 處的響應為 0 |

Exp H1 確認了這些數字： $`\max|\mathcal H[\cos]-\sin|=5\times10^{-15}`$ ，
$`\mathcal H[\text{const}]=0`$ ， $`\mathcal H[(-1)^n]=0`$ 。對*零平均白雜訊*連續作用兩次，
誤差是 $`4.3\times10^{-2}`$ 而不是 0。原因是離散的雜訊仍含有 Nyquist bin，
而離散轉換同樣會把它刪掉（第 5 節）。只有在同時移除 DC 與 Nyquist 成分之後，
$`\mathcal H^2=-I`$ 才會精確成立。

---

## 4. Analytic signal

```math
z(t)=x(t)+i\,\mathcal H[x](t).
```

它的頻譜可由第 3 節推得。令 $`U`$ 為單位階躍函數，

```math
Z(\omega)=\hat x(\omega)+i\bigl(-i\,\mathrm{sgn}\,\omega\bigr)\hat x(\omega)
=\bigl(1+\mathrm{sgn}\,\omega\bigr)\hat x(\omega)=2\,U(\omega)\,\hat x(\omega).
```

**Analytic signal 就是把原訊號的負頻率刪掉、正頻率加倍。** 對實數訊號而言沒有任何資訊遺失，
因為負的那一半本來就只是正的那一半的複共軛鏡像。

為什麼叫「analytic」？只由 $`\omega>0`$ 的 $`e^{i\omega t}`$ 組成的函數，可以延拓到複數時間 $`t+i\tau`$ ，
每一項變成 $`e^{i\omega t}e^{-\omega\tau}`$ ，在 $`\tau>0`$ 時會*衰減*。所以 $`z`$ 是一個在上半平面解析的函數的邊界值。
這正是把實部 $`x`$ 與虛部 $`\mathcal Hx`$ 綁在一起的原因（它們是一對 Hilbert transform pair，
與物理中的 Kramers–Kronig 關係相同）。

**這如何解決第 1 節的不唯一性。** 在所有滿足 $`a\cos\theta=x`$ 的 $`(a,\theta)`$ 之中，
analytic signal 選出的是使複數訊號 $`ae^{i\theta}`$ **只含正頻率**的那一組。這是一條明確、可計算的規則。
結果在物理上是否合理，則是另一個問題（第 8 節）。

---

## 5. `hht` 中使用的離散轉換

對 $`N`$ 個樣本，FFT 版本把 $`2U(\omega)`$ 的權重乘到 DFT 上：

| DFT bin $`k`$ | 權重 |
|---|---|
| $`0`$ （DC） | 1 |
| $`1,\dots,N/2-1`$ （偶數 $`N`$ ），或 $`1,\dots,(N-1)/2`$ （奇數 $`N`$ ） | 2 |
| $`N/2`$ （Nyquist，僅偶數 $`N`$ ） | 1 |
| 其餘（負頻率） | 0 |

DC 與 Nyquist 的鏡像就是它們自己，所以只保留一次，不加倍。接著
`analytic_signal(x) = ifft(fft(x) * weights)`，`hilbert(x)` 是它的虛部。
這就是 `src/hht/hilbert.py` 的全部實作。

Exp H1 中量測到的後果：

* 對**常數**與 Nyquist 序列 $`(-1)^n`$ ，虛部**恰好為零**。這個轉換看不到 DC 與 Nyquist，
  因為把常數平移 90° 沒有意義。
* **偶數與奇數 $`N`$ 都可用**，但細節不同（奇數 $`N`$ 沒有 Nyquist bin）。
* 成本為 $`O(N\log N)`$ 。
* **取樣間隔必須均勻。** FFT 沒有時間戳記。有間隙的資料（X-ray light curve 的
  good-time-interval 間隙）不能直接餵進去，必須先重新取樣、內插，或切成沒有間隙的片段。

---

## 6. End effect：DFT 假設紀錄會重複

FFT 把這 $`N`$ 個樣本視為**一個無限週期訊號的一個週期**。如果最後一個樣本無法平滑地接到第一個樣本，
週期延拓在那裡就有一個跳變，而跳變的 Hilbert transform 以 $`1/t`$ 衰減。
誤差會洩漏到整段紀錄，但在兩端附近最大。

Exp H2a 使用一個 5.25 Hz 的 tone，取樣 10 秒，也就是 52.5 個週期，所以紀錄從
$`x[N-1]\approx-0.95`$ 繞回 $`x[0]=1`$ （跳變 1.95）。距離任一端指定距離內的最大
$`|\mathcal H[x]-\sin|`$ ：

| 距離端點（樣本數） | 0–10 | 10–25 | 25–50 | 50–100 | 100–250 | 250–500 |
|---|---|---|---|---|---|---|
| 最大誤差 | 1.404 | 0.097 | 0.031 | 0.015 | 0.0067 | 0.0021 |

誤差大致以 $`1/\text{距離}`$ 下降，與 kernel 的預測一致。作為對照，
**整數**個週期時各處誤差都是 $`5\times10^{-15}`$ （沒有繞回的跳變）。

![Edge effect and FIR accuracy](figures/hilbert_edge_and_fir.png)

對策：

1. 兩端各**丟掉**一段（最安全的預設）。由上表得到的經驗法則：幾個週期，或紀錄長度的百分之幾。
2. 轉換前先對紀錄做 **taper** 或**延拓**（鏡射，或用 AR 模型預測），轉換後再裁掉。
3. 若您能控制視窗，就讓它**涵蓋整數個週期**。
4. 對 IMF 而言，請記得 EMD 本身還有*自己的* end effect，兩者會疊加。

---

## 7. 用於 real-time 的 causal 版本

FFT 轉換需要整段紀錄，所以是 **non-causal**。對串流資料，可以用有限脈衝響應（FIR）近似 kernel：

```math
h[n]=\begin{cases}\dfrac{2}{\pi n}& n\ \text{為奇數}\\[4pt] 0&n\ \text{為偶數}\end{cases},
\qquad n=-M,\dots,M,
```

再乘上一個視窗（這裡用 Hamming）。第 $`n`$ 個樣本的輸出需要 $`M`$ 個未來樣本，
所以 **latency 是 $`M=(\text{taps}-1)/2`$ 個樣本**。

Exp H2b：取樣率 100 Hz 的 tone 在紀錄內部的最大誤差，依 tap 數與 tone 頻率（Nyquist = 50 Hz）：

| taps（latency） | 1 Hz | 2 Hz | 5 Hz | 10 Hz | 20 Hz | 35 Hz | 45 Hz | 48 Hz |
|---|---|---|---|---|---|---|---|---|
| 31 (15) | 0.681 | 0.406 | 0.0219 | 0.0011 | 0.0007 | 0.0033 | 0.0219 | 0.406 |
| 101 (50) | 0.156 | 0.0039 | 0.0025 | 0.0016 | 0.0010 | 0.0012 | 0.0025 | 0.0039 |
| 301 (150) | 0.0019 | 0.0023 | 0.0011 | 0.0005 | 0.0003 | 0.0004 | 0.0011 | 0.0023 |

把它讀成一條規則：**FIR 轉換器在頻帶中段可用，在接近 DC 與接近 Nyquist 時失效**，
而可用的頻帶會隨 tap 數增加而變寬。奇數長度的反對稱 FIR 在 DC 與 Nyquist 處的增益*必然*為零，
所以這個失效是結構性的。請依您需要的*最低*頻率選 tap 數，latency 隨之而定。

對 streaming Rust core 的設計含意：要嘛用 overlap-save 的區塊加 FFT（latency 為一個區塊，
每個區塊要處理邊界），要嘛用直接 FIR（固定 latency $`M`$ ）。您要轉換的 IMF 本身必須已接近 causal，
而 EMD 並不是；請參考 EMD 教材中的 sliding-window 討論。

---

## 8. Bedrosian 定理：何時 $`\mathcal H[a\cos\phi]=a\sin\phi`$

我們通常*希望* Hilbert transform 把 $`a(t)\cos\phi(t)`$ 映到 $`a(t)\sin\phi(t)`$ ，
讓 $`z=a\,e^{i\phi}`$ 帶有我們想要的振幅與相位。這**只在某個頻譜條件下成立**（Bedrosian；完整證明與範例見 [bedrosian.zh-TW.md](bedrosian.zh-TW.md)）：
若 $`a(t)`$ 的頻譜位於 $`|\omega|<\omega_0`$ ，且 $`\cos\phi(t)`$ 的頻譜完全位於 $`|\omega|>\omega_0`$ ，
則等式精確成立。換句話說：**包絡必須比載波變化得慢，且頻譜不可重疊。**

Exp H3： $`x=(1+0.5\cos 2\pi Wt)\cos(2\pi\cdot20\,t)`$ 。誤差
$`\max|\mathcal H[x]-a\sin|`$ ：

| 包絡頻率 $`W`$ （Hz） | 2 | 5 | 10 | 15 | 19 | 20 | 22 | 25 | 30 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|
| 誤差 | $`3\!\times\!10^{-13}`$ | $`2\!\times\!10^{-13}`$ | $`2\!\times\!10^{-13}`$ | $`3\!\times\!10^{-13}`$ | $`3\!\times\!10^{-13}`$ | $`3\!\times\!10^{-13}`$ | **0.50** | **0.50** | **0.48** | **0.77** |

![Bedrosian](figures/hilbert_bedrosian.png)

在 $`W=f_0`$ 以內都是精確的，一旦 $`f_0-W`$ 變成負值就立刻失效：下邊帶 $`f_0-W`$ 折進負頻率，
被朝錯誤的方向旋轉。誤差並不小，最大可到訊號本身的量級。

**這對 HHT 的意義。** IMF 的條件是*啟發式*的，目的是讓 Bedrosian 條件近似成立，
沒有任何東西保證它成立。強烈頻率調變的 IMF，其頻譜在零的兩側都有成分；
instantaneous frequency 教材會量測由此產生的誤差底限。

---

## 9. 陷阱檢查表

* $`y`$ 的 DC 會被刪掉。轉換*之前*先扣掉平均值，不要期待 $`\mathcal H^2=-I`$ 成立。
* 不均勻取樣或有間隙：對 FFT 版本是**無效**輸入。
* 紀錄不是整數個週期：有 end effect（第 6 節）。
* 這個轉換不知道雜訊：白雜訊的 Hilbert 搭檔功率相同，所以有雜訊訊號的 analytic phase 在 $`|z|`$ 小的地方很雜亂。
* 不要不假思索地對 unwrap 後的相位微分；各種選擇見下一份教材。
* 從最前與最後幾個週期得出的任何結論都值得懷疑。

## 10. 本專案的 API

```python
from hht import analytic_signal, hilbert, instantaneous_frequency
z = analytic_signal(x)          # complex, 與 x 等長
y = hilbert(x)                  # z 的虛部
r = instantaneous_frequency(x, fs=100.0)   # .frequency, .amplitude, .phase
```

## 11. 練習題

1. 對方波套用 `hilbert`。與理想（已知閉式）轉換相比，誤差最大的位置在哪裡？為什麼？
2. 取 Exp H2a 的 tone，分別用 52 與 52.5 個週期。畫出兩者沿紀錄的 $`|\mathcal H[x]-\sin|`$ 。
3. 建一個 63 tap 的 FIR 轉換器，用 40 個頻率的 tone 量測它的振幅響應。它在哪裡低於 0.99？
4. 用*頻率調變*的載波重做 Exp H3。您能找出類似 Bedrosian 的門檻嗎？
5. 由 $`Z=2U\hat x`$ 證明 $`\int x\,\mathcal Hx\,dt=0`$ 。

## 12. 參考文獻（已對照出版紀錄核對）

以下各條皆已對照出版商、索引或圖書館書目核對；無法確認的細節在條目中註明。

* R. N. Bracewell, *The Fourier Transform and Its Applications*, 3rd ed. (McGraw-Hill, 2000). Edition confirmed; chapter and page not checked. Note that Bracewell's sign convention for the Hilbert transform is the opposite of the one used here.
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308 (an earlier RAND memorandum RM-3439, 1962, covers the same result)
* Y. Xu, D. Yan, "The Bedrosian identity for the Hilbert transform of product functions," *Proc. Am. Math. Soc.* **134**(9) (2006). (volume and issue from the AMS listing; page range not checked)
* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), chapter "Discrete Hilbert Transforms" (chapter numbering differs between editions; check your copy).
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
