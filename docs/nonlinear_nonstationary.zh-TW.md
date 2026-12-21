# Non-linear 與 Non-stationary 訊號：名詞的意思，以及 HHT 為什麼在意它們

[English](nonlinear_nonstationary.md)

幾乎每一篇 Hilbert–Huang transform 的論文，第一句都有「non-linear and non-stationary」，Huang 等人（1998）的標題也同時有這兩個詞。這份教材說明它們的意思，各給一個實際例子，並解釋最容易搞錯的一點：

> **EMD 並不要求訊號是 non-linear 或 non-stationary。** 它對任何訊號都能執行。這兩個詞描述的是：平常用的工具 Fourier transform 會給出誤導性圖像、而 HHT 能給出較好圖像的那類訊號。

本文所有圖由 [demo_nonlinear_nonstationary.py](demo_nonlinear_nonstationary.py) 產生，習題的數字由 [solutions/nonlinear_nonstationary.py](solutions/nonlinear_nonstationary.py) 產生。

## 1. 四個訊號，每個方格一個

四個都是 20 秒長、取樣 100 Hz。

| | stationary | non-stationary |
|---|---|---|
| **linear** | **A**：$`\cos 2\pi t + 0.6\cos 2\pi(3.5)t`$ | **B**：$`(1+0.05t)\cos 2\pi(t+0.1t^2)`$，頻率 $`1+0.2t`$ Hz |
| **non-linear** | **C**：$`\cos(\theta+0.5\sin\theta)`$，$`\theta=2\pi t`$ | **D**：同樣的扭曲，$`\theta=2\pi(t+0.05t^2)`$，載波 $`1+0.1t`$ Hz |

![四個訊號與它們的 Fourier 振幅](figures/nlns_quadrants.png)

把每筆紀錄切成四個 5 秒視窗，各視窗的 root-mean-square 值與主頻如下：

| 訊號 | 視窗 1 | 視窗 2 | 視窗 3 | 視窗 4 |
|---|---|---|---|---|
| A | 0.83, 1.00 Hz | 0.82, 1.00 Hz | 0.83, 1.00 Hz | 0.82, 1.00 Hz |
| B | 0.80, 1.50 Hz | 0.97, 2.50 Hz | 1.15, 3.50 Hz | 1.33, 4.50 Hz |
| C | 0.75, 1.00 Hz | 0.75, 1.00 Hz | 0.75, 1.00 Hz | 0.75, 1.00 Hz |
| D | 0.74, 1.25 Hz | 0.75, 1.75 Hz | 0.74, 2.25 Hz | 0.75, 2.75 Hz |

A 與 C 的每個視窗看起來都一樣；B 與 D 的頻率（B 還有振幅）每個視窗都在移動。（A 的主頻在每個視窗都是較強的 1 Hz 成分。）

接下來兩節說明其中哪些稱為 stationary、哪些稱為 non-linear，以及為什麼。

## 2. Stationary 與 non-stationary

訊號是 **stationary**，表示它的統計或頻譜內容不隨時間改變。對本 repo 用的確定性訊號，實際的意思是：把紀錄切成連續的視窗，每個視窗的振幅與頻率成分都一樣。在上表中，A 是 stationary（振幅與頻率都固定的正弦波之和），C 也是（同一個週期不斷重複）。**Non-stationary** 則是振幅、頻率或兩者隨時間改變：chirp、衰減振盪、突發（burst）、漂移的心跳。

（對隨機訊號，正式定義是聯合分布與時間原點無關；weak stationarity 只要求平均值與 autocovariance 與時間原點無關。）

## 3. Linear 與 non-linear

「linear」這個詞被用在兩件不同的事上，混淆是最常見的錯誤來源。

* **系統**是 linear，表示對輸入之和的回應等於各回應之和（superposition）。**Non-linear 系統**會破壞這點，例如大幅擺動的單擺、淺水中的波。
* **訊號**在 HHT 文獻裡被稱為「non-linear」，指它是 non-linear 過程的輸出並帶有其痕跡：**波形被扭曲**，一個週期不是正弦波。第 1 節的訊號 C 就是這一類；其他例子有水波尖銳的波峰與平坦的波谷、鋸齒波、relaxation oscillation。

這個痕跡在 Fourier transform 中看得到：扭曲但週期的波，在基頻 $`f_0`$ 之外，還在 $`2f_0, 3f_0, \dots`$ 有能量。這些 **harmonics** 不是獨立的波，而是用正弦波去描述非正弦形狀所付出的代價。

對 non-linear 的那一對，量一下 harmonics。C 在 $`2f_0, 3f_0, 4f_0`$ 的 Fourier 振幅相對於 $`f_0=1`$ Hz 處，分別是 0.247、0.032 與 0.003。它們不是多出來的波：精確的展開式

```math
\cos(\theta+\varepsilon\sin\theta)=\sum_{n=-\infty}^{\infty}J_n(\varepsilon)\cos\big((n+1)\theta\big)
```

（$`J_n`$ 為 Bessel 函數）給出 $`k f_0`$ 處的振幅為 $`J_{k-1}(\varepsilon)+(-1)^{k+1}J_{k+1}(\varepsilon)`$，$`\varepsilon=0.5`$ 時由它算出的前四個比值，到所示位數與 0.247、0.032、0.003 相同（習題 3）。

## 4. 為什麼 Fourier transform 在這裡會誤導

Fourier transform 把訊號描述成振幅與頻率都是**常數**的正弦波之和。於是出現兩個問題。

**Non-stationary：時間資訊不見了。** B 的 Fourier 振幅，和把 B 倒著播放的振幅完全一樣，儘管一個 chirp 從 1 Hz 升到 5 Hz，另一個從 5 Hz 降到 1 Hz。差別藏在相位裡，沒有人去讀它（習題 2，以及下圖第三格）。

![B、時間反轉的 B 與它們的 Fourier 振幅](figures/nlns_time_reversal.png)

**Non-linear：harmonics 不是各自獨立的振盪。** C 是一個振盪，它的頻率在**每個週期內部**就在變（波峰附近快、波谷附近慢）。Fourier 只能把它表示成基頻加上 harmonics。harmonics 是這個波形精確的 Fourier 內容，不是誤差，但它們看起來像是不存在的其他振盪。產生 C 的相位 $`\varphi=\theta+\varepsilon\sin\theta`$ 的頻率是

```math
f(t)=\frac{1}{2\pi}\frac{d\varphi}{dt}=\frac{\dot\theta}{2\pi}\,(1+\varepsilon\cos\theta),
```

在 $`\dot\theta=2\pi`$ rad/s 時，這個頻率在 $`(1-\varepsilon)`$ 與 $`(1+\varepsilon)`$ Hz 之間移動，此處是 0.5 到 1.5 Hz，而且是**在每個週期之內**。Huang 稱它為 **intrawave frequency modulation**。Hilbert instantaneous frequency 並不會精確回傳這個公式：$`e^{i\varphi}`$ 在負頻率（$`n\le-2`$）有譜線 $`J_n(\varepsilon)`$，所以 quadrature 有約 $`2J_2(\varepsilon)\approx\varepsilon^2/4`$ 的誤差，在 $`\varepsilon=0.5`$ 時約為振幅的 6 %（[Bedrosian 範例 4](bedrosian.zh-TW.md)；由此產生的頻率誤差在第 5 節量測）。一個每一瞬間都在改變的頻率，不可能是固定頻率的基底函數；它需要的是 instantaneous frequency。

## 5. Hilbert transform 在 non-linear、non-stationary 的訊號上會失效嗎？

單憑這兩點並不會，這值得量一下。直接對 B、C、D 的原始紀錄做 Hilbert transform（不做 EMD），instantaneous frequency 與精確值的 root-mean-square 誤差是 0.000、0.046 與 0.092 Hz，也沒有負值。這與 EMD 給出的數字相同（第 6 節），因為 B、C、D 本身就是單一振盪，也就是 IMF。chirp 與扭曲的波，正是 Hilbert transform 能處理而 Fourier transform 不能處理的。

真正讓 Hilbert transform 出錯的是：紀錄**同時有多個振盪，或不是繞著零振盪**。真實的 non-linear、non-stationary 資料幾乎都是這樣：要看的振盪疊在趨勢上、旁邊有更慢或更快的振盪，或兩者都有。用上面的例子造出三筆紀錄：

| 紀錄 | 加了什麼 | 原始 Hilbert：頻率範圍 | 原始 Hilbert：rms 誤差 | EMD 之後（IMF 1）：rms 誤差 |
|---|---|---|---|---|
| E | D 加上振幅 0.8、0.3 Hz 的慢振盪 | 0.6 到 14.4 Hz | 1.589 Hz | 0.092 Hz |
| F | D 疊在 1.5 的 offset 上 | −2.8 到 1.5 Hz（41.5 % 為負） | 2.081 Hz | 0.092 Hz |
| G | C 疊在整段紀錄上升 1 的趨勢上 | 0.7 到 2.2 Hz | 0.445 Hz | 0.046 Hz |

![E、F、G 的原始 Hilbert transform 與 EMD 後再 Hilbert 的比較](figures/nlns_hilbert_breaks.png)

（內部區段中，C 的精確頻率範圍是 0.5 到 1.5 Hz，D 是 0.76 到 3.73 Hz。）原因在 IMF 定義背後的條件（[IMF](imf.zh-TW.md)、[Bedrosian](bedrosian.zh-TW.md)）：

* **兩個振盪（E）。** analytic signal 的相位屬於總和，不屬於任何一部分。總和的頻率在兩者之間跳動、擺盪（這裡最高到 14.4 Hz，遠離兩者）。
* **Offset（F）。** analytic signal $`z`$ 在複數平面上畫出一條曲線。當 offset 大於振幅時，曲線不繞過原點，所以相位來回擺盪而不是穩定前進；頻率有 41.5 % 的時間是負的。
* **趨勢（G）。** 緩慢的漂移持續扭曲相位，誤差較小但確實存在，0.445 Hz，去除趨勢之後是 0.046 Hz。

所以誠實的說法是：Hilbert transform 需要**一次只有一個振盪、並以零為中心**的紀錄。Non-linear 與 non-stationary 的訊號並沒有被排除；只是真實的訊號很少以這種形式出現。這就是 EMD 的工作。

## 6. 與 Hilbert transform 的關係

這才是這兩個詞出現的真正原因（再加上第 5 節，就是為什麼不直接對原始紀錄做 Hilbert transform）。在 HHT 裡，頻率是從 analytic signal $`z=x+i\mathcal H[x]`$（[analytic signal](analytic_signal.zh-TW.md)）*定義*成它的相位的導數（[instantaneous frequency](instantaneous_frequency.zh-TW.md)）：

```math
\omega(t)=\frac{d}{dt}\arg z(t),\qquad f(t)=\frac{\omega(t)}{2\pi}.
```

（$`\omega`$ 的單位是每單位時間的弧度，$`f`$ 是每單位時間的週期數，時間以秒計時就是 Hz。）

這個定義不要求 $`\omega`$ 是常數。它可以一瞬間一瞬間地變（non-stationary），也可以在一個週期內變（non-linear）。代價是它只對**一次只有一個**振盪的訊號有意義；Bedrosian 與 Nuttall 定理（[Bedrosian](bedrosian.zh-TW.md)、[Nuttall](nuttall.zh-TW.md)）以及 IMF 條件（[IMF](imf.zh-TW.md)）就是這個條件的精確陳述。像 A 這種由兩個振盪相加的訊號不滿足它們。對 A 的原始紀錄直接做 Hilbert transform，得到的 instantaneous frequency 從 −2.6 到 1.94 Hz，內部樣本有 17.5 % 是負的（習題 4）。這就是 **EMD 的用途**：把紀錄分成各自只有一個振盪的成分，再對每一個做 Hilbert transform。

所以整條鏈是

```mermaid
flowchart LR
    A["含多個振盪、<br/>振幅/頻率改變、<br/>波形扭曲的訊號"] --> B["EMD：分成 IMF"]
    B --> C["對每個 IMF 做 Hilbert transform<br/>（analytic signal）"]
    C --> D["instantaneous frequency 與振幅<br/>隨時間的函數"]
    D --> E["Hilbert spectrum"]
```

而「non-linear and non-stationary」指的是最後一步能顯示出 Fourier transform 顯示不出的東西的那類訊號：會移動的頻率。

![A–D 各 IMF 的 instantaneous frequency](figures/nlns_emd_frequency.png)

每個方格顯示的是（內部 = 去掉兩端各 5 秒的紀錄）：

* **A**：IMF 1 維持在 3.50 Hz，IMF 2 維持在 1.00 Hz，EMD 還原了兩個正弦波。這是正確的，但相對 Fourier 沒有任何好處，Fourier 本來就顯示兩條線。（多出的 IMF 只含不到 0.01 % 的能量，來自紀錄的兩端。）
* **B**：IMF 1 跟著上升的直線 $`1+0.2t`$，root-mean-square 誤差 0.003 Hz。
* **C**：只有一個 IMF；它的頻率在 0.57 與 1.55 Hz 之間振盪，精確值是 0.50 到 1.50 Hz，root-mean-square 誤差 0.046 Hz。「harmonics」不見了：它是一個波。
* **D**：IMF 1 含 100 % 的能量，在漂移之上有同樣的 intrawave 振盪，與精確的 $`(1+0.1t)(1+0.5\cos\theta)`$ Hz 相比，root-mean-square 誤差 0.092 Hz。

## 7. 所以 EMD 只能用在 non-linear、non-stationary 的訊號上嗎？

不是，而上面的方格也說明了為什麼容易這樣想。

* **它對任何訊號都能執行。** A 與 C 是 stationary，EMD 兩個都能分解。
* **對 linear、stationary 的訊號它並不比 Fourier 好**，甚至可能更差：頻率很接近的兩個正弦波分不開（[EMD in practice](emd_algorithms.zh-TW.md)），紀錄的兩端還會產生小的假 IMF。如果訊號真的是 stationary 的正弦波之和，請用 Fourier transform。
* **扭曲有極限。** $`\varepsilon<1`$ 時 C 的相位是遞增的，C 是合法的 IMF。$`\varepsilon=1.2`$ 時精確頻率變成負的（相位倒退），C 不再滿足 IMF 的定義，EMD 回傳 5 個 IMF，其中第一個並不跟隨真實頻率（習題 5）。估計的誤差也在 $`\varepsilon`$ 接近 1 時變大（習題 5；對照 [Nuttall 定理](nuttall.zh-TW.md)）。
* **Non-stationary 不等於雜訊。** B 與 D 是確定性的。EMD 談的是振盪的形狀，不是隨機性。

## 8. 文獻怎麼說：要求與限制

以下的說法取自論文本身；引號內是原文，並標出出處的章節。

**1. HHT 是為什麼而建的。** Huang 自己的導論說，「傳統的資料分析方法全都基於 linear 與 stationary 的假設」（"traditional data-analysis methods are all based on linear and stationary assumptions"），wavelet 與 Wigner–Ville distribution 是為「linear but nonstationary」的資料設計的，non-linear 時間序列方法則是為「nonlinear but stationary and deterministic systems」設計的。他說大多數真實資料兩者兼具。他列出 HHT 的優點是 adaptive basis，以及頻率是「由微分而非卷積」（"by differentiation rather than convolution"）得到，因此「不需要為了表示 non-linear 的波形變形而使用假的 harmonics」（Huang 2005，第 1.1、1.2.2 節）。第 4 節的 intrawave frequency modulation 在那裡被稱為「non-linear 系統的標誌」（"the hallmark of nonlinear systems"），而 harmonics「可能有數學意義，但沒有物理意義」。這是動機的陳述，不是對輸入的限制。

**2. 對訊號的要求。** 這些是對 Hilbert 這一步的要求，不是對 EMD 的。

* 每個 IMF 必須 extrema 與 zero crossings 的數目相等（或差一個），且局部平均為零（Huang 2005，第 1.2.1 節；[IMF](imf.zh-TW.md)）。同一份文字說「得到 IMF 只滿足必要條件」（"obtaining IMFs satisfies only the necessary condition"），並把 Bedrosian 與 Nuttall 定理加為進一步的限制（第 1.3.1 節）。
* Huang 等人（2009）：資料「不只要是 monocomponent，還要是 narrow band」，而 IMF「並不會自動滿足這個要求」。不滿足時，Hilbert transform「會給出沒有物理意義的」頻率，而且在振幅局部很小處更嚴重。這兩個定理「有穩固的理論基礎，必須被滿足」，這就是他們提出 normalisation 方案的原因（[Bedrosian](bedrosian.zh-TW.md)、[Nuttall](nuttall.zh-TW.md)）。
* 同一篇論文說 zero-crossing（extrema 間隔）方法「無法解析 intrawave frequency modulation 的細微之處」（"cannot resolve the subtlety of intrawave frequency modulation"）；Hilbert transform 是設計來解析它的工具，但要在上述條件之下。

第 5、6 節就是在資料上看到的這些要求：一次只有一個振盪，並以零為中心。

**3. 方法的限制。**

* **它是經驗性的。**「再強大，這個方法完全是經驗性的」（"the method is entirely empirical"），而且「徹底測試與驗證過，但只是經驗上」（"tested and validated exhaustively, but only empirically"）；Huang 比較 Fourier、wavelet 與 HHT 的表中，把後者的理論基礎列為「empirical」（Huang 2005，第 1.1、1.2.2 節與第 1.4 節的未解問題清單）。他列出的未解問題有：adaptive 分析的一般理論、non-linear 系統辨識、**end effects**（作為 non-stationary 過程的預測問題）、包絡線所用的 **spline**、分解的**唯一性**與 mode mixing，以及 Hilbert transform 與真正 quadrature 的吻合度。
* **解析度。** Rilling 與 Flandrin（2008）研究兩個音調之和。他們發現有兩個行為截然不同的區域，取決於兩音調的振幅比大於或小於 1，而且存在一個臨界頻率比，超過它就無法分開兩個成分，無論振幅比為何。當其中一個音調的振幅很小時，EMD 的行為「非常接近線性濾波器」（"very close to that of a linear filter"）。所以對兩個 stationary 音調這麼簡單的訊號，EMD 分不開 Fourier 很容易分開的東西。他們也說明 non-linear 模型同樣存在這兩個區域。（截止值的數字印在他們的論文裡，此處不重抄。）
* **End effects** 與**停止準則**的選擇會改變 IMF，所以本 repo 對兩者都提供了選項（[EMD in practice](emd_algorithms.zh-TW.md)）。

以下是兩音調的結果，用本 repo 的 EMD（等振幅，一個音調 1 Hz，另一個 $`r`$ Hz，100 Hz 取樣 60 秒，取內部；[solutions/nonlinear_nonstationary.py](solutions/nonlinear_nonstationary.py)）：

| $`r`$ | IMF 數 | IMF 1、IMF 2 的能量 | IMF 1 頻率：平均、標準差 |
|---|---|---|---|
| 0.35 | 5 | 50.5 %、49.5 % | 1.000、0.007 Hz（兩個音調被還原） |
| 0.6 | 6 | 97.9 %、1.3 % | 1.000、0.296 Hz（沒有分開） |
| 0.8 | 6 | 99.8 %、0.2 % | 1.000、0.236 Hz（一個帶 beat 的 IMF） |
| 0.9 | 6 | 99.95 %、0.03 % | 1.000、0.178 Hz（一個帶 beat 的 IMF） |

頻率接近的音調會回傳成一個振幅 beat 的 IMF，Hilbert transform 隨後把它報告成圍繞較強音調擺動的頻率。這和 Rilling 與 Flandrin 是同一個限制，只是在 stationary、linear 的訊號上看到。

**小結。** EMD 只要求訊號有足夠的振盪（extrema）來建立包絡線。HHT 則要求每個 IMF 是單一的 narrow-band 振盪，Hilbert transform 才會給出有意義的頻率。Non-linear 與 non-stationary 是它設計時針對的情況；它們既不是必要條件，也不是充分條件。

## 9. 習題

1. 對 A–D 各自把紀錄切成四個等長視窗，報告每個視窗的 root-mean-square 值與主頻。哪些是 stationary？
2. 證明 B 與時間反轉的 B 有相同的 Fourier 振幅，並說明 IMF 1 的 instantaneous frequency 能區分它們。
3. 對 $`\varepsilon=0.2,0.5,0.9`$，分別用 FFT 與 $`J_{k-1}+(-1)^{k+1}J_{k+1}`$ 計算 C 的 harmonic 振幅。$`\varepsilon`$ 變大時 harmonics 如何變化？
4. 對 A 的原始紀錄（不做 EMD）取 instantaneous frequency。它的範圍是多少、有多少樣本是負的？與 A 的各 IMF 比較。
5. 對 $`\varepsilon=0.5,0.9,1.0,1.2`$ 的 C 做 EMD，把第一個 IMF 的頻率與精確頻率比較。$`\varepsilon>1`$ 時有什麼改變、為什麼？
6. 對原始紀錄 B、C、D 與 E、F、G 直接做 Hilbert transform。把每一個與精確頻率、以及與 EMD 後再做 Hilbert transform 的結果比較。E、F、G 各違反哪個條件？

## 10. 解答

所有數字來自 [solutions/nonlinear_nonstationary.py](solutions/nonlinear_nonstationary.py)。

**習題 1。** 第 1 節的表。A 與 C 每個視窗的值都相同：stationary。B 與 D 每個視窗的主頻都不同（B 每個視窗升 1 Hz，D 升 0.5 Hz）：non-stationary。B 的 rms 也在增加，因為它的振幅在增加。

**習題 2。** 兩個 Fourier 振幅的最大差是 $`8\times10^{-17}`$：把實數紀錄反轉只改變相位。IMF 1 在 $`t=2,10,18`$ 秒的頻率，B 是 1.4、3.0、4.6 Hz，反轉的 B 是 4.6、3.0、1.4 Hz。理由：反轉把 $`x(t)`$ 變成 $`x(T-t)`$，所以 DFT 乘上一個相位因子，振幅不變；而反轉紀錄在時間 $`t`$ 的頻率就是原紀錄在 $`T-t`$ 的頻率。

**習題 3。** $`f_0,2f_0,3f_0,4f_0`$ 的相對振幅，FFT 與公式在所示位數相同：

| $`\varepsilon`$ | 第 2 | 第 3 | 第 4 |
|---|---|---|---|
| 0.2 | 0.0998 | 0.0050 | 0.0002 |
| 0.5 | 0.2474 | 0.0317 | 0.0026 |
| 0.9 | 0.4340 | 0.1067 | 0.0158 |

harmonics 隨 $`\varepsilon`$ 增大：扭曲越強，需要越多 harmonics 來描述。它們背後都是同一個振盪。

**習題 4。** 原始紀錄的 instantaneous frequency 從 −2.6 到 1.94 Hz，內部樣本有 17.5 % 小於 0，對於 1 與 3.5 Hz 兩個穩定的音調而言是沒有意義的結果。IMF 的頻率是 3.500 Hz（標準差 0.015）與 1.000 Hz（0.005）。Hilbert transform 需要一次只有一個振盪（[Bedrosian](bedrosian.zh-TW.md)、[IMF](imf.zh-TW.md)）。

**習題 5。**

| $`\varepsilon`$ | 精確頻率範圍（Hz） | IMF 數 | IMF 1 頻率範圍（Hz） | rms 誤差（Hz） |
|---|---|---|---|---|
| 0.5 | 0.50 到 1.50 | 1 | 0.57 到 1.55 | 0.046 |
| 0.9 | 0.10 到 1.90 | 1 | 0.36 到 2.04 | 0.152 |
| 1.0 | 0.00 到 2.00 | 1 | 0.33 到 2.16 | 0.188 |
| 1.2 | −0.20 到 2.20 | 5 | 1.59 到 2.51 | 1.139 |

誤差在 $`\varepsilon=1`$ 之前就已經增大。$`\varepsilon>1`$ 時相位 $`\theta+\varepsilon\sin\theta`$ 不單調，訊號違反 IMF 的定義（[IMF](imf.zh-TW.md)，向後的迴圈），分解得到的 instantaneous frequency 不再跟隨真實頻率。

**習題 6。** 對原始紀錄，root-mean-square 誤差是 0.000 Hz（B）、0.046 Hz（C）與 0.092 Hz（D），沒有負頻率：單一振盪，即使是 chirp 或扭曲的波，都沒問題。其他的（紀錄內部）：

| 紀錄 | 原始 Hilbert：範圍、負值比例 | 原始 rms 誤差 | EMD IMF 1 rms 誤差 | EMD 的 IMF 數 |
|---|---|---|---|---|
| E | 0.6 到 14.4 Hz，0.0 % | 1.589 Hz | 0.092 Hz | 3 |
| F | −2.8 到 1.5 Hz，41.5 % | 2.081 Hz | 0.092 Hz | 4 |
| G | 0.7 到 2.2 Hz，0.0 % | 0.445 Hz | 0.046 Hz | 1（趨勢是殘差） |

E 含有兩個振盪；F 的 offset 大於振幅；G 有趨勢。每一種情況下，IMF 的誤差都與乾淨訊號（D 或 C）相同，所以 EMD 去除了問題。E 與 F 多出的 IMF 只帶很小一部分能量，或本身就是那個慢振盪。

## 11. 參考文獻

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* N. E. Huang, "Introduction to the Hilbert–Huang transform and its related mathematical problems," chapter 1 of N. E. Huang and S. S. P. Shen (eds.), *Hilbert–Huang Transform and Its Applications*, World Scientific (2005).
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009).
* N. E. Huang, Z. Shen, S. R. Long, "A new view of nonlinear water waves: the Hilbert spectrum," *Annu. Rev. Fluid Mech.* **31**, 417–457 (1999).
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008).
