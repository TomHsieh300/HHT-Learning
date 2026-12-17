# 什麼是 IMF？為什麼它能用來求 Instantaneous Frequency？

*`hht` 套件的 from-scratch 教材（繁體中文版），以實際範例為主軸。*
*English (primary): [imf.md](imf.md)*
*相關：[why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md) · [hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md) · [instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)*

所有數字與圖都來自 [`demo_imf.py`](demo_imf.py)：

```powershell
python docs/demo_imf.py
```

本教材依序回答三個問題：

1. **IMF 是什麼？**（第 1–2 節：先給定義，再用四個可以目測檢查的訊號說明。）
2. **為什麼訊號可以拆成多個 IMF？它們代表什麼意義？**（第 3–5 節。）
3. **為什麼 IMF（而且只有 IMF）做 Hilbert transform 之後，能得到可信的 instantaneous frequency？**
   （第 2 與第 6 節。）

---

## 1. 白話定義

**Intrinsic mode function（IMF）**是一個訊號，在每個時刻都**恰好只做一個以零為中心的振盪**：
上去、過零、下去、過零，如此反覆，沒有多餘的小起伏，中心也不會漂移。

它**不必是**正弦波。它的振幅與頻率可以隨時間改變。被禁止的是*兩件事同時發生*
（快速的小起伏坐在慢波上），或是*中心在移動*（有 offset 或 trend）。

正式地說，有兩個條件：

1. **計數條件。** 在整段訊號中，極值（extrema）的個數與過零點（zero crossing）的個數相等，
   或最多相差一個。
2. **局部對稱條件。** 在每一點上，上 envelope（通過極大值）與下 envelope（通過極小值）的平均為零。

條件 1 的意思是「兩個過零點之間只有一個極值」，也就是沒有 riding wave。
條件 2 的意思是「以零為中心」，也就是沒有 offset 或 trend。

---

## 2. 四個可以目測檢查的訊號

下面每個訊號都是 100 Hz 取樣、長 8 秒。左欄中，黑線是訊號，紅／藍是上／下 envelope，
綠線是兩者的平均（「local mean」）。右欄是訊號本身的 Hilbert instantaneous frequency。

![Four signals](figures/imf_four_signals.png)

| 訊號 | 極值數 | 過零點數 | 差 | local mean 最大值 / 振幅 | IF < 0 | IF 範圍（Hz） |
|---|---|---|---|---|---|---|
| **A** 純 3 Hz tone | 47 | 48 | 1 | 0.001 | 0 % | 3.00 … 3.00 |
| **B** tone + offset 1.5 | 47 | **0** | **47** | **0.600** | **27 %** | −5.53 … 1.20 |
| **C** 1 Hz 波 + 小的 9 Hz riding wave | 143 | **16** | **127** | **0.773** | **32 %** | −2.03 … 2.81 |
| **D** AM-FM tone | 48 | 48 | 0 | 0.002 | 0 % | 2.38 … 3.69 |

（IF 統計忽略兩端各 1 秒；end effect 請見其他教材。）

* **A 與 D 是 IMF。** 兩者的極值數約等於過零點數，綠線平貼在零。
  **D 才是重點**：它的振幅變化到兩倍，頻率在約 2.4 到 3.7 Hz 之間擺動，
  但它仍然是 IMF，因為在每個瞬間它都只做一次乾淨的、以零為中心的振盪。
  *IMF 不是 Fourier 的正弦波。*
* **B 不是 IMF。** 它從不過零（0 個過零點，卻有 47 個極值），local mean 是 1.5（振幅的 60 %）。
  IF 有 27 % 的時間是負的。
* **C 不是 IMF。** 相鄰過零點之間有很多極值（143 對 16）：小的快波騎在慢波上。
  local mean 是那個慢波，而不是零。IF 有 32 % 的時間是負的。

IF 那一欄是關鍵。**兩個條件不成立時，instantaneous frequency 是垃圾；成立時，它很乾淨。**
第 6 節會從幾何上解釋原因。

---

## 3. 為什麼訊號可以拆成 IMF？

要小心區分兩個主張。

**主張 1（顯然成立）：各片段加起來等於原訊號。** 這個分解是用減法*定義*的。
取出 IMF₁ 之後，剩下的是 $`x-\mathrm{IMF}_1`$ ，依此類推。所以
$`x=\sum_k \mathrm{IMF}_k+r`$ 必然成立，實測也達到 $`9\times10^{-16}`$ 。
這並不能說明各片段是否有意義。

**主張 2（不顯然）：每個片段都是 IMF。** 這是 sifting 演算法被設計來達成的：

1. 觀察訊號。凡是快速振盪騎在較慢行為上的地方，*最短*的極值間距屬於快的那個。
2. 把較慢的行為估計為**上下 envelope 的平均**（上圖的綠線）。
3. 把它減掉。剩下的部分，中心被移到零：這就是條件 2。重複做，直到 local mean 小到可以忽略：
   這就是停止準則。
4. 剛才減掉的東西（較慢的行為）現在是一個極值更少的新訊號。對它做同樣的事。

關鍵在於，這個演算法**局部地、依極值間距**定義「快」與「慢」，沒有 filter，也沒有固定的截止頻率。
分解會適應資料。

**為什麼不會無止境地做下去。** 每一輪都移除最快的振盪，所以剩下的部分典型週期更長、極值更少。
最後它的極值少於 3 個（單調）：那就是 **residue**，也就是趨勢。

*關於「不會無止境」的提醒：* 這是觀察到的性質，並不是定理。若剩下的平滑部分的 envelope 與它自己重合，
sifting 每次都可能回傳接近 0 的結果；沒有防護的實作會無限迴圈。
我們就遇到並修正了這個問題（`emd` 的 commit「stop decomposing when sifting makes no progress」）。

---

## 4. 一個答案已知的實例

用三個已知的部分組成訊號（Exp E2；100 Hz 取樣，40 秒）：

* 成分 1：**振幅調變的 8 Hz** tone， $`(1+0.3\cos2\pi\,0.25t)\cos 2\pi\,8t`$ ；
* 成分 2：一個從 1 Hz 掃到 2.6 Hz 的 **chirp**，振幅 1.5；
* 成分 3：**線性趨勢** $`0.05\,t`$ 。

它們的和看起來像一個坡道上的雜亂波形。執行 `emd`：

![Decomposition](figures/imf_decomposition.png)

| 片段 | 極值數 | 平均週期（s） | 能量 | 與真值的吻合度 |
|---|---|---|---|---|
| IMF1 | 639 | 0.125（= 8 Hz） | 18.3 % | corr 1.0000，RMS 誤差 0.0081 |
| IMF2 | 144 | 0.555 | 39.4 % | corr 1.0000，RMS 誤差 0.0092 |
| IMF3 | 68 | 1.18 | 0.0 % | 偽成分，見下文 |
| residue | | | 42.4 % | corr 1.0000，RMS 誤差 0.0048 |

（統計取內部，兩端各裁掉 4 秒。）這說明了：

1. **每個 IMF 都找到了它該找的成分**：IMF1 是 AM tone（連同它的調變），IMF2 是 chirp，residue 是趨勢。
2. **這些 IMF 幾乎正交**：不同 IMF 之間最大的正規化內積是 0.001。EMD 並沒有強加正交性，
   但尺度分得夠開時自然會得到。
3. **它們由快到慢排列**，週期從 0.125 s 增加到 0.555 s。
4. **有一個偽 IMF3**，只帶有 0.0 % 的能量（RMS 0.0035）。它是 spline envelope 與訊號端點洩漏出來的，
   並不是真正的成分。*務必檢查每個 IMF 的能量；能量約為 0 的成分是數值殘渣。*
5. **能成功是因為尺度分得夠開**：8 Hz 對 1–2.6 Hz，頻率比 0.13–0.33，
   遠在 [why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md) 解析度圖的可分離區內。
   Exp E6 把 chirp 的上端往 8 Hz 靠近：1 → 4 Hz 時吻合度仍為 0.998（IMF1）與 0.999（IMF2）；
   1 → 5 Hz 降到 0.92 與 0.96；1 → 6 Hz 降到 0.80 與 0.86。尺度越接近，分離越是逐步惡化。

**不能由此得出的結論。** 我們知道真值，只是因為訊號是我們自己建的。真實資料沒有真值，
分解只是一個經驗程序給出的*一個有效答案*，不是唯一答案。

答案對停止門檻敏感嗎？Exp E5 用 `sd_threshold` = 0.5、0.2、0.05、0.005 重跑：
都是 3 個 IMF，IMF1 與 IMF2 都 sift 2 次，相關係數 1.0000。
在這個乾淨、尺度分得開的訊號上，這個參數無關緊要。文獻警告的敏感性，
出現在成分接近或有雜訊時，那正是您必須報告設定的時候。

---

## 5. IMF 的意義是什麼？

* **數學上：** 一個*局部窄頻、以零為中心、具有自己特徵時間尺度的振盪*。
  「時間尺度」就是極值間距，而 IMF 的編號（1、2、…）是由快到慢的排名。
* **不是 Fourier 成分。** 上面的 IMF1 有振幅調變，所以它的 Fourier 頻譜是一個載波加上 sideband，
  而不是單一譜線。Fourier 成分的振幅與頻率是固定的；IMF 允許兩者都變化。
  這就是為什麼一個 IMF 可以用單一個 mode 表示一個*漂移*的振盪（例如頻率會游移的 QPO），
  而不是一堆散開的 Fourier bin。
* **不一定是物理上的 mode。** EMD 找到的是資料中*能依時間尺度分開*的振盪。
  若兩個物理過程的頻率幾乎相同，它們會落在同一個 IMF（mode mixing）；
  若一個過程的頻率範圍很寬，它可能被拆到兩個 IMF。IMF 是一個要用物理去檢驗的假設，不是結論。
* **Residue** 是太慢或太單調而無法振盪的部分：趨勢。
* **每個 IMF 的能量**告訴您變異量有多少落在那個時間尺度。能量不保證隨編號遞減（這裡是 18 %、39 %）。

---

## 6. 為什麼 IMF（而且只有 IMF）能經 Hilbert transform 變成頻率

[Instantaneous frequency 教材](instantaneous_frequency.zh-TW.md)把頻率定義為 analytic signal
$`z=x+i\mathcal H[x]`$ 的旋轉速率： $`f=\dot\theta/2\pi`$ 。這個定義要產生合理的數字，
前提是點 $`z(t)`$ 在複數平面上的行為正確。把第 2 節中三個訊號的 $`z`$ 畫出來（Exp E3），
紅色加號標示原點：

![Complex plane](figures/imf_complex_plane.png)

* **A（IMF）：繞著原點的圓。** 這個點每個週期轉一圈，永遠是逆時針。
  它的角度 $`\theta`$ 穩定增加，所以 $`\dot\theta>0`$ 是真正的頻率。
  淨相位前進：6 秒內 17.97 個週期，也就是 3.00 Hz，答案正確。
* **B（有 offset）：不包含原點的圓。** 這個點仍然繞著一個圓移動，但圓心在 +1.5，
  所以*從原點看出去的角度*只是來回搖擺，從不繞圈。淨相位前進：
  **6 秒內 −0.01 個週期**，也就是 0.00 Hz，然而訊號實際以 3 Hz 振盪。
  每當點相對於原點「倒退」，IF 就是負的。這就是 IMF 條件 2（以零為中心）重要的原因：
  **它讓原點落在迴圈裡面。**
* **C（有 riding wave）：一個大圓加上額外的小迴圈。** 每一個快速的小起伏，都會多出一個小迴圈，
  它在遠端會朝*錯誤的方向*轉。那裡的角度倒退，IF 為負。這就是 IMF 條件 1
  （兩個過零點之間只有一個極值）：**它禁止出現小迴圈。**

所以，這兩個 IMF 條件不是記帳用的規則；它們是**幾何上的要求： $`z(t)`$ 每個振盪週期繞原點一圈，且不回頭**。
當這成立時，相位是單調的，它的導數就是合法的 instantaneous frequency。
這也給出一個乾淨的一致性檢查：相位前進的週期數等於過零點數的一半
（A：48 個過零點 = 24 個週期 = 3 Hz × 8 s）。

**第 4 節實例上的完整流程**（Exp E4）：

```python
from hht import emd, instantaneous_frequency
res = emd(x, t=t)
f1 = instantaneous_frequency(res.imfs[0], fs=100.0)   # .frequency, .amplitude
```

![IF of the IMFs](figures/imf_if_result.png)

| Hilbert 作用的對象 | 結果（內部，兩端各裁 4 秒） |
|---|---|
| 原始的和 $`x`$ | IF 在 −20.0 到 +28.8 Hz 之間，**21 % 的時間為負**：毫無意義 |
| IMF1 | 中位數 **8.006 Hz**（真值 8），IQR 7.98 到 8.03，從不為負；振幅與真實 envelope $`1+0.3\cos`$ 吻合到 RMS 0.008 |
| IMF2 | 追蹤真實 chirp $`1+0.04t`$ ，RMS 誤差 **0.015 Hz**（最大 0.070），corr 0.9992 |

同樣的資料、同樣的轉換。唯一的差別是 IMF 滿足這兩個條件。
**這就是 HHT 是「先 EMD，再 Hilbert」的全部理由。**

---

## 7. 這個推理在哪裡不再成立

* **這些條件是必要條件，不是充分條件。** 如果頻率調變強到頻譜有一部分落在負頻率
  （誤差底限已在 instantaneous frequency 教材中量測），或振幅接近零（spike），
  IMF 的 IF 仍然可能很差。
* **Mode mixing、end effect、雜訊**都會產生看起來像 IMF、卻不對應單一振盪的 IMF。
  在第 2 節圖中的 D 圖，IF 的最後一個樣本已經明顯偏離（約 −6 Hz），這是 end effect。
* **IMF 條件對整段紀錄檢查**（計數）、**逐點近似**（local mean）。實際的實作會使用容許誤差。

## 8. 使用任何 IMF 之前的實務檢查表

1. **能量：** 它佔變異量的比例有意義，還是殘渣（≈ 0 %）？
2. **計數：** |極值數 − 過零點數| ≤ 1（或很小）。
3. **Local mean** 相對於振幅約為 0（比值接近 0.00x）。
4. **Instantaneous frequency：** 沒有負值，落在 $`[0,f_s/2]`$ 內。
5. **一致性：** 與 zero-crossing frequency（半週期間距）相符。
6. **裁掉兩端**數個週期。
7. **報告設定**（停止門檻、端點處理）。

## 9. 練習題

1. 延伸 Exp E6，找出 IMF1 與成分 1 的相關係數第一次低於 0.99 時，chirp 的上端頻率。
   它如何取決於振幅？
2. 建構一個滿足條件 1 但不滿足條件 2 的訊號，以及一個平均而言滿足條件 2 但不滿足條件 1 的訊號。
   各畫出它們的 $`z`$ 。
3. 取第 4 節的 IMF1 計算 Fourier 頻譜。一個振幅調變的 IMF 有多少條顯著的譜線？
4. 對第 4 節的訊號加入白雜訊（ $`\sigma=0.3`$ ）。各 IMF 的能量與 IMF2 的 IF 如何改變？
   （這預告了 noise-assisted 方法。）
5. 證明：對相位單調的 IMF，週期數等於過零點數的一半。

## 10. 參考文獻（已對照出版紀錄核對）

以下各條皆已對照出版商、索引或圖書館書目核對；無法確認的細節在條目中註明。

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* G. Rilling, P. Flandrin, P. Gonçalvès, "On empirical mode decomposition and its algorithms," *IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing (NSIP-03)*, Grado, Italy, June 2003.
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
