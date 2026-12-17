# 即時的 HHT：以 sliding window 追蹤漂移的 mHz QPO

> *在最新一筆資料剛到的那一刻，要讀出一個漂移振盪的頻率，代價是什麼？* HHT 是對整段 record 定義的，
> 每個點的兩側都有過去與未來。資料串流只有過去。本教材以 4U 1636-53 約 8 mHz 的 QPO 為藍本做模擬，
> 量測這個代價。

配套程式：[`docs/_realtime.py`](_realtime.py)（模擬與 tracker）、
[`docs/demo_realtime.py`](demo_realtime.py)（圖）、
[`docs/solutions/realtime_hht.py`](solutions/realtime_hht.py)（下面每一個數字）、
[`tests/test_realtime.py`](../tests/test_realtime.py)。tracker 是教學用程式碼，不屬於 `hht` 套件。
先備知識：[Ensemble EMD](ensemble_emd.zh-TW.md)、[實務上的 Hilbert transform](hilbert_transform.zh-TW.md)
（第 6、7 節）、[Fourier、wavelet 與 HHT 的比較](fourier_wavelet_hht.zh-TW.md)。
英文版：[English](realtime_hht.md)。

---

## 1. 這份資料的「即時」是什麼意思

4U 1636-53 的 mHz QPO 在 Hsieh & Chou (2020) 中，用 XMM-Newton EPIC-pn timing mode 的事件分析，事件的時間
解析度為 0.03 ms。進 HHT 之前，事件被 bin 成 **1.3333 s** 解析度的 light curve。QPO 週期約 125 s，
一個週期約 94 個樣本，由第 6 個 IMF 承載。單次連續曝光約 30 000 s，大約 22 500 個樣本，該論文的
dynamic power spectrum 使用 1130 s 的 window，約十個週期。

這帶來兩個影響，決定了後面的一切。

* **資料先 bin 再分解。** 分解看到的不是 1 kHz 的樣本，而是每 1.33 s 一個樣本。第 7 節說明原因：
  在 1 kHz 下，同一個 window 做一次 EMD 要數秒，而不是數毫秒。
* **「即時」要用 window 來定義**，而不是用取樣率。每來一個新 bin，就把最近 $`W`$ 秒重新分解一次，
  從承載 QPO 的 IMF 讀出頻率。我們關心的是 window 中最新樣本處的頻率。

真實光源的計數率在這裡不取自論文，而把雜訊程度當成參數：令 $`a`$ 為 QPO 的相對振幅，$`N`$ 為一個
bin 內的計數，則

```math
\frac{\sigma}{a} = \frac{\sqrt{N}}{aN} = \frac{1}{a\sqrt{N}}
```

是單一 bin 的 Poisson 標準差除以該 bin 中基頻的振幅。模擬使用 $`a=0.05`$，所以 $`\sigma/a=1`$ 表示
每個 bin 400 個計數（300 counts/s），QPO 的大小與單一 bin 的雜訊相當。掃描的值為 0.5、1、2。

## 2. 模擬的 record

[`simulate`](_realtime.py) 回傳 12 000 s 的 light curve，其速率為

```math
N\,\bigl[\,1 + a(\cos\varphi + h\cos(2\varphi+0.7))\,\bigr]\quad\text{counts per bin},
```

帶 Poisson 雜訊，頻率從 9.5 mHz 線性下降到 6 mHz（type-I burst 之前常見的那種漂移），並有相對振幅
$`h=0.6`$ 的諧波。每個表都合併兩條 record（seed 0 與 1）。

![模擬的 record，以及在 sliding window 中追蹤到的頻率](figures/realtime_example.png)

下圖是本教材的重點。同樣的 window 給出頻率的兩種估計：**最新樣本處**的值（紅）與**早一個週期、
125 s 前**的值（藍）。前者散布在 0 到 16 mHz，後者跟得上漂移。

## 3. Tracker

對每個 window（1125 s、843 個樣本，表中每 300 s 一個）：

1. 以 EMD、EEMD 或 CEEMDAN 分解（ensemble 用 30 個成員，雜訊為標準差的 0.2 倍）；
2. 計算每個 IMF 的 instantaneous frequency，保留**中位數**頻率落在 4 到 14 mHz 的那些；
3. 追蹤其中**中位數最接近上一個 window 所追蹤中位數**的那一個（第 6 節說明原因）；
4. 取該 IMF 的 phase，以 $`L=48`$ 個樣本的差分讀出頻率。在內部是置中的差分；在最後一個樣本只有
   過去可用，所以是 $`L/2`$ 個樣本的向後差分，也就是最後 32 s 的平均頻率。

這個規則完全不用真實訊號，只用 window 與上一次的選擇，所以每次更新都能執行。

## 4. 最新樣本的代價

誤差是在**落後 window 最新樣本某個 lag** 處量的：lag 0 是最新樣本，lag 125 s 是早一個 QPO 週期。
真實頻率已知，所以每個 lag 的頻率 rms 誤差都能算出來。

![頻率 rms 誤差對落後最新樣本的 lag](figures/realtime_errors.png)

左圖，$`\sigma/a=1`$、window 1125 s（虛線是把同一個分解一次套在整條 12 000 s record 上、在相同時間讀出）：

| 方法 | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s | 整條 record，125 s |
|---|---|---|---|---|---|---|---|
| EMD | 4.74 | 3.69 | 3.44 | 3.43 | 2.47 | 2.09 | 1.68 |
| EEMD | 4.36 | 3.09 | 2.17 | 1.74 | 1.37 | 1.32 | 1.18 |
| CEEMDAN | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 | 0.51 |

（rms 誤差，單位 mHz。）可以讀出四件事。

* **最新樣本幾乎沒用。** 對每個 window 都猜整條 record 的平均頻率，rms 誤差是 1.01 mHz，也就是漂移
  寬度除以 $`\sqrt{12}`$。在 lag 0，每種方法都比它差 4 到 5.5 倍，而且 CEEMDAN 比 EMD 更差。
* **誤差隨 lag 下降，約一個週期後趨於平穩。** 對 CEEMDAN，從 lag 0 到 lag 125 s 由 5.5 mHz 降到
  0.83 mHz，之後維持在 0.5 到 0.9 mHz。這就是即時的代價：答案在最新樣本處就有，但要晚一個週期才可靠。
* **平穩段是方法本身的精度，不是 window 的。** 在一個週期處，即時誤差是整條 record 分解誤差的 1.5 到 2 倍
  （CEEMDAN 為 0.83 對 0.51 mHz），在 500 s 處三種方法都在其 10 % 以內。window 拿掉的是未來的資訊，
  而只有在離末端約一到兩個週期內才需要未來。
* **ensemble 方法才能讓平穩段夠低。** 單純的 EMD 即使遠離末端也停在 2 到 3.4 mHz：這就是
  [比較教材](fourier_wavelet_hht.zh-TW.md)（第 5 節）所示在雜訊下的失敗，這裡 QPO 與單一 bin 的雜訊一樣大。
  在一個週期以上的每個 lag，CEEMDAN 都是三者中最好的。

前面教材提到的兩種端點效應在這裡一起作用。EMD 外延最後幾個極值的 envelope
（[EMD 實務](emd_algorithms.zh-TW.md)第 5 節），Hilbert transform 把 window 當成重複 record 的一個週期
（[實務上的 Hilbert transform](hilbert_transform.zh-TW.md)第 6 節）。兩者在最新樣本處都是單邊的。

## 5. 雜訊與 window 長度

中圖與右圖，CEEMDAN：

| | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| $`\sigma/a=0.5`$ | 4.21 | 3.09 | 2.10 | 0.64 | 0.32 | 0.28 |
| $`\sigma/a=1`$ | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |
| $`\sigma/a=2`$ | 4.55 | 3.31 | 2.68 | 1.31 | 1.24 | 0.99 |
| window 750 s | 5.72 | 4.20 | 2.78 | 0.90 | 0.84 | 0.93 |
| window 1125 s | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |
| window 2250 s | 5.74 | 4.20 | 2.68 | 0.98 | 0.68 | 0.47 |

* **雜訊在一個週期之後才有影響，在末端幾乎沒有。** 在 lag 125 s，雜訊每加倍一次，誤差由 0.64 增加到
  1.31 mHz；在 lag 0 則不論雜訊多大都是 4 到 5.5 mHz。在末端，限制來自缺少的未來，不是雜訊。
* **更長的 window 不會換來更短的延遲。** 750 s、1125 s、2250 s 的曲線在 125 s 以內的 lag 彼此一致，差異在
  兩條 record 的散布之內。更長的 window 只在遠離末端（lag 500 s）有幫助，而且會增加更新時間。約十個週期，
  也就是論文 dynamic spectrum 所用的 window，已經足夠。
* 表中合併兩條 record、各約 35 個 window，所以相鄰項目之間零點幾 mHz 的差異都在散布之內。
  該看的是趨勢，不是第二位數字。

## 6. 決定結果的兩個選擇

**追蹤哪一個 IMF。** QPO 常被分在相鄰的兩個 IMF 中：在模擬的某一個 window（無諧波、CEEMDAN）裡，
中位數頻率 10.5 與 7.7 mHz 的 IMF 與無雜訊速率的相關係數分別是 0.70 與 0.89。若追蹤*頻帶內能量最大的
IMF*，它會在不同 window 之間切換，頻率就會跳動。若追蹤*中位數最接近上一個中位數的那一個*，就不會：

| 規則 | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| 頻帶內能量最大 | 5.64 | 3.63 | 4.05 | 3.24 | 3.97 | 4.38 |
| 最接近上一個中位數 | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |

在末端兩個規則差不多，因為都幫不上忙。從一個週期起，連續性規則好四到八倍。代價是要在 window 之間帶著
一個狀態，也就是一旦選錯就會延續下去，而且第一個 window 以頻帶中間的 8 mHz 當作參考。

**差分的 lag $`L`$。** 對 phase 取 $`L`$ 個樣本的差分：

| $`L`$ | lag 0 | 31 s | 62 s | 125 s | 250 s | 500 s |
|---|---|---|---|---|---|---|
| 24 | 7.17 | 4.01 | 2.27 | 0.88 | 0.92 | 0.61 |
| 48 | 5.54 | 3.78 | 2.30 | 0.83 | 0.85 | 0.55 |
| 94 | 3.77 | 3.01 | 2.48 | 0.83 | 0.70 | 0.50 |

較長的差分在末端平均掉較多雜訊（3.8 對 7.2 mHz），但會把漂移在較長的時間上抹平。超過一個週期後，
這個選擇沒有差別。這與[瞬時頻率](instantaneous_frequency.zh-TW.md)（第 6 節）是同一個取捨，只是現在少了一側。

## 7. 每次更新的時間，與 bin 寬度

對 1125 s 的 window 做一次 EMD 的成本，對 bin 寬度：

| bin | 樣本數 | EMD |
|---|---|---|
| 1.333 s | 843 | 0.005 s |
| 0.1 s | 11 250 | 0.06 s |
| 0.01 s | 112 500 | 0.93 s |
| 0.001 s | 1 125 000 | 13.7 s |

（一台 Windows 機器、單一 process；時間會隨機器而異。）樣本數每增加十倍，成本約乘上 15。

在論文的 1.33 s，一次更新 EMD 要 7 ms，EEMD 178 ms，CEEMDAN 339 ms（30 個成員、單一 process），而每
1.33 s 才來一個新 bin。**時間不是限制**，即使是 CEEMDAN，也不需要 compiled core。在 1 kHz 不 bin 的情況下，
單單一次 EMD 就要論文更新間隔的約十倍，而且 window 裡有一百萬個樣本。QPO 在 8 mHz，沒有任何東西需要
1 kHz 的資訊：bin 並不會損失它。

## 8. 帶走什麼

* Sliding-window HHT 給出的頻率**晚一個 QPO 週期**。在離最新樣本一個週期內，誤差比常數猜測還大；
  之後則趨近整條 record 分解的誤差。
* 當單一 bin 的雜訊與 QPO 相當時，需要 ensemble 方法（CEEMDAN 最好）。它們需要的時間，三分之一秒，
  放得進一個 bin 的 1.33 s。
* 承載 QPO 的 IMF 必須用與上一個 window 的連續性來選。頻帶內能量最大的 IMF 給不出穩定的答案。
* 先把事件 bin 起來。window 長度（約十個週期）比 lag 次要。

這些數字的限制：單一雜訊模型（正弦加諧波上的 Poisson 雜訊）、線性漂移、沒有缺口、light curve 中沒有
red noise 或低頻趨勢（真實 record 有，EMD 會把趨勢吸收到最後幾個 IMF），以及每個項目只有兩條 record。

## 9. 習題

1. 猜整條 record 的平均頻率，rms 誤差是 1.01 mHz。把它與各方法在 lag 0 與 lag 125 s 比較，並說明各方法
   從哪個 lag 起才勝過它。
2. 在 $`\sigma/a=1`$，三種方法各需要幾個 QPO 週期的延遲，rms 誤差才低於 1 mHz？
3. 為什麼更長的 window 不會縮短延遲？
4. 第 6 節比較了兩種選擇規則。舉一個連續性規則比能量規則更差的情況。
5. 在 1.333 s 下一個 window 有 843 個樣本。在 1 kHz 會有多少個樣本？一次 EMD 要花的時間與論文兩個 bin
   之間的間隔相比如何？
6. 把 tracker 改成讀 lag 125 s 而不是 lag 0 的頻率，並說明結果的使用者放棄了什麼。

## 10. 解答

**習題 1。** 在 lag 0，誤差為 4.74（EMD）、4.36（EEMD）與 5.54 mHz（CEEMDAN），是常數猜測 1.01 mHz 的
4 到 5.5 倍。只有 CEEMDAN 從 lag 125 s 起低於它（125、250、500 s 分別為 0.83、0.85、0.55 mHz）。EEMD
（1.74、1.37、1.32 mHz）與 EMD（3.43、2.47、2.09 mHz）在 500 s 以內的所有 lag 都高於它。常數猜測用到了串流
沒有的整條 record 的知識，所以它是一個讀值要越過才有價值的門檻，不是一個方法。

**習題 2。** 只有 CEEMDAN，需要一個週期（125 s 處 0.83 mHz；半個週期處 2.30 mHz）。EEMD 在 1 到 4 個週期的
lag 停在 1.3 到 1.7 mHz，EMD 停在 2.1 到 3.4 mHz。

**習題 3。** 延遲來自 window 的末端，那裡缺少未來。更長的 window 加進的是更多過去，而缺的不是過去。
遠離末端的誤差在 500 s 已經在整條 record 誤差的 10 % 以內（第 4 節），而在一個週期處，第 5 節的表顯示
從 1125 s 到 2250 s 沒有進步。

**習題 4。** 當頻帶內有第二個比 QPO 更強的振盪，而上一個中位數落在 QPO 上時，能量規則會跳到它那邊，
連續性規則則留在原處。相反的失敗是 QPO 一次跳得比到鄰近 IMF 的距離還遠：連續性規則就會留在錯的 IMF 上。
模擬中的漂移很慢，12 000 s 內 3.5 mHz，所以第二種情況不會發生。漂移更快時就更可能發生。

**習題 5。** 1 125 000 個樣本。一次 EMD 在表中那台機器上要 13.7 s，是 1.33 s 間隔的十倍，所以串流會跟不上。

**習題 6。** 結果會在它描述的樣本之後 125 s 才有，誤差為 0.83 mHz（CEEMDAN），而不是 5.54 mHz。放棄的是對
最後一個週期內變化做出反應的能力，例如頻率的突然改變。

## 11. 參考文獻

* Hsieh, H.-E. & Chou, Y. (2020), *Phase-resolved analyses of mHz quasi-periodic oscillations in 4U
  1636-53 using Hilbert-Huang transform*, ApJ, [arXiv:2008.09321](https://arxiv.org/abs/2008.09321)。
  第 1 節的資料描述。
* Torres, M. E., Colominas, M. A., Schlotthauer, G. & Flandrin, P. (2011), *A complete ensemble empirical mode
  decomposition with adaptive noise*, ICASSP。此處使用的 CEEMDAN。
* Wu, Z. & Huang, N. E. (2009), *Ensemble empirical mode decomposition*, Adv. Adapt. Data Anal. 1, 1。
