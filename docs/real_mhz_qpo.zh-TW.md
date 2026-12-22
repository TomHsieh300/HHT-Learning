# 用 HHT 分析真實資料：4U 1636-53 的 mHz QPO

> *這個方法遇到真正的光子還行得通嗎？* 其他教材分解的都是答案已知的訊號。本教材取中子星 4U 1636-53 的四次 XMM-Newton 觀測，
> 從光子的到達時間一路做到約 8 mHz 振盪的瞬時頻率與摺疊輪廓，並量測結果中哪些部分可以相信。

配套程式：[`docs/_mhz_qpo.py`](_mhz_qpo.py)（分析）、[`docs/demo_real_qpo.py`](demo_real_qpo.py)（第 1 到 9 節的每個數字與圖）、
[`docs/xmm_lightcurves.py`](xmm_lightcurves.py)（從事件檔到 light curve）、[`docs/solutions/real_qpo.py`](solutions/real_qpo.py)（解答）、
[`tests/test_mhz_qpo.py`](../tests/test_mhz_qpo.py)。light curve 已放在 repo 中（[docs/data](data/README.md)），不需要下載任何東西。
先備知識：[Ensemble EMD](ensemble_emd.zh-TW.md)、[HHT 文獻中的瞬時頻率](huang_instantaneous_frequency.zh-TW.md)（normalised Hilbert transform）、
[Fourier 分析](fourier_analysis.zh-TW.md)。
英文版：[English](real_mhz_qpo.md)。

---

## 1. 光源、資料與問題

4U 1636-53 是一顆從伴星吸積物質的中子星。吸積來的燃料在表面燃燒，偶爾以 type-I X-ray burst 的形式爆發，持續約一分鐘。在某些 burst 之前，
計數率會以約 125 s 的週期振盪，這就是約 8 mHz 的**準週期振盪（QPO）**，一般歸因於臨界穩定的核燃燒。它的頻率不固定，所以不能用一個固定週期摺疊來定出相位。
Hsieh & Chou (2020) 用 HHT 追蹤頻率並定義相位，以下步驟依照該論文。

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| 觀測編號 | 0500350301 | 0500350401 | 0606070101 | 0606070301 |
| 長度 | 30 638 s | 38 643 s | 23 735 s | 40 837 s |
| burst 時刻 | 5422 s | 34 639 s | 17 319 s | 11 953 s |
| 分析的區段 | 0-5420 s | 18 288-34 628 s | 3996-17 313 s | 0-11 949 s |
| 平均計數率 (counts/s) | 414.9 | 547.3 | 470.8 | 428.4 |
| 單一 bin 的 Poisson 標準差 | 17.6 | 20.3 | 18.8 | 17.9 |

時間都從第一個光子起算。每個區段都在 burst 前結束；Obs2 與 Obs3 的區段從資料中斷之後開始，因為 EMD 需要連續的 light curve。區段長度與論文 Table 1 相同。

## 2. 從光子到 light curve

light curve 已經在 repo 中，所以不執行任何東西也能讀這一節。以下說明如何從光子做出它們。

### 下載事件檔

**事件檔（event file）**是一張表，每偵測到一個光子就有一列。XMM-Newton 的事件檔公開在 HEASARC archive，不需要登入。四個檔案共 1.7 GB，太大而不放進 repo。
在 repo 的根目錄執行：

```powershell
mkdir events
cd events
$base = "https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0"
curl.exe -O "$base/0500350301/PPS/P0500350301PNS003TIEVLI0000.FTZ"
curl.exe -O "$base/0500350401/PPS/P0500350401PNS003TIEVLI0000.FTZ"
curl.exe -O "$base/0606070101/PPS/P0606070101PNS001TIEVLI0000.FTZ"
curl.exe -O "$base/0606070301/PPS/P0606070301PNS001TIEVLI0000.FTZ"
Get-FileHash *.FTZ -Algorithm SHA256
cd ..
```

在 Linux 與 macOS 上，把 `curl.exe` 改成 `curl`，變數寫成 `base=...`（不加 `$` 與空格），checksum 用 `sha256sum *.FTZ`（macOS 為 `shasum -a 256 *.FTZ`）。checksum 必須與
[docs/data/README.md](data/README.md) 所列相同；archive 會不定期重新處理資料，不同版本的計數會略有差異。

檔名說明了內容：`P`、十位數的觀測編號、`PN` 代表 EPIC-pn 相機、`S003` 是曝光編號、`TIEVLI` 是 timing mode 的事件列表。`.FTZ` 是 gzip 壓縮的 FITS 檔，astropy 可以直接讀：

```python
from astropy.io import fits

with fits.open("events/P0500350301PNS003TIEVLI0000.FTZ") as h:
    print(h["EVENTS"].columns.names)
    print(h["EVENTS"].header["MJDREF"], h["EVENTS"].header["TIMESYS"])    # 50814.0 TT
```

用到四個欄位：`TIME`（從 MJDREF 起算的秒數）、`RAWX`（偵測器的 column）、`PI`（光子能量，單位 eV）、`PATTERN`（光子打到幾個像素、排列如何）。這些檔案是 archive 的 pipeline 產品，
已經做過校正，所以不需要 XMM-Newton 的軟體（SAS）。

### 處理資料

```powershell
pip install astropy
python docs/xmm_lightcurves.py events
```

約需一分鐘，會寫出 `docs/data/4u1636_lightcurves.npz` 並印出

```text
obs1: 22979 bins, start MJD(TDB) 54371.65535, delay -138.16 s to -140.60 s
obs2: 28983 bins, start MJD(TDB) 54523.17750, delay -65.48 s to -62.21 s
obs3: 17802 bins, start MJD(TDB) 54904.63383, delay 54.39 s to 56.40 s
obs4: 30628 bins, start MJD(TDB) 55079.08237, delay 28.50 s to 25.07 s
```

[`xmm_lightcurves.py`](xmm_lightcurves.py) 做四件事。

1. **篩選。** 取 0.8 到 11 keV 的 single 與 double 事件（PATTERN ≤ 4），以及計數最多的十個相鄰 column。
2. **修正到質心（barycentric correction）。** 地球繞太陽運動，光到達地球的時刻比到達太陽系質心最多早或晚 499 s。令 $`\mathbf r`$ 為地球相對於質心的位置，
   $`\hat{\mathbf n}`$ 為光源的方向，

```math
t_{\rm b} = t + \frac{\mathbf r(t)\cdot\hat{\mathbf n}}{c} + (\mathrm{TDB}-\mathrm{TT}).
```

3. 把修正後的時間**分成** 4/3 s 的 bin。
4. 把起點往後移 1/6、2/6、… 5/6 個 bin，**再各分一次**。第 8 節會用到。

順序很重要：修正要在分 bin *之前*對每個光子做。如果先分 bin 再修正各 bin 的時間，bin 就不再等間隔。要用在別的光源時，改腳本中的 `FILES` 即可；光源位置會從檔案的 header 讀取。

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| 開始時的修正量 | −138.2 s | −65.5 s | +54.4 s | +28.5 s |
| 整個觀測中的變化 | −2.4 s | +3.3 s | +2.0 s | −3.4 s |

要把事件時刻與別的天文台比較時，修正量本身很重要。對頻率而言只有它的*變化*有影響，大小約為萬分之一（習題 1）。這裡的修正以地心為準；衛星與地心最多相距約 0.4 光秒，
要用軌道檔才能修正這一項。

計數率低於中位數 0.7 倍的 bin 是遙測中斷。各區段只有少數幾個，用線性內插補上。

## 3. 振盪在哪裡？Dynamic periodogram

HHT 本身沒有顯著性檢定，所以用 periodogram 來搜尋：以 1130 s（約九個週期）的 window 計算 Lomb-Scargle，每次移動 100 s。以變異數歸一化後，白雜訊在某個頻率上超過功率
$`P`$ 的機率為 $`e^{-P}`$。

![四次觀測的 dynamic Lomb-Scargle periodogram](figures/real_qpo_dynamic.png)

虛線是 burst，白色橫條是分析的區段。

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| 頻率，最初／最後 1000 s (mHz) | 9.9 / 8.5 | 8.3 / 7.1 | 6.9 / 7.3 | 8.7 / 6.6 |
| 功率，中位數／最高 | 41 / 60 | 24 / 57 | 24 / 51 | 46 / 72 |
| burst 之後，中位數／最高 | 4 / 8 | 3 / 7 | 4 / 8 | 4 / 9 |

* 振盪在 burst 之前存在，burst 之後消失。
* 在 Obs1、Obs2、Obs4 中，頻率在接近 burst 時下降，Obs3 則沒有，與論文所述一致。
* 兩倍頻率處有一條較弱的軌跡，Obs4 最清楚：這個振盪**不是正弦波**。
* Obs1 與 Obs4 在觀測末段又出現振盪，第 9 節再看。

## 4. 分解

1130 s 的 window 無法分辨 window 內部的變化，HHT 則在每個樣本都給出一個頻率。論文的做法是：

1. 用 CEEMD 分解區段，再做 post-processing EMD（[Ensemble EMD](ensemble_emd.zh-TW.md) 第 8 節）。
2. 取出承載 QPO 的 IMF。
3. 做 **normalised** Hilbert transform：把 IMF 除以「其絕對值的極大值所成的 envelope」，再取商的 analytic signal 的相位。envelope 就是振幅，相位的導數就是頻率。
4. 換不同的外加雜訊，重複 1000 次。各次的平均是結果，標準差是離散程度（scatter）。
5. 只保留振幅高於門檻的樣本，門檻是 3σ 下限（平均減三倍 scatter）的時間平均。

### 哪一個 IMF？

對雜訊而言，EMD 像一組相隔一個 octave 的濾波器，論文估計第 $`k`$ 個 IMF 的時間尺度為 $`3\cdot2^{k-1}`$ 個 bin。第六個就是 128 s，正是 QPO 的週期。
實際上是否如此取決於**停止準則**，而論文沒有說明：

| | 每個 IMF 的 sifting 次數 | QPO 落在 |
|---|---|---|
| 固定次數 | 10 | c6 |
| 本套件的預設 | 直到變化夠小 | c5 |

sifting 次數越多，IMF 的頻帶越窄，相鄰 IMF 的頻率越接近，要多一個 IMF 才會降到 QPO 的頻率（習題 3）。第 5 到 8 節採用 10 次，外加雜訊為標準差的 0.2，每次 CEEMD 抽 10 組雜訊。
這是為了得到 c6 而選的假設，所以「QPO 在 c6」不能當成任何證據。IMF 的編號只是標籤，能辨認它的是頻率。

## 5. 結果

![四次觀測的瞬時頻率與摺疊輪廓](figures/real_qpo_hht.png)

上排：高於門檻的樣本的瞬時頻率，顏色代表振幅，紅線是 periodogram。下排：以 IMF 的相位摺疊 light curve，分 20 個 bin，畫兩個週期。

| 重複 1000 次 | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| QPO 在 c6 的次數 | 1000 | 1000 | 993 | 1000 |
| 平均振幅 (counts/s) | 8.7 | 8.5 | 8.2 | 9.5 |
| 平均 3σ 下限 | 5.6 | 5.5 | 3.6 | 5.8 |
| 高於下限的時間 | 86% | 82% | 91% | 87% |
| 頻率中位數，HHT／periodogram (mHz) | 8.70 / 9.05 | 7.82 / 7.67 | 7.78 / 6.95 | 7.40 / 7.00 |
| 逐樣本的 rms 差 (mHz) | 1.81 | 1.31 | 2.40 | 1.54 |
| 摺疊輪廓的峰谷差 (counts/s) | 23.2 | 22.6 | 21.6 | 25.0 |

單一 bin 的雜訊約為 QPO 振幅的兩倍，用[即時教材](realtime_hht.zh-TW.md)的記號，這些資料的 $`\sigma/a\approx2`$。

四次觀測的輪廓都是上升快、下降慢。從 IMF 本身看不到這一點，因為它幾乎是正弦波：被摺疊的是*原始*的 light curve，IMF 只提供相位。讓輪廓不對稱的諧波在另一個 IMF 裡。

接下來的三個問題決定這些結果有多少能用：純雜訊會給出什麼？誤差有多大？還有什麼會改變答案？

## 6. 純雜訊會給出什麼？

EMD 一定會給出 IMF，所以頻帶內有 IMF 不等於偵測到訊號。用同一套流程處理 20 條 Poisson 計數（平均計數率與各區段相同），以及 burst 之後的安靜資料。

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| QPO 的振幅 | 8.7 | 8.5 | 8.2 | 9.5 |
| Poisson 雜訊，平均／最高的一條 | 3.0 / 3.4 | 2.9 / 3.7 | 2.3 / 2.6 | 2.2 / 2.4 |
| 安靜資料 | 3.0 | 3.6 | 2.7 | 2.3 |
| 雜訊高於**自己的** 3σ 下限的時間 | 94% | 100% | 98% | 99% |
| 雜訊高於 QPO 的下限的時間 | 5% | 4% | 11% | 0% |
| 安靜資料高於 QPO 的下限的時間 | 4% | 7% | 21% | 0% |

四次觀測的 QPO 都是 20 條雜訊中最大者的兩倍以上。第四列最重要：**3σ 下限並不能排除雜訊**。它問的是「再加一些雜訊時，振幅是否能重現」，而純雜訊的 IMF 振幅也能重現。
要有已知誤報率的門檻，就得從模擬的雜訊來定。

雜訊用自己的 HHT 相位摺疊，也會得到一個輪廓，峰谷差平均 6 到 8 counts/s，因為相位本來就是順著資料選出來的。第 5 節的輪廓約為它的三到四倍。

## 7. 誤差有多大？

恆星的真實頻率未知，模擬的則已知。把具有實測頻率軌跡與輪廓、相位隨機的 QPO 放進 Poisson 計數，用同樣的方式分析。

| | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| 偏差 (mHz) | −0.37 | +0.03 | +0.36 | +0.11 |
| 逐樣本的 rms 誤差 (mHz) | 1.16 | 1.27 | 1.57 | 1.19 |
| 真值落在 1／3 倍 scatter 內 | 48% / 83% | 41% / 78% | 41% / 78% | 42% / 78% |
| 摺疊峰谷差，得到／注入 | 22.0 / 23.2 | 22.3 / 22.6 | 20.7 / 21.6 | 24.5 / 25.0 |

* 單一樣本的誤差為 1.2 到 1.6 mHz，占了第 5 節中與 periodogram 的 rms 差（1.3 到 2.4 mHz）的大部分。所以圖中的快速擺動主要是雜訊造成的，不可解讀為恆星的變化。
* **各次重複之間的 scatter 不是誤差棒。** Gaussian 誤差應有 68% 落在一倍、99.7% 落在三倍 scatter 內。所有重複都從同一批光子出發，光子雜訊對 light curve 的影響是它們共有的。
* 輪廓是穩定的成果：高度的誤差在 6% 以內。

## 8. 不需要模擬的檢驗：移動 bin

light curve 由光子*和*「第一個 bin 從哪裡開始」共同決定。把 bin 移動不到 4/3 s，恆星並沒有任何改變。

| 六個起點，各重複 60 次 | Obs1 | Obs2 | Obs3 | Obs4 |
|---|---|---|---|---|
| 平均 3σ 下限 | 4.5-5.9 | 4.5-5.6 | 3.4-5.0 | 4.3-6.0 |
| 頻率中位數 (mHz) | 8.46-8.90 | 7.75-7.86 | 7.35-7.61 | 7.33-7.58 |
| 單一樣本的頻率，不同起點間的離散 (mHz) | 0.96 | 0.94 | 1.29 | 1.17 |
| 同上，各次重複間的 scatter | 0.96 | 0.77 | 1.03 | 0.87 |
| 輪廓的峰谷差 | 23.5-24.8 | 20.8-22.9 | 20.4-23.4 | 23.2-25.1 |
| 與 periodogram 的 rms 差，單一起點 (mHz) | 1.44 | 1.28 | 1.94 | 1.48 |
| 同上，六個起點的平均 | 1.14 | 0.95 | 1.54 | 1.03 |

單一樣本的頻率變動與各次重複間的 scatter 一樣大，甚至更大；3σ 下限最多變動 1.7 counts/s。論文給的約 6 counts/s 位於這些範圍的上緣，所以下限不同並不表示方法不同。
原因是光子雜訊：移動半個 bin，每個 bin 就換掉一半的光子（習題 4），而 EMD 是非線性的，會跟著新的極值走。

實務上有兩個結論：引用門檻時要連同分 bin 的方式一起說明；把各起點的結果平均，不需要更多資料就能讓頻率與 periodogram 的差距縮小 21 到 30%。

## 9. 再度出現的振盪

Obs1 在 burst 後 20.6 ks、Obs4 在 burst 後約 25 ks，功率再度上升，而且兩次觀測都在 QPO 仍存在時結束。論文沒有列出這兩段。Obs4 在 37.3 ks 之前有許多遙測中斷，所以區段從那裡開始，
QPO 可能更早就回來了。

這時的頻率是 9 到 10 mHz，高於 burst 前大部分的時間，原來的做法因此失效：用 10 次 sifting 時，它落在 c5 與 c6 之間，QPO 被拆開。所以要重新選設定，依據是**注入測試**，而不是與資料的吻合程度：

| 偏差／rms 誤差 (mHz) | Obs1 後段 | Obs4 後段 |
|---|---|---|
| 10 次 sifting，雜訊 0.2 | −1.17 / 2.05 | −0.79 / 1.71 |
| 預設準則，雜訊 0.2 | −0.57 / 1.86 | −0.29 / 1.34 |
| 預設準則，雜訊 1.0 | −0.05 / 1.04 | +0.05 / 0.99 |

後段採用最後一種設定；為了公平比較，burst 前的區段也用它重做一次。

| 預設準則，雜訊 1.0，重複 1000 次 | Obs1 | Obs1 後段 | Obs4 | Obs4 後段 |
|---|---|---|---|---|
| 區段 (s) | 0-5420 | 26 065-30 635 | 0-11 949 | 37 305-40 834 |
| periodogram 最高功率 | 60 | 85 | 72 | 37 |
| 頻率中位數，HHT／periodogram (mHz) | 9.15 / 9.05 | 9.72 / 10.06 | 7.61 / 7.00 | 9.27 / 9.40 |
| 振幅 (counts/s) | 8.7 | 8.0 | 9.6 | 7.1 |
| Poisson 雜訊：平均振幅、95% 水準 | 3.0、6.0 | 3.1、5.7 | 2.5、4.5 | 3.3、6.0 |
| QPO 高於 95% 水準的時間 | 85% | 71% | 96% | 66% |
| 摺疊輪廓的峰谷差 | 23.7 | 23.2 | 26.0 | 20.3 |

![burst 之前與安靜期之後的摺疊輪廓](figures/real_qpo_late.png)

後段的振盪有同樣的不對稱輪廓與相近的振幅，所以是同一種 QPO。burst 後約 20 ks 才回來，符合「燃料層要先重新累積，才會有下一次 burst」的圖像。但只有兩個例子，而且都沒有觀測到後續的 burst，不足以證明這一點。

## 10. 結論

| 結果 | 判斷 |
|---|---|
| 有沒有振盪、在什麼時候 | 由 periodogram 得知，毫無疑問 |
| 頻率在數千秒間的漂移 | 由 periodogram 得知，HHT 平均後也看得到 |
| 單一樣本的頻率 | ±1.2 到 1.6 mHz，不論各次重複的 scatter 是多少 |
| 相位與摺疊輪廓 | 可靠；這是 HHT 帶來的新東西 |
| IMF 的編號、3σ 下限 | 取決於停止準則與分 bin 的方式 |

用在其他光源時的檢查清單：先用 periodogram 找到訊號；用注入測試確認它穩穩落在一個 IMF 裡；從模擬的雜訊定門檻；從注入測試定誤差；移動 bin 再看一次。

### 限制

論文的外加雜訊、抽樣組數與停止準則未知，所用的程式也與這裡不同。虛無假設只有 Poisson 雜訊與每次觀測的一段安靜資料，沒有 red noise 模型。質心修正沒有計入衛星軌道。
論文接著在每個相位 bin 擬合 X-ray 能譜；那需要 XMM-Newton 的軟體與一次背景觀測，這裡沒有做。

## 11. 習題

1. Obs4 的修正量在 40.8 ks 中變化 −3.4 s。這會讓 8 mHz 的頻率改變多少？衛星軌道的 0.4 s 是一個週期的多少？
2. 振幅為 $`A`$ 的正弦波，在變異數為 $`s^2`$ 的 $`n`$ 個樣本中，Lomb-Scargle 功率約為 $`nA^2/(4s^2)`$。用 Obs1（41）與 Obs4（46）的功率中位數估計振幅，並與第 5 節比較。
3. 依 $`3\cdot2^{k-1}`$ 個 bin 的規則，c5 在 15.6 mHz，c6 在 7.8 mHz。10 mHz 的 QPO 落在哪兩個成分之間？為什麼預設的停止準則會把 Obs1 的 QPO 放在 c5？
4. 把 bin 移動 $`s`$ 個 bin（$`s`$ 為分數）。對 Poisson 雜訊而言，兩條 light curve 的相關係數是多少？差的 rms 是多少？
5. 用樣本數估計 Obs1 與 Obs2 每個相位 bin 的誤差。為什麼圖中的誤差稍大？
6. 第 4 節的下限讓 94 到 100% 的純雜訊通過。為什麼把重複次數從 100 增加到 1000 也沒有幫助？

## 12. 解答

**習題 1。** 週期的相對變化是 $`-3.4/40837=-8.4\times10^{-5}`$，所以 8 mHz 變成 8.0007 mHz，約為單一樣本誤差的千分之一以下。0.4 s 是 125 s 週期的 0.32%，而一個相位 bin 是 5%。

**習題 2。** $`A=\sqrt{4s^2P/n}`$，$`n=847`$。Obs1 的 $`s^2=390`$，得 8.7 counts/s；Obs4 的 $`s^2=412`$，得 9.5 counts/s。兩者都與 IMF 的平均振幅 8.7 與 9.5 相符。雜訊在某個頻率達到功率 9
的機率是 $`1.2\times10^{-4}`$，而安靜資料各有 26 到 179 個互相重疊的 window，最高達到 7 到 9。

**習題 3。** 在 c5（15.6）與 c6（7.8 mHz）之間，較接近 c6。對 Obs1 做一次 CEEMD，10 次 sifting 時 c4 到 c7 的過零頻率為 35.9、18.2、8.2、4.6 mHz，預設準則則為 19.6、8.8、4.2、1.9 mHz。
預設準則在 Obs1 的一次 EMD 中，每個 IMF 只做 2 到 4 次 sifting，相鄰 IMF 相隔較遠（2.1 到 2.5 倍，10 次時為 1.8 到 2.2 倍），所以第五個就已經到了 QPO 的頻率。

**習題 4。** 兩個 bin 共用比例為 $`1-s`$ 的光子，所以雜訊的相關係數是 $`1-s`$。令 $`\sigma`$ 為一個 bin 的標準差，差的 rms 是 $`\sigma\sqrt{2s}`$。在 Obs1 的安靜資料上，$`s`$ 為 1/6、3/6、5/6 時 rms 是
10.2、17.8、22.9 counts/s（預期 10.1、17.5、22.6）。相關係數是 0.88、0.65、0.42，高於預期的 0.83、0.50、0.17，因為光源本身的緩慢變化在兩條 light curve 中是相同的。

**習題 5。** Obs1 每個 bin 有 203 個樣本，Obs2 有 613 個，所以 Poisson 雜訊給出 $`17.6/\sqrt{203}=1.24`$ 與 $`20.3/\sqrt{613}=0.82`$ counts/s。圖中是 1.4 與 1.0：有些樣本低於門檻而沒有使用，
而且每個週期的振盪不盡相同，也增加了 bin 內的離散。

**習題 6。** 重複更多次，平均與 scatter 的估計會更準，但 scatter 不會變小。不論是雜訊還是訊號，外加雜訊都已在多組抽樣中平均掉，對 IMF 的改變不大。所以不論振幅是多少，下限總是低於典型的振幅。

## 13. 參考文獻

* Hsieh, H.-E. & Chou, Y. (2020), *Phase-resolved analyses of mHz quasi-periodic oscillations in 4U 1636-53 using Hilbert-Huang transform*, ApJ,
  [arXiv:2008.09321](https://arxiv.org/abs/2008.09321)。第 4 節的做法。
* Huang, N. E. et al. (2009), *On instantaneous frequency*, Adv. Adapt. Data Anal. 1, 177。normalised Hilbert transform。
* Scargle, J. D. (1982), *Studies in astronomical time series analysis. II*, ApJ 263, 835。第 3 節的 periodogram。
* Su, Y.-H., Chou, Y., Hu, C.-P. & Yang, T.-C. (2015), *Characterizing intermittency of 4-Hz quasi-periodic oscillation in XTE J1550-564 using
  Hilbert-Huang transform*, ApJ 815, 74, [arXiv:1510.09122](https://arxiv.org/abs/1510.09122)。信賴下限。
* Yeh, J.-R., Shieh, J.-S. & Huang, N. E. (2010), *Complementary ensemble empirical mode decomposition*, Adv. Adapt. Data Anal. 2, 135。
