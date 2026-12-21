# Wavelet Analysis：跟著頻率走的 window

[English](wavelet_analysis.md)

[short-time Fourier transform](fourier_analysis.zh-TW.md) 對每個頻率都透過同一個 window 看訊號，uncertainty principle 於是迫使時間解析度與頻率解析度之間只能有一個折衷。wavelet transform 讓 window 隨頻率而變。這份教材用 Morlet wavelet 推導 continuous transform，說明它的解析度是多少，以及它在哪裡不再夠用。[比較](fourier_wavelet_hht.zh-TW.md)把它與 Fourier 和 HHT 放在一起看。

圖由 [demo_wavelet.py](demo_wavelet.py) 產生，transform 的程式碼在 [_tfr.py](_tfr.py)，解答中的數字由 [solutions/wavelet_analysis.py](solutions/wavelet_analysis.py) 產生。

## 1. 動機

訊號中常同時有持續很久的慢速振盪，與短暫發生的快速事件。要分辨兩個頻率相近的慢速振盪，需要長的 window；要在時間上定位一個快速的 click，需要短的 window。固定的 window 只能顧到其中一個。解法是低頻用長 window、高頻用短 window：形狀相同，只是伸縮。

## 2. 方法的步驟

先不談定義，這一節只用乘法與加法說明 transform 做了什麼。

**先說清楚符號。** $`t`$ 是訊號自己的時間軸，單位秒。$`\tau`$（tau）表示**在哪裡量**：把 packet 的正中央放在訊號時間軸的哪一個時間點。
「$`\tau=10`$ s」就是把 packet 壓在訊號 10 s 的位置，只有 10 s 附近的資料參與。改變 $`\tau`$ 就是讓 packet 沿著時間軸平移，
像移動游標；它是時間上的位置，與訊號的頻率無關。**scale** $`s`$ 表示 packet **有多大**（$`s`$ 越大，packet 越長、越慢），
它與頻率的關係是 $`s=\omega_0/(2\pi f)`$，所以「1 Hz 的 wavelet」就是調成 1 Hz 振盪的 packet。

**一次量測，三個動作。** 取一個短的 wave packet，也就是 wavelet：在鐘形 envelope 下的幾個振盪。

1. 把它的中央放在訊號的時間 $`\tau`$ 處。
2. 在每個時刻，把訊號的值乘上 packet 的值（packet 離 $`\tau`$ 遠時幾乎是 0，所以只有 $`\tau`$ 附近的部分有作用）。
3. 把所有乘積加起來。這個和是一個數字，一個 **coefficient**。

![用 1 Hz wavelet 在 tau = 10 s 對四種訊號做同一次量測：wavelet 疊在訊號上，以及兩者的乘積](figures/wavelet_one.png)

圖中對四種訊號做這件事。上排是訊號（灰）與 packet（藍，目前只畫實部），下排是兩者的乘積，正的是綠色、負的是紅色；
總和就是綠色面積減去紅色面積，把這個和記為 $`a`$。

- **訊號的振盪與 packet 相似**（1 Hz，波峰與 packet 的波峰對齊）：packet 為正的地方訊號為正，packet 為負的地方訊號為負，
  所以每個乘積都是正的，和很大，$`a=0.9414`$。
- **訊號比較快**（3 Hz）：訊號在 packet 的每一個波瓣內變號好幾次，綠色與紅色面積一樣多而互相抵消，$`a=0.0000`$。
  比較慢的訊號也以同樣方式抵消。
- **訊號是常數**：packet 的正面積與負面積一樣多（平均為零），乘積因此抵消，$`a=3\times10^{-8}`$。
- **訊號是 1 Hz，但晚了四分之一週期**（sine 而不是 cosine）：波峰沒有對齊，與 cosine packet 的和又是 $`a=0.0000`$，
  雖然這個振盪確實存在。這就是為什麼接著要用第二個、移了四分之一週期的 packet。

所以一個 coefficient 回答一個問題：*在 $`\tau`$ 附近，訊號含有多少這種振盪？*

**是兩個數字，不是一個。** Morlet wavelet 是複數：cosine packet（實部）與 sine packet（虛部）。coefficient 因此是複數，
$`W=a+ib`$，$`a`$ 是與 cosine packet 的吻合度，$`b`$ 是與 sine packet 的吻合度。模 $`|W|=\sqrt{a^2+b^2}`$ 是這種振盪的量，
與相位無關；$`W`$ 的幅角是相位。只用實數 wavelet 的話，答案會隨訊號的波峰經過 packet 的波峰而起伏（圖中第四個訊號 sine 是 $`a=0`$、$`b=-0.9414`$：吻合全都在 sine packet 裡）。
對 $`x(t)=\cos2\pi t`$ 與 1 Hz 的 wavelet（scale 0.9549 s），以 100 Hz 網格上的和依定義計算：

| $`\tau`$ | 10 s | 10.25 s | 10.5 s | 10.75 s |
|---|---|---|---|---|
| $`W`$ | $`+0.9414`$ | $`+0.9414\,i`$ | $`-0.9414`$ | $`-0.9414\,i`$ |
| 實部 | $`+0.9414`$ | 0 | $`-0.9414`$ | 0 |
| 模 $`\|W\|`$ | 0.9414 | 0.9414 | 0.9414 | 0.9414 |

單看實部會起伏，而且每個週期有兩次為零；模則是穩定的，$`W`$ 的相位每四分之一週期前進四分之一圈，也就是頻率 1 Hz 的 tone。
0.9414 是 $`\sqrt2\,\pi^{1/4}/2`$：wavelet 頻率響應的峰值，再乘以二分之一，因為 cosine 是複數 tone 的一半。

**頻率是怎麼來的。** wavelet 並不「量」頻率，而是「帶有」一個頻率。scale 為 $`s`$ 的 packet 以固定的速率振盪，
$`f=\omega_0/(2\pi s)`$（「1 Hz 的 wavelet」每秒振盪一次），coefficient 只說明訊號與*這個*振盪吻合得多好。
訊號的頻率是從**吻合得最好的那個 wavelet 的標籤**讀出來的，就像拿一組音叉去試一個聲音，看哪一支會共鳴。

![同一個 1 Hz cosine，在 tau = 10 s 用 0.5、1、2、4 Hz 的 wavelet 去試：wavelet 疊在訊號上，以及兩者的乘積](figures/wavelet_bank.png)

圖中對同一個 1 Hz cosine，在 $`\tau=10`$ s 試了 0.5、1、2、4 Hz 的 wavelet。（packet 畫成同樣的高度；
coefficient 還多了第 3 節的因子 $`1/s`$。）模分別是 $`7\times10^{-8}`$、0.9414、0.0105 與 $`4\times10^{-5}`$。
比訊號慢的 packet（0.5 Hz）發現訊號在它的每個波瓣內變號，乘積互相抵消。比訊號快的 packet（2 Hz、4 Hz）很短，
訊號在它的範圍內變化很小，近似常數，而常數會抵消，因為 packet 的平均為零（常數訊號配 1 Hz wavelet 是 $`2.9\times10^{-8}`$）。
只有 1 Hz 的 packet 吻合，所以最大的模屬於 1 Hz 的 wavelet，讀出的結果是：*10 s 附近，訊號以約 1 Hz 振盪。*

在每個 $`\tau`$、對整排 wavelet 頻率都這樣做，結果就是 $`|W|`$ 對時間與頻率的函數；每個時間的頻率就是最大 $`|W|`$ 所在的頻率（第 9 節）。
這個讀法的精確度有限，因為 wavelet 對它自己頻率附近的頻率也會有一點回應，範圍是第 5 節的寬度 $`\sigma_f`$。
所以這裡的「頻率」是指最吻合的 wavelet 的頻率，是試出來的標籤，不像 HHT 是相位的導數。
transform 就是這樣區分頻率：每個 wavelet 是只讓一個頻帶通過的 filter。

**滑動，再改變大小。** 在每個 $`\tau`$ 重複這個量測：coefficient 的序列是這個 wavelet 的曲線 $`|W(\tau)|`$，訊號含有該振盪處高、其他處低。
接著把 wavelet 拉伸（較大的 **scale** $`s`$ 是較慢、較長的 packet），再重複一次，把各條曲線疊成影像的列，每個頻率一列。這個影像就是 **scalogram**。

![1 Hz 與 4 Hz 的 wavelet、由 1 Hz 變成 4 Hz 的訊號、兩列 coefficient，以及疊起來的各列](figures/wavelet_how.png)

圖中的訊號前 10 s 是 1 Hz，之後是 4 Hz。1 Hz wavelet（藍）在前半段的模高、後半段低；4 Hz wavelet（紅）相反。
轉換是漸變的，因為 wavelet 有寬度，這是第 5 節的主題。在紀錄的兩端，wavelet 超出了紀錄（第 8 節）。

**完整的演算法**，對取樣頻率 $`f_s`$ 的訊號：

1. 選擇要看的頻率 $`f_1,\dots,f_M`$（常以等比間隔）與參數 $`\omega_0`$；
2. 對每個 $`f_m`$ 計算 scale $`s_m=\omega_0/(2\pi f_m)`$，並取樣 wavelet $`\psi^{*}(t/s_m)/s_m`$；
3. 沿著訊號滑動，在每個 $`\tau`$ 相乘再相加（一個 convolution）：這是 $`W`$ 的第 $`m`$ 列；
4. 把 $`|W|`$ 顯示成時間對頻率的影像。

第 3 步對每個 wavelet 取樣點與每個 $`\tau`$ 要做一次乘加；第 6 節說明 FFT 如何更快做到。
同一個 coefficient 用 FFT 的方式與用本節的和計算，六位數都相同。

## 3. Continuous wavelet transform

取一個函數 $`\psi(u)`$，稱為 **mother wavelet**，平均值為零，並集中在 $`u=0`$ 附近。以 scale $`s>0`$ 伸縮、再移到時間 $`\tau`$，定義

```math
W(s,\tau)=\int_{-\infty}^{\infty}x(t)\,\frac1s\,\psi^{*}\!\Big(\frac{t-\tau}{s}\Big)\,dt ,
```

也就是訊號與經過伸縮和平移的 wavelet 之間的 correlation。因子 $`1/s`$ 是下面選定的 normalisation。函數 $`\psi`$ 必須是 **admissible**，
$`\int|\Psi(\omega)|^2/|\omega|\,d\omega<\infty`$（$`\Psi`$ 為其 Fourier transform），這要求
$`\Psi(0)=0`$，即平均值為零。如此訊號就能由它的 transform 還原（Grossmann 與 Morlet，
1984），因此沒有資訊流失。

**為什麼可以用 wave packet 描述訊號。** Fourier transform 把訊號寫成許多 sinusoid 之和，每個 sinusoid 都無限延續，
所以它只說明有哪些頻率，沒有說明何時出現。wave packet 是平滑地開始與結束的 sinusoid（鐘形 envelope），
因此它不但有頻率，也有位置。訊號可以寫成這種 packet 之和，有兩個理由。

1. *$`W`$ 的每一列，是訊號透過一個頻帶看到的樣子。* scale 為 $`s`$ 的 wavelet，其 Fourier transform 是圍繞某個頻率 $`f`$
   的一個峰（第 4 節），與訊號的 transform 相乘後，只留下訊號在 $`f`$ 附近的部分（而且只有正頻率，所以 $`W`$ 是複數）。
   $`W`$ 的第 $`s`$ 列就是訊號的這一部分：一個在 $`f`$ 附近、振幅與相位隨 $`\tau`$ 緩慢變化的振盪。這樣的振盪，
   就是許多在相繼 $`\tau`$ 處互相重疊的 packet 排成的一串。
2. *這些頻帶涵蓋所有頻率。* 在等比的頻率網格上，各個峰互相重疊，其總和幾乎是常數，所以把各列加起來，就把整個頻譜加回來，
   而且每個頻率的係數都是同一個 $`C`$。訊號因此等於各列之和除以 $`C`$ 再取實部的兩倍（乘以 2 是補回遺失的負頻率；
   $`C=\sqrt{2\pi}\sum_m\Psi(s_m\omega)`$，計算見 [_tfr.py](_tfr.py) 的 `rebuild`）。

![由 1 Hz 純音、4 Hz 的 burst 與一個短脈衝組成的訊號、其中三列，以及 82 列的總和](figures/wavelet_rebuild.png)

圖中就是這樣做的。訊號是一個 1 Hz 純音、20 s 附近一個平滑的 4 Hz burst，以及 8 s 處的短脈衝。1 Hz 那一列（藍）
含有純音，4 Hz 那一列（紅）含有 burst，各在它出現的時間；脈衝分散在好幾列，
在每一列都只短暫出現。從 0.25 到 15 Hz、以 5 % 為間隔的 82 列之和，在 3 s 到 37 s 之間與訊號相差 0.0011（rms），
訊號本身的 rms 是 0.743（最大差是 0.0033）。所以 packet 的描述沒有損失任何東西：它只是把座標從時間 $`t`$
換成（時間 $`\tau`$，頻率 $`f`$）這一對。

這帶來三個限制。packet 的平均為零，所以無法用它們組出常數：訊號加上 1 之後，重建出的平均是 0.0008 而不是 1
（第 10 節的離散 transform 另外加上 scaling function 來處理平均）。只有網格範圍內的頻率會被重建。而且這個描述是
*冗餘的*：82 列的數字量是訊號的 82 倍，相鄰的 packet 互相重疊，帶有相同的資訊。第 10 節的 Haar transform 就是沒有冗餘的版本。

## 4. Morlet wavelet 與 scale 的意義

這裡使用的 wavelet 是 Gaussian 下的複數正弦波：

```math
\psi(u)=\pi^{-1/4}\,e^{i\omega_0 u}\,e^{-u^2/2},\qquad
\Psi(\omega)=\sqrt2\,\pi^{1/4}\,e^{-(\omega-\omega_0)^2/2}\quad(\text{up to a negligible part at }\omega<0).
```

它的平均值為 $`\Psi(0)\propto e^{-\omega_0^2/2}`$，$`\omega_0=6`$ 時是峰值的 $`1.5\times10^{-8}`$：在任何實用情況下都是 admissible。scale 為 $`s`$ 的 wavelet 其 transform 是
$`\Psi(s\omega)`$，一個以 $`\omega=\omega_0/s`$ 為中心的突起，所以 **scale 對應於頻率**

```math
f=\frac{\omega_0}{2\pi s},\qquad s=\frac{\omega_0}{2\pi f}.
```

$`\omega_0=6`$ 時，0.5、1、2 與 4 Hz 對應的 scale 為 1.910、0.955、0.477 與 0.239 s，各自的 frequency response 恰好在這些頻率達到峰值（習題 1）。

![Morlet wavelet 在中心頻率 0.5、1 與 2 Hz 時的形狀，以及它的 frequency response](figures/wavelet_morlet.png)

## 5. 解析度

$`\psi(t/s)/s`$ 的模平方是一個 Gaussian $`\propto e^{-t^2/s^2}`$，標準差為
$`\sigma_t=s/\sqrt2`$，而 $`|\Psi(s\omega)|^2`$ 是 $`\omega`$ 上的 Gaussian，繞其中心的標準差為
$`\sigma_\omega=1/(\sqrt2\,s)`$。改寫成使用該 wavelet 的頻率 $`f`$，

```math
\sigma_t=\frac{\omega_0}{2\sqrt2\,\pi f},\qquad
\sigma_f=\frac{\sigma_\omega}{2\pi}=\frac{f}{\sqrt2\,\omega_0},\qquad
\frac{\sigma_f}{f}=\frac1{\sqrt2\,\omega_0}=0.1179\ \ (\omega_0=6).
```

乘積 $`2\pi\sigma_t\sigma_f=\sigma_t\sigma_\omega=\tfrac12`$，是 [uncertainty principle](fourier_analysis.zh-TW.md) 的最小值。隨頻率改變的是方框的形狀：

| 頻率 | 0.5 Hz | 1 Hz | 2 Hz | 4 Hz | 8 Hz |
|---|---|---|---|---|---|
| 時間展開 $`\sigma_t`$ | 1.351 s | 0.675 s | 0.338 s | 0.169 s | 0.084 s |
| 頻率展開 $`\sigma_f`$ | 0.059 Hz | 0.118 Hz | 0.236 Hz | 0.471 Hz | 0.943 Hz |
| $`\sigma_f/f`$ | 0.118 | 0.118 | 0.118 | 0.118 | 0.118 |

相對的頻率解析度在每個頻率都相同，也就是 **constant-Q** 分析，其中
$`Q=f/\sigma_f=\sqrt2\,\omega_0=8.5`$。低頻在頻率上解析得細、在時間上解析得粗；高頻則相反。較大的 $`\omega_0`$ 在每個頻率都給出較細的頻率解析度與較粗的時間解析度。

**與加窗的 Fourier transform 比較。**「切出一個 window 再做 FFT」是 short-time Fourier transform 的計算方式，
但它算出來的是與一個 packet 的內積：

```math
S(\tau,f)=\int x(t)\,w(t-\tau)\,e^{-i2\pi ft}\,dt=\int x(t)\,\overline{\big[w(t-\tau)\,e^{i2\pi ft}\big]}\,dt ,
```

括號中的核，也就是 window $`w`$ 乘上要檢驗頻率的 sinusoid，就是一個 wave packet（Gabor atom）。所以量測的動作與第 2 節相同：
把 packet 放在 $`\tau`$，與訊號相乘，再相加；這個和就是 coefficient，之後不會再對它做任何 transform
（`tests/test_tfr.py` 檢驗了 [_tfr.py](_tfr.py) 的 STFT 的一個值就等於這個和）。差別在於 packet 如何隨頻率改變。
STFT 的 window $`w`$ 長度固定，只有裡面的振盪改變，所以高頻時 window 內有很多個振盪，低頻時不到一個。
wavelet transform 則讓 envelope 與振盪一起伸縮，所以 packet 內的振盪個數在每個頻率都相同。
對 Gaussian window，兩者在某一個頻率上的核相同；差別只在 window 是否隨頻率改變。

| | 加窗 Fourier（STFT） | wavelet（Morlet） |
|---|---|---|
| window 長度 | 所有頻率共用一個值 | $`\propto1/f`$ |
| window 內的振盪個數 | 高頻很多、低頻很少 | 每個頻率都相同 |
| 時間展開 $`\sigma_t`$ | 每個頻率都相同（1 s 的 window 在 1、2、4、8 Hz 都是 0.140 s） | 1、2、4、8 Hz 為 0.675、0.338、0.169、0.084 s |
| 頻率展開 $`\sigma_f`$ | 每個頻率都相同 | $`\propto f`$，$`\sigma_f/f`$ 為常數 |
| 解析度的方框 | 各處形狀相同 | 形狀隨 $`f`$ 改變，面積維持最小值 |
| 必須選擇的東西 | window 長度，一次決定所有頻率 | $`\omega_0`$，也就是 packet 的形狀 |

結果是 STFT 必須妥協。短到能跟上快速變化的 window，無法在頻率上分開緩慢的振盪；長到能分開它們的 window，
又會把快速變化抹平。wavelet transform 則在每個頻率各自做這個妥協：振盪慢的地方頻率解析度細，振盪快的地方時間解析度細。
對於同時含有緩慢振盪與短暫事件的訊號，這是自然的選擇。兩種方法都不會順應資料，都是對訊號 linear 的；
在相同訊號上的比較見 [fourier_wavelet_hht.zh-TW.md](fourier_wavelet_hht.zh-TW.md)。

## 6. 用 FFT 計算

這個 transform 是一個 convolution，而 Fourier transform 把 convolution 變成乘積
（[性質](fourier_analysis.zh-TW.md)）。所以對每個 scale，

```math
W(s,\cdot)=\mathcal F^{-1}\Big[X(\omega)\,\Psi(s\omega)\Big],
```

其中 $`X`$ 是訊號的 transform，只需計算一次。[_tfr.py](_tfr.py) 中的 `cwt` 對一串頻率這樣做；成本是每個頻率一次 inverse FFT。

**一個會改變答案的細節：normalisation。** 假設把 wavelet 乘上 $`\sqrt s`$
（使每個 scale 的能量相同），而不是照原樣使用。角頻率為 $`\omega_t`$ 的純音接著給出 $`|W|\propto\sqrt s\,e^{-(s\omega_t-\omega_0)^2/2}`$，它不再在 $`s=\omega_0/\omega_t`$ 處最大。令 $`u=s\omega_t/\omega_0`$（$`u=1`$ 是預期的 scale）；$`\tfrac12\ln u-\tfrac12\omega_0^2(u-1)^2`$ 的最大值滿足 $`u(u-1)=1/(2\omega_0^2)=0.0139`$，所以 $`u=\bigl(1+\sqrt{1+2/\omega_0^2}\bigr)/2=1.0137`$，
ridge 落在 $`0.9865f`$，$`\omega_0=6`$ 時偏低 1.35 %：在 3 Hz 處是 0.041 Hz。程式碼使用沒有 $`\sqrt s`$ 因子的 transform，此時純音在每個 scale 給出相同的峰值，ridge 就在
$`f`$。

## 7. 一個例子

訊號是一個 1 Hz 純音、一個振幅為一半的 6 Hz 純音，以及在 10 s 處的 click（寬 0.01 s 的 Gaussian pulse）。圖中顯示兩張 spectrogram 與 wavelet transform。

![1 Hz 與 6 Hz 純音加上一個 click，分別由兩種 STFT window 與 wavelet transform 呈現](figures/wavelet_scalogram.png)

用 0.25 s 的 window 時，click 是一條細的垂直線，純音則是模糊的；用 4 s 的 window 時，純音是細線，click 則在數秒內被抹開。wavelet transform 兩者都顯示出來：純音是線（1 Hz 那條在對數軸上較細），click 是一個往高頻變窄的尖峰。以數字來說，對 10 s 處單位 sample 的 response，其時間標準差為

| | 1 Hz | 2 Hz | 4 Hz | 8 Hz |
|---|---|---|---|---|
| Morlet wavelet | 0.675 s | 0.338 s | 0.169 s | 0.084 s |

而 STFT 在 4 Hz 時，0.25 s 的 window 為 0.034 s，1 s 為 0.140 s，4 s 為 0.564 s：每個頻率都相同（習題 3）。wavelet 的 response 正比於 $`1/f`$，如第 5 節的表。

## 8. 紀錄的邊緣

靠近紀錄末端的 wavelet 有一部分在紀錄之外。若假設資料在外面為零，這裡的 transform 就太小。對 30 s 資料中 1.37 Hz（scale 0.697 s）的單位純音，以零填補，$`|W|`$ 相對於中間值的大小為

| 離起點的距離 | 0 s | 0.25 s | 0.5 s | 1 s | 1.5 s | 2 s | 3 s |
|---|---|---|---|---|---|---|---|
| $`\|W\|`$ 相對於中間 | 0.507 | 0.645 | 0.767 | 0.925 | 0.984 | 0.998 | 1.000 |

在邊緣它只有正確值的一半，並在約三個 scale 之內恢復。這個問題要緊的區域，大小隨 scale 增加，稱為 **cone of influence**。其他填補方式（FFT 預設的 circular，或 reflection）會在邊緣產生不同的 artefact。

## 9. 從 transform 讀出頻率

**ridge**，即每個時間 $`|W|`$ 最大處的 scale，給出頻率估計。除非把最大值再做精細化，否則估計值受限於頻率網格：[_tfr.py](_tfr.py) 中的 `ridge` 通過最大值與其兩個鄰點擬合一條拋物線。沒有這一步，RMS 誤差是網格間距除以 $`\sqrt{12}`$（誤差本身最大可達間距的一半），這是計算的 artefact，不是方法的問題。無論如何精細化，ridge 回答的都是最吻合的 wavelet 的頻率，在頻率上展開 $`\sigma_f`$、在時間上展開 $`\sigma_t`$。變化比這更快的頻率會被平均掉。

## 10. Discrete wavelet 與 multiresolution

continuous transform 是冗餘的：相鄰的 scale 與時間帶有重疊的資訊。只有對專為在這個網格上正交歸一（orthonormal）而建構的 wavelet（Haar、Daubechies），選擇 scale $`2^j`$ 與平移 $`k2^j`$
才會得到非冗餘、可在 $`O(N)`$ 次運算內算出的 transform；把 Morlet transform 取樣在同一個網格上並不會得到 orthonormal basis。最簡單的是 **Haar** transform。一步中，把每對 sample 換成它們的平均與差，兩者都除以 $`\sqrt2`$：

```math
a_k=\frac{x_{2k}+x_{2k+1}}{\sqrt2},\qquad d_k=\frac{x_{2k}-x_{2k+1}}{\sqrt2}.
```

對平均重複這個步驟，得到 scale 2、4、8、… 的 detail，以及最後一個粗的平均。這個運算是 orthonormal：對 64 個隨機 sample，訊號與其係數的能量為
53.51425124636668 與 53.51425124636667，由係數重建會把訊號還原到 $`9\times10^{-16}`$ 以內。訊號中的一個 step 在每一層只影響一個 detail 係數：對 64 個 sample 中位於第 20 與第 21 個 sample 之間的 step，在有 32、16 與 8 個係數的各層中各有一個非零的 detail 係數。

![含雜訊 step 的 Haar detail](figures/wavelet_haar.png)

這是壓縮與 thresholding 去雜訊的基礎（Daubechies，1992；Mallat，2008）。Haar wavelet 是不連續的；也有較平滑的族（Daubechies、symlets），結構相同。

## 11. wavelet 沒有改變的事

* **這個 transform 是 linear 的**：和的 transform 等於 transform 的和。這是優點（成分之間不互相作用），也是限制：被扭曲的波由它的基頻與 harmonics 描述，各在自己的頻帶中，與 Fourier transform 相同（見[比較](fourier_wavelet_hht.zh-TW.md)）。
* **基底是事先選定的。** Morlet wavelet 的寬度 $`\omega_0`$ 是一個選擇，mother wavelet 本身也是。不是資料在選。
* **解析度的乘積至少是 1/2。** wavelet 隨頻率改變方框的形狀，不改變它的面積。

## 12. 習題

1. 對 $`\omega_0=6`$，求 0.5、1、2 與 4 Hz 的 scale，並以數值檢查該 scale 的 wavelet 的 frequency response 在該頻率達到峰值。
2. 量測 0.5、1、2、4 與 8 Hz 的 wavelet 的 $`\sigma_t`$ 與 $`\sigma_f`$，並檢查第 5 節的公式。
3. 比較 wavelet transform 在 1、2、4 與 8 Hz 對 click 的 response 的時間展開，以及 STFT 在 4 Hz 使用 0.25、1 與 4 s 的 window 時的情形，還有 1 s 的 window 在這四個頻率的情形。
4. 對 64 個隨機 sample 驗證 Haar transform 保持能量且完全可逆，並數出一個 step 產生的非零 detail 係數。
5. 量測一個 1.37 Hz 純音在 30 s 資料中的邊緣效應，資料兩側各以 10 s 的零填補。
6. 對 $`x(t)=\cos2\pi t`$，直接依定義（對取樣後的訊號求和）計算 1 Hz wavelet 在 $`\tau=10,10.25,10.5,10.75`$ s 的 coefficient，
   以及 0.5、1、2、4 Hz 的 wavelet 在 $`\tau=15`$ s 的模，並與 FFT 的計算比較。
7. 把第 3 節訊號的複數 transform 的各列（0.25 到 15 Hz、以 5 % 為間隔的 82 個頻率）相加，除以 $`C`$，取實部的兩倍，
   量測它與訊號的差。再對加上 1 的訊號重做一次。

## 13. 解答

數字來自 [solutions/wavelet_analysis.py](solutions/wavelet_analysis.py)。

**習題 1。** $`s=\omega_0/(2\pi f)`$ 為 1.9099、0.9549、0.4775 與 0.2387 s；response 的峰值在 0.5000、1.0000、2.0000 與 4.0000 Hz。

**習題 2。** 第 5 節的表。每個頻率都是 $`2\pi\sigma_t\sigma_f=0.5000`$，且
$`\sigma_f/f=0.1179=1/(\sqrt2\cdot6)`$。

**習題 3。** Wavelet：1、2、4 與 8 Hz 時為 0.675、0.338、0.169 與 0.084 s，頻率加倍時減半。STFT 在 4 Hz：0.25、1 與 4 s 的 window 分別為 0.034、0.140 與 0.564 s。1 s 的 window 在 1、2、4 與 8 Hz 的展開都是 0.140 s。

**習題 4。** 兩個能量在所示最後一位數都一致，最大的重建誤差是
$`8.9\times10^{-16}`$，一個 step 在三層的每一層各給出一個非零的 detail 係數。

**習題 5。** 第 8 節的表；scale 是 0.697 s，振幅在 2 s 之後（約三個 scale）已恢復到
0.2 % 以內。

**習題 6。** 第 2 節的表：四個時間的 $`|W|=0.9414`$，$`W`$ 依序為
$`+0.9414,\ +0.9414i,\ -0.9414,\ -0.9414i`$；其他 wavelet 為 $`1.4\times10^{-8}`$、0.9414、0.0105 與 $`3.8\times10^{-5}`$。
FFT 的計算對 1 Hz 與 2 Hz wavelet 得 0.941396 與 0.010458，與求和的六位數相同。對圖中四個訊號在 $`\tau=10`$ s 的 $`(a,b)`$：1 Hz cosine 是 $`(+0.9414,0)`$，3 Hz cosine 是 $`(0,0)`$，常數是 $`(0,0)`$，1 Hz sine 是 $`(0,-0.9414)`$。

**習題 7。** 各列之和在 3 s 到 37 s 之間與訊號相差 0.0011（rms；訊號的 rms 是 0.7428，最大差是 0.0033）。加上 1 之後，
訊號的平均是 1.000，重建出的平均是 0.0008：常數遺失了。

## 14. 參考文獻

* A. Grossmann, J. Morlet, "Decomposition of Hardy functions into square integrable wavelets of constant shape," *SIAM J. Math. Anal.* **15**(4), 723–736 (1984). doi:10.1137/0515056
* I. Daubechies, *Ten Lectures on Wavelets*, CBMS-NSF Regional Conference Series in Applied Mathematics **61**, SIAM (1992). doi:10.1137/1.9781611970104
* S. Mallat, *A Wavelet Tour of Signal Processing: The Sparse Way*, 3rd ed., Academic Press (Elsevier). ISBN 978-0-12-374370-1
