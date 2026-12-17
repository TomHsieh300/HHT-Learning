# Hilbert Spectrum 的發展歷史：從時頻分布到能量–頻率–時間圖

*一份閱讀導引：Hilbert spectrum 從哪裡來、它原本要取代什麼、後來又被如何延伸。
搭配閱讀：[hht_history.zh-TW.md](hht_history.zh-TW.md)（整個方法的歷史）與
[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md)（本 repository 如何計算與測試這張圖）。
English primary version: [hilbert_spectrum_history.md](hilbert_spectrum_history.md)。*

---

## 1. 範圍：談一張圖，而不是整個方法

[hht_history.zh-TW.md](hht_history.zh-TW.md) 追溯整個 Hilbert–Huang transform：
analytic signal、EMD、各種演算法、加入雜訊的變體與競爭方法。
本導引只追溯這條流程的其中一個輸出，也就是 **Hilbert spectrum**：
把能量（或振幅）畫在頻率與時間上的那張圖。要回答的問題是：

* 這張圖原本要解決什麼問題，又是拿來和哪些更早的工具比較；
* 原作者如何定義它，並說它代表什麼；
* 最早的應用（水波）如何使用它；
* 後來的工作補上了什麼，又留下什麼沒解決；
* 本 repository 的 `hilbert_spectrum` 與 `marginal_spectrum` 落在這段歷史的哪裡。

以下內容都是對第 9 節所列論文的改寫。論文沒有說的地方，本導引就明說沒有，而不去填補。

---

## 2. 問題：能量沒有待在物理所在的位置

### 2.1 變形波的 Fourier 圖像

Huang、Shen 與 Long（1999）在回顧的開頭對比了非線性力學的兩種傳統觀點。
第一種是用微擾分析把非線性方程化簡成一串線性方程之和，於是一個波變成基本振盪加上有界的諧波。
他們提出兩點異議：這個做法只適用於弱非線性；而且它給出的解幾乎沒有物理意義，
因為非線性方程的解不應該只是一堆線性方程的解的集合。
第二種是 Poincaré 的觀點，用相空間中的映射描述動力學，但對兩次截面之間的運動著墨不多。

對水波而言，這個異議變得具體。不同頻率的波以不同速度傳播，
所以每個 Fourier 成分都得先被歸類為自由波（遵守頻散關係）或束縛諧波（不遵守），
才能談它如何傳播。他們的結論是：諧波是用來表示變形波形的數學工具，
而不是對某個物理波列的描述。

Huang 等人（2009）從瞬時頻率的角度提出同樣的論點。非線性振盪器（例如 Duffing 方程）
的彈簧常數隨位置改變，因此頻率在單一週期內就會改變。他們稱之為 *intrawave frequency modulation*，
並主張它才是波形變形的物理描述，而 Fourier 諧波只是不允許頻率移動所造成的數學補償。
（[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 第 7 節用單一 IMF 測試了這個對比；
[huang_instantaneous_frequency.zh-TW.md](huang_instantaneous_frequency.zh-TW.md) 整理了 2009 年那篇論文。）

### 2.2 更早的時頻工具被說缺少什麼

兩篇 Huang 論文對 Hilbert spectrum 之前的工具，給出一致的說法。
這是他們的說法，不是中立的綜述。

* **Fourier 分析。** 頻率與振幅在整段紀錄上都是常數，
  所以頻譜只對線性、穩態的資料才有物理意義（Huang 等人 2009）。
* **短時（加窗）Fourier 分析。** 把紀錄切成短片段，頻率可以在整體上變動，
  但 uncertainty principle 限制了頻率在一個視窗內能變多快（Huang 等人 2009）。
  該文提到 Gröchenig 的一個看法：uncertainty principle 使瞬時頻率的概念不可能成立；
  並回應說這個原理束縛的是積分變換，所以靠對相位微分得到的頻率不受它限制。
* **小波分析。** 兩篇論文都把小波譜視為最強的競爭者。1999 年的回顧指出，
  小波比 Fourier 方法改善了時間解析度，但頻率解析度均勻地偏差，
  並用兩個簡單的測試訊號（頻率會改變的正弦波，以及衰減振盪）顯示
  Hilbert 表示在時間與頻率兩方面都更銳利。2009 年的論文補充：
  小波要有精細的頻率解析度就需要含有許多個波，
  所以對非線性資料仍然綁在諧波上。
* **Wigner–Ville distribution。** Huang 等人（2009）把它寫成訊號與自身平移副本乘積的
  Fourier 型變換，並引用 Cohen 的書；他們指出它對時間的邊際分布就是 Fourier 功率譜，
  所以繼承了 Fourier 的缺點。取它的一階矩，每個瞬間只得到一個平均頻率，
  他們認為這對同時有多個成分的訊號（例子是交響樂團）並不合理。
* **由 analytic signal 得到的瞬時頻率。** Hilbert transform 這條路（Gabor、Ville；
  見 [hht_history.zh-TW.md](hht_history.zh-TW.md) 第 2 節）給出逐點變化的頻率，
  但 1999 年的回顧說它一直侷限於窄頻或「單一成分」的資料，
  而在振動與損傷偵測的工作中，還侷限於對零對稱的訊號。對一般資料，必須先做分解。

本導引不細談 Wigner（1932）的原始論文、Cohen 的一般分布類別，或 Gabor 視窗本身，
因為閱讀所依據的來源只是順帶提到它們。Flandrin 自己的網頁（尤其是 EMD 程式碼頁）
也沒有這些分布的內容。若想看這些工具的標準處理，請讀 Cohen 的書（列於第 9 節）。

### 2.3 當時被認為缺少什麼

從這個批評出發，新表示法的目標可以用一句話說出：
一張頻率是時間的函數、振幅是時間的函數、兩者都不被視窗抹平、
而且把波形變形顯示成移動的頻率而非固定諧波的圖。
更早的瞬時頻率工作所缺的，是一種能一次一個振盪地交給 analytic signal 可用輸入的方法。
這正是 EMD 的用途（[imf.zh-TW.md](imf.zh-TW.md)）；Hilbert spectrum 就是做完之後所畫的那張圖。

---

## 3. 定義（1998–1999）

### 3.1 從 IMF 到一張圖

1998 年的論文同時引入了 EMD 與 Hilbert spectrum。1999 年的回顧把這個建構重述為兩步。
第一步，把資料分解成 IMF，使每個成分都有有意義的瞬時頻率。
第二步，對每個 IMF 做 Hilbert transform，並把結果顯示成時間–頻率–能量的分布。
照回顧的說法，時間的局部性被保留，
且由 Hilbert transform 定義的頻率與能量在每個點上都有意義。

分解之後，資料被寫成對 IMF 求和後的實部，每個 IMF 有自己的振幅 $`a_j(t)`$ 與頻率 $`\omega_j(t)`$；
回顧把它和 Fourier 展開對比，後者的振幅與頻率都是常數：

```math
x(t)=\mathrm{Re}\sum_{j=1}^{n}a_j(t)\,e^{\,i\int\omega_j(t)\,dt}
\quad\text{versus}\quad
x(t)=\mathrm{Re}\sum_{j=1}^{\infty}a_j\,e^{\,i\omega_j t}.
```

他們刻意把最後的 residue 排除在求和之外：單調的趨勢可能帶有壓倒性的能量而蓋過較弱的振盪，
不過他們也允許在物理考量支持時把它納入。

由於每個頻率現在是時間–頻率平面上的一條曲線，每個振幅是時間的函數，
能量表示就是頻率–能量–時間空間中的一條曲線。作者把這個振幅對頻率與時間的分布稱為
**Hilbert amplitude spectrum**，記作 $`H(\omega,t)`$，簡稱 Hilbert spectrum；
並說可改用振幅平方，得到 **Hilbert energy spectrum**。
這就是 `hilbert_spectrum` 以 `power` 參數提供「振幅或能量」兩種約定的由來
（[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 第 4 節）。

### 3.2 骨架或平滑

回顧描述了幾種呈現方式：彩色圖或等高線圖，平滑或不平滑。
它偏好 *skeleton*（骨架）形式，也就是只沿著各 IMF 的頻率曲線畫出頻譜，
因為這比起有平滑能量與一大堆高次諧波的小波等高線圖更為定量。
它還提到更早有人嘗試從小波係數的局部極大值取出小波骨架，並說這被諧波所拖累。
實務上的解讀是：這張圖是一組脊線（ridge），任何平滑都是顯示上的選擇。
本 repository 的 `hilbert_spectrum` 所做的分 bin，就是那種平滑。

### 3.3 Marginal spectrum

把 Hilbert spectrum 對時間積分，得到 marginal spectrum：

```math
h(\omega)=\int_0^{T}H(\omega,t)\,dt .
```

回顧把它描述為整段紀錄上每個頻率累積的振幅（或能量），是在機率的意義上說的。
它堅持其意義與 Fourier 的不同：Fourier 成分出現在頻率 $`\omega`$，
表示有一個正弦波持續貫穿整段紀錄；而 marginal spectrum 中某頻率有能量，
只表示這樣的波在局部出現過的可能性較高，確切的時間要從完整的頻譜讀出。
Hilbert spectrum 被稱為一個加權的、未正規化的振幅–頻率–時間聯合分布，權重是局部振幅。
作者也說，對非穩態資料不應單獨使用 marginal spectrum，
因為它只是投影，而不是頻率–能量–時間分布的實質。

### 3.4 Degree of stationarity 與瞬時能量

由此衍生兩個量。**Degree of stationarity** 衡量某頻率的能量偏離「在時間上均勻分布」的程度：

```math
DS(\omega)=\frac1T\int_0^{T}\Bigl(1-\frac{H(\omega,t)}{h(\omega)/T}\Bigr)^{2}dt .
```

回顧指出，這和小波分析中使用的 intermittency 量度（Farge）很接近，
而 1998 年的論文也定義過統計穩態性的程度。
**瞬時能量**則是每個時刻把頻譜平方對頻率積分。
這兩個量在本 repository 中都沒有實作。

---

## 4. 最早的應用：水波（1996 與 1999）

### 4.1 頻率下移（1996）

[hht_history.zh-TW.md](hht_history.zh-TW.md) 把 Huang、Long 與 Shen 1996 年的論文列為一次應用。
1999 年的回顧對它做了什麼、為什麼需要這張圖，給出相當多細節。
在實驗室的波列中，主頻率隨距離向下移動，這與穩態波列的守恆方程互相衝突。
回顧說，更早的研究是用 Fourier 譜峰的移動來定義下移。
回顧用同一批紀錄在不同長度下的頻譜顯示：譜峰的表觀位移取決於頻率解析度，
並論證對於局部且離散的變化，譜峰是很差的量度。

Hilbert 的替代做法是追蹤相位。在各測站之間計數的總相位，減少了 $`2\pi`$ 的整數倍；
相位與振幅的聯合分布則顯示變化是以跳躍的方式發生。
回顧把這幅圖像總結為 $`n`$ 個波融合成 $`n-1`$ 個，也就是一個「失蹤的波峰」，
出現在紀錄中確定的位置，而不是平滑的漂移，
並指出既有模型所假設的緩變相位與此不符。
這個論證的重點是：局部且離散的事件，需要局部的頻率表示。

### 4.2 1999 年的回顧

1999 年的 *Annual Review of Fluid Mechanics* 文章 "A new view of nonlinear water waves:
the Hilbert spectrum" 向流體力學讀者詳細介紹這張圖，並一併介紹 marginal spectrum 與 degree of stationarity。
它走過幾個案例：

* **在模型上校準。** 對一個每個週期內頻率會調變的波，用三種方式分析。
  Hilbert spectrum 顯示單一頻率繞著載波振盪，這正是經典波動理論會有的描述；
  Fourier 的描述是基頻加諧波；小波的描述則是頻率解析度差。
  作者的結論是：大多數波形變形，用 intrawave frequency modulation 來看更好。
* **經典非線性系統。** 對 Duffing 方程，Hilbert spectrum 以振盪的 intrinsic frequency
  （在他們的計算中約在 0.06 到 0.16 Hz 之間）取代諧波；
  對 Rössler 方程的倍週期情形，它顯示兩個時間尺度，且沒有任何高於 3 Hz 的頻率，
  而 Fourier 譜的主峰只是一個加權平均。
* **Stokes 波。** 在一筆實驗室紀錄上，Hilbert spectrum 顯示的頻率調變對波峰並不對稱，
  略微偏向波前，這與 Longuet-Higgins 先前模型化的前後不對稱一致。
  它的 marginal spectrum 沒有諧波，但有次諧波，作者把這解讀為非線性的指標。
* **隨機風浪與亂流。** 在現場波浪資料上，Hilbert spectrum 在 0.25 Hz 之外幾乎沒有能量，
  而 Fourier 譜有冪律尾；作者把後者解讀為諧波污染，並主張 Hilbert spectrum
  為在 Fourier 尾端會發散的統計矩提供了實用的截止。
  他們也把它初步應用於風洞亂流資料。

這些都是作者的詮釋。回顧並未宣稱證明；它的論證是：
每個案例的物理解讀，用 Hilbert spectrum 來看比較自然。
[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 第 7 與 12 節測試了
這個解讀在一種波形上能信到什麼程度，並發現當相位調變強到違反 Bedrosian 條件時，
它就會失真（[bedrosian.zh-TW.md](bedrosian.zh-TW.md)）。

---

## 5. 2009 年的瞬時頻率：地圖底下的地基

Huang 等人（2009）的 "On instantaneous frequency" 是回頭處理地基的論文。
它在這張頻譜的歷史中的位置不是新的頻譜，而是辯護與修補。
它論證瞬時頻率的必要性（上面第 2 節），檢討 analytic signal 這條路及其限制
（Bedrosian、Nuttall），並提出先用 spline envelope 做正規化、
再做 direct quadrature 或 normalized Hilbert transform 的做法。
它也描述了一種 AM–FM 分離，使振幅部分可以另外分析，
這一點與第 6 節有關。論文內容，以及對其主張的數值檢驗，
見 [huang_instantaneous_frequency.zh-TW.md](huang_instantaneous_frequency.zh-TW.md)。

對頻譜而言，這改變的是輸入，不是定義。1998–1999 年的形式中，
每個 IMF 的振幅與頻率都來自 analytic signal。
2009 年的論文針對 analytic signal 表現不佳的情況（非線性波形、振幅有很深的極小值），
提出 normalized 與 quadrature 兩條替代路線；
而本 repository 的 `instantaneous_frequency` 使用的是 analytic signal，
這個選擇在那份搭配文件中有討論。

---

## 6. Holo-Hilbert spectral analysis（2016）

Huang 等人（2016）的 "On Holo-Hilbert spectral analysis"
（*Phil. Trans. R. Soc. A* **374**, 20150206，open access）
是 Hilbert spectrum 最主要的已發表延伸。

**所述的限制。** 作者論證 Fourier、小波與 Hilbert 頻譜都建立在加法式展開上。
他們說，Fourier 分析只對線性穩態過程才有物理意義；
小波與 Hilbert 頻譜容許隨時間變化的頻率，但振幅的變化仍只是時間的函數，
而 *模式之間* 的振幅與頻率調變則被忽略。
他們主張，乘法式的交互作用無法用加法式展開表示，
Hilbert 表示應被視為不完整的頻譜變換。

**改變了什麼。** Hilbert spectrum 是第一層。新方法中，
每個 IMF 的振幅函數本身再被 EMD 分解，得到第二組成分，
其頻率是 *amplitude-modulation frequency*（調幅頻率）。
每多一層就多一條軸，所以這個表示含有載波頻率、一個或多個調幅頻率與時間；
對時間積分後的 marginal 形式則只依賴頻率。
作者把單層的版本描述成四維表示，並說對穩態過程它退化為三維。
這個程序重複到振幅函數不再有循環特徵為止。
他們還描述了一個頻率調變（FM）的對應版本、組合的 AM–FM 頻譜、
inter-mode linearity index，以及 inter-mode nonlinearity 的程度。
他們指出載波頻率永遠大於調幅頻率，所以平面中只有一半被佔據。

**論文中的例子。** 正弦波加白雜訊，分別以加法與乘法結合；
1962 至 2012 年的日長（length-of-day）資料，他們從中報告了多年與潮汐週期的詮釋；
以及小鼠 SCN 的神經元族群活動，在 Hilbert spectrum 中看到畫夜節律的調變。

**需要保留的地方。** 演算法只被示意性地描述，論文也引用一項待核准的專利作為實作依據。
例子的物理解讀是作者自己的，沒有誤差分析或驗證。
本 repository 並未實作這個方法。這段歷史的實際結論是以下這個區別：
1998–1999 年形式的 Hilbert spectrum 顯示隨時間變化的振幅；
但它不告訴你那個振幅含有哪些調變頻率。

---

## 7. 其他線索（就來源所及）

* **建在小波投影上的 Hilbert spectrum。** 2009 年的論文指出，
  以小波投影為基礎的 Hilbert 頻譜表示（Olhede 與 Walden）大幅緩解了小波的頻率解析度問題，
  但仍被諧波所拖累。這把頻譜的建構放進比 EMD 更廣的一個家族：
  任何能分解成單一成分的方法都可以，EMD 只是其中一種。
* **來自其他路線的更銳利地圖。** Synchrosqueezing 與 sparse time-frequency representation
  （[hht_history.zh-TW.md](hht_history.zh-TW.md) 第 6 節）追求同樣的目標：
  以自適應分解與明確的理論得到銳利的時頻圖。
* **與 Wigner–Ville 的比較。** 除了 2009 年論文中的批評（每個瞬間只有一個平均頻率、
  繼承 Fourier 的限制）之外，閱讀所依據的來源都沒有提出
  Hilbert spectrum 對 Wigner–Ville 的定量比較，所以這裡不報告任何比較。

---

## 8. 本 repository 在這段歷史上的位置

| 歷史 | Repository |
|---|---|
| IMF 加 Hilbert transform 得到振幅與頻率曲線（1998） | `emd`，再由 `instantaneous_frequency` 得到 $`a_k(t)`$ 與 $`f_k(t)`$ |
| 頻譜作為振幅或能量對頻率與時間的分布（1999） | `hilbert_spectrum(..., power=2)` 為能量，`power=1` 為振幅 |
| 脊線的平滑顯示 | 回傳網格的頻率與時間 bin，並做密度正規化 |
| Marginal spectrum $`h(\omega)`$（1999） | `marginal_spectrum` |
| 排除最後的 residue | 輸入為 IMF；趨勢不會被放進圖中 |
| End effect、無法放置的點 | `trim` 與 `dropped` 比例（[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 第 8 節） |
| Degree of stationarity、瞬時能量 | 未實作 |
| Quadrature 與 normalized-Hilbert 頻率（2009） | 套件中未實作；在 [huang_instantaneous_frequency.zh-TW.md](huang_instantaneous_frequency.zh-TW.md) 中比較 |
| Holo-Hilbert spectral analysis（2016） | 未實作 |

對這段歷史留下的一個問題，套件明確選了邊。1999 年的回顧對於把 marginal spectrum
用在非穩態資料上劃了一條硬線，而 `marginal_spectrum` 的文件說明也本著這個精神：
它回報的是在某頻率上花掉的權重，而不是功率譜密度，
[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 第 9 節也提醒不要對它套用 Fourier 式的參數。

---

## 9. 時間線

| 年份 | 事件 |
|---|---|
| 1946 | Gabor：analytic signal，取得振幅與相位的一條路 |
| 1948 | Ville：把 analytic signal 用於訊號分析 |
| 1963 | Bedrosian 的乘積定理 |
| 1992–93 | Boashash 回顧瞬時頻率；能量算子 |
| 1996 | Huang、Long、Shen：以 Hilbert 觀點研究頻率下移 |
| 1998 | Huang 等人：EMD 與 Hilbert spectrum |
| 1999 | Huang、Shen、Long：Hilbert spectrum、marginal spectrum、degree of stationarity、水波 |
| 2009 | Huang 等人："On instantaneous frequency"（empirical AM–FM 分離、direct quadrature、normalized Hilbert transform） |
| 2016 | Huang 等人：Holo-Hilbert spectral analysis（把調幅頻率當作額外維度） |

---

## 10. 這段歷史告訴使用者什麼

1. **這張圖是關於分解的陳述。** 圖的好壞取決於餵進去的 IMF；
   1999 年回顧中所有關於諧波與頻率調變的主張，都以此為條件（[imf.zh-TW.md](imf.zh-TW.md)）。
2. **把水波的解讀當作詮釋。** 作者主張 intrawave frequency modulation 是波形變形的物理描述。
   這是可辯護的解讀，不是定理，而且有可測量的有效範圍
   （[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md)，習題 5）。
3. **不要把 marginal spectrum 當成 Fourier 譜來讀。** 它的作者自己把它描述為局部出現的可能性，
   並提醒不要單獨用在非穩態資料上。
4. **說明您用的約定。** 振幅或能量、bin 大小、trim、是否納入 residue：
   原始論文把這些都留作呈現上的選擇。
5. **知道這張圖顯示不出什麼。** 圖上看得到振幅隨時間變化，
   但看不到該調幅含有哪些頻率；這正是 2016 年延伸的動機，而這裡沒有那個功能。
6. **尋找獨立的證據。** 閱讀所依據的來源沒有為這張圖提供誤差棒，
   作者自己依賴的是物理上的合理性與和其他方法的比較；
   在宣稱某個特徵之前，請先和只有雜訊的替代資料比較。

---

## 11. 參考文獻

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). English translation: RAND Corp. T-92 (1958).
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995).
* N. E. Huang, S. R. Long, Z. Shen, "The mechanism for frequency downshift in nonlinear wave evolution," *Adv. Appl. Mech.* **32** (1996).
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Shen, S. R. Long, "A new view of nonlinear water waves: the Hilbert spectrum," *Annu. Rev. Fluid Mech.* **31**, 417–457 (1999). doi:10.1146/annurev.fluid.31.1.417
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* N. E. Huang et al., "On Holo-Hilbert spectral analysis," *Phil. Trans. R. Soc. A* **374**, 20150206 (2016). doi:10.1098/rsta.2015.0206
