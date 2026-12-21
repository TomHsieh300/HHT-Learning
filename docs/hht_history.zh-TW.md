# Hilbert–Huang Transform 的發展歷史

*一份閱讀導引：HHT 的每個部件從哪裡來、為什麼存在。
English primary version: [hht_history.md](hht_history.md)。
文中提到的技術教材請見 [README](../README.zh-TW.md)。*

---

## 1. 為什麼技術教材需要一段歷史

HHT 很特別：**它是由演算法定義的，而不是由定理定義的。**
EMD 就是「sifting 程序輸出的東西」，我們對它的了解大多是事後由實驗得到的——
有人拿它去跑雜訊與雙 tone 訊號，再問輸出到底是什麼。
方法的每個部件（IMF 條件、Hilbert spectrum、停止準則、ensemble 平均）
都是為了回答某個更早的失敗而加進來的。知道這個順序，設計上的選擇就不那麼任意，
也能讓您分辨文獻中哪些說法是證明、哪些是觀察。

---

## 2. HHT 之前：analytic signal 與瞬時頻率

HHT 所依賴的數學比 HHT 早了好幾十年。

* **Hilbert transform。** 它源自 Hilbert 處理 Riemann 提出的一個問題的工作
  （文獻把年份定在 1905 或 1912）；把這個變換發展成處理實直線上函數的工具，
  主要是 Hardy（1920–30 年代）與 Titchmarsh（1925–1930）的貢獻，而不是 Hilbert 本人。
* **Analytic signal。** Gabor 的 "Theory of communication"（1946）引入一個複數訊號，
  其虛部是資料的 Hilbert transform，從而為實訊號定義振幅與相位。
  Ville（1948）把同樣的想法發展用於訊號分析；RAND 在 1958 年出版英譯本使其廣為流傳。
  見 [hilbert_transform_basics.zh-TW.md](hilbert_transform_basics.zh-TW.md) 與 [analytic_signal.zh-TW.md](analytic_signal.zh-TW.md)。
* **乘積定理。** Bedrosian（1962 年 RAND 備忘錄，1963 年發表於 *Proc. IEEE*）
  給出了精確條件：在此條件下，調幅載波的 Hilbert transform 就是相位平移後的載波，
  這才使 $`a(t)\,e^{i\varphi(t)}`$ 能被讀成振幅與相位。見 [bedrosian.zh-TW.md](bedrosian.zh-TW.md)。
* **一場爭論。** analytic signal 相位的導數，是否為有物理意義的「瞬時頻率」？
  Boashash 的兩部分回顧（1992）整理了各種定義與悖論
  （負頻率、頻率值落在頻譜範圍之外、需要窄頻訊號）。
  Maragos、Kaiser 與 Quatieri（1993）提出了能量算子的替代方案。
  見 [instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)。

所以到 1990 年代初的局面是：**瞬時頻率在數學上定義良好，
但只有對「每個時刻本質上只有一個振盪」的訊號才有物理意義**，而真實資料很少是這樣。
當時沒有一般性的程序能把資料*變成*這樣的訊號。

---

## 3. 1990 年代：Huang 在 NASA Goddard

Norden E. Huang 研究海浪，任職於 NASA Goddard Space Flight Center。
推動他的問題是非線性、非穩態的波動資料：
Fourier 分析把一個會變形、頻率會改變的波表示成許多穩態諧波之和，這個圖像很難解釋。

* **1996。** Huang、Long 與 Shen 把新的頻譜觀點應用於非線性波演化中的頻率下移
  （*Advances in Applied Mechanics*，第 32 卷）；文獻把那篇論文描述為這個方法的一次應用，
  而非最早的描述。
* **1998。** 奠基論文 *"The empirical mode decomposition and the Hilbert spectrum for
  nonlinear and non-stationary time series analysis"*（*Proc. R. Soc. Lond. A* **454**, 903–995）。
  它提出用 **sifting** 把任何訊號分解成 **intrinsic mode function**（IMF），
  其選取使每個 IMF 的 Hilbert transform 行為良好，
  並把所有 IMF 的瞬時振幅與頻率顯示為 **Hilbert spectrum**。
  IMF 的定義（[imf.zh-TW.md](imf.zh-TW.md)）正是第 2 節那個問題的答案：
  它就是讓瞬時頻率有意義的條件。
* **1999。** 為流體力學者寫的回顧 *"A new view of nonlinear water waves: the Hilbert spectrum"*
  （*Annu. Rev. Fluid Mech.* **31**, 417–457）介紹了這個方法，以及它在 Stokes 波、
  波演化、隨機波場與湍流上的結果。同一年 NASA 記錄了這個電腦實作分解方法的專利
  （US 5,983,162，列為 1999 年 11 月 9 日公告），Goddard 也宣布 Huang 因發明此方法
  獲得 Space Act Award（1999 年 3 月 22 日的新聞稿）。NASA 後來又將它選為
  Government Invention of the Year（2003）。這個合起來的方法後來被稱為
  **Hilbert–Huang transform**。

新的不是 Hilbert transform；而是這個主張：**由資料驅動的分解，
可以提供瞬時頻率所需要的窄頻訊號**，不必事先選定基底（Fourier）或小波形狀。

---

## 4. 2000 年代：從食譜變成被研究的對象

一個只是演算法的方法，會引來「它到底做了什麼？」這個問題。
2000 年代前半的答案來自計算實驗。

* **演算法與程式碼（2003）。** Rilling、Flandrin 與 Gonçalves 的
  *"On empirical mode decomposition and its algorithms"*（NSIP 2003）
  描述了 sifting 的實作細節（envelope、停止準則、邊界處理），
  以及一套許多後來使用者據以建立的開源 MATLAB/C 實作。
* **EMD 對雜訊做了什麼（2004）。** Wu 與 Huang 研究白雜訊，發現 EMD 的行為像 dyadic 濾波器組，
  且 IMF 能量遵循可預測的分布，由此導出 IMF 的顯著性檢定。
  Flandrin、Rilling 與 Gonçalves（2004）對 fractional Gaussian noise 展示了濾波器組行為。
  [ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md) 重現了這個 dyadic 結構。
* **一本書（2005）。** 由 Huang 與 Shen 編輯的 *Hilbert–Huang Transform and Its Applications*，
  源自 2003 年 SIAM 的一場小型研討會；2014 年第二版新增了 ensemble EMD 等章節。
* **解析度的邊界（2008）。** Rilling 與 Flandrin 的 *"One or two frequencies? The empirical mode
  decomposition answers"* 分析雙 tone 訊號：只有當頻率比低於某個臨界值
  （在他們的設定下約 0.67），且伴隨與振幅有關的過渡區時，EMD 才能分開它們。
  [why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md) 重現了這點。
* **整合（2008–2009）。** Huang 與 Wu 為地球物理學者寫的回顧
  （*Rev. Geophys.* **46**, RG2006, 2008）與 Huang 等人的 *"On instantaneous frequency"*
  （*Adv. Adapt. Data Anal.* **1**, 2009），闡述了方法的動機與它對瞬時頻率的處理。

這個時期的調性：這個方法出奇地常常有效，沒有人能證明為什麼，
而它的失敗（mode mixing、end effect、對雜訊敏感、沒有解析度保證）是真實存在的。

---

## 5. 針對 mode mixing 的解法：雜訊的 ensemble

最有名的失敗是 **mode mixing**：間歇性的振盪使一個 IMF 含有兩種成分的片段
（[ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md) 第 1 節）。
解法是利用 2004 年發現的雜訊行為：

| 年份 | 方法 | 想法 |
|---|---|---|
| 2009 | EEMD（Wu 與 Huang） | 分解許多加了雜訊的副本，並對 IMF 取平均 |
| 2010 | CEEMD（Yeh、Shieh 與 Huang） | 每個雜訊抽樣用作 $`+w`$ 與 $`-w`$，使雜訊在重建中抵消 |
| 2011 | CEEMDAN（Torres 等人） | 在每個階段取平均，從第二階段起加入雜訊的 EMD mode，使各 mode 精確加總為訊號 |
| 2014 | improved CEEMDAN（Colominas 等人） | 平均局部平均而非第一個 IMF，第一階段也注入雜訊 mode，以消除殘留雜訊與假 mode |

每一列都是在回應上一列的缺陷；沒有一個能免除「把結果與只有雜訊的替代資料比較」的必要。

---

## 6. 保留想法、加上數學的替代方法

同時，其他團隊保留了目標（自適應、資料驅動、逐 mode 分解，且瞬時頻率有意義），
但把 EMD 的啟發式 sifting 換成可分析的東西。

| 年份 | 方法 | 想法（一句話） |
|---|---|---|
| 2005 | Local mean decomposition（Smith） | 對調幅與調頻訊號做迭代解調 |
| 2009 | Iterative filtering（Lin、Wang 與 Zhou） | 以反覆的濾波取代 spline envelope |
| 2011 | Sparse time-frequency representation（Hou 與 Shi） | 尋求把訊號表示成 AM–FM mode 之和的稀疏時頻表示 |
| 2011 | Synchrosqueezing（Daubechies、Lu 與 Wu） | 重新分配小波變換係數以銳化時頻圖，被定位為類 EMD 的工具 |
| 2013 | Empirical wavelet transform（Gilles） | 建構適應訊號頻譜的小波濾波器組 |
| 2014 | Variational mode decomposition（Dragomiretskiy 與 Zosso） | 同時取出所有 mode，每個 mode 的頻帶緊緻 |

它們並非直接替換：它們在假設、必須選擇的參數數量、以及保證上各不相同。
它們也是這個領域如今把 HHT 看成一個家族中一員的主要原因。

---

## 7. HHT 用在哪裡

* **流體力學**（起源）：非線性波演化、湍流。
* **重力波。** Camp、Cannizzo 與 Numata（*Phys. Rev. D* **75**, 061101, 2007）
  針對 LIGO 與 LISA 資料檢視這個方法，動機是訊號的非線性與暫態本質。
* **醫學。** 2004 年 Goddard 與 Beth Israel Deaconess Medical Center 簽訂 Space Act Agreement，
  以改進 HHT 用於醫學研究。
* **高能天文物理。** Yu 等人（*ApJ* **951**, 130, 2023）對黑洞雙星 MAXI J1820+070 的 light curve
  使用 EMD，測量準週期振盪（QPO）在不同能帶間的內在相位延遲，
  並報告頻率調變是 QPO 峰變寬的主因。
  這就是 [hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 心中所想的使用情境。

---

## 8. 時間軸

| 年份 | 事件 |
|---|---|
| 1920–30 年代 | Hardy 與 Titchmarsh 發展 Hilbert transform 的理論 |
| 1946 | Gabor：複數（analytic）訊號 |
| 1948 | Ville：把 analytic signal 用於訊號分析 |
| 1962–63 | Bedrosian 乘積定理 |
| 1992 | Boashash：瞬時頻率回顧 |
| 1993 | Maragos、Kaiser、Quatieri：能量算子解調 |
| 1996 | Huang、Long、Shen：以 Hilbert 頻譜觀點看頻率下移 |
| 1998 | Huang 等人：EMD 與 Hilbert spectrum |
| 1999 | Annual Review 論文；NASA 專利與 Space Act Award |
| 2003 | Rilling、Flandrin、Gonçalves：演算法與程式碼 |
| 2004 | Wu 與 Huang；Flandrin 等人：EMD 作為濾波器組 |
| 2005 | HHT 專書；local mean decomposition |
| 2008 | Rilling 與 Flandrin：雙 tone 解析度；Huang 與 Wu 回顧 |
| 2009 | EEMD；"On instantaneous frequency"；iterative filtering |
| 2010 | CEEMD |
| 2011 | CEEMDAN；synchrosqueezing；sparse time-frequency representation |
| 2013 | Empirical wavelet transform |
| 2014 | Improved CEEMDAN；variational mode decomposition；HHT 專書第二版 |
| 2023 | HHT 應用於 MAXI J1820+070 的 QPO |

---

## 9. 歷史對使用者的啟示

1. **把 IMF 視為一種建模選擇。** IMF 條件使瞬時頻率有意義；違反它的「分解」
   給出的數字不是頻率（[imf.zh-TW.md](imf.zh-TW.md)、[bedrosian.zh-TW.md](bedrosian.zh-TW.md)）。
2. **知道哪些結果是證明。** Bedrosian 定理與精確的誤差公式是數學；
   dyadic 濾波器組行為與雙 tone 極限則是在特定設定下的量測。
3. **預期設定會有影響。** 停止準則、邊界處理與雜訊量都會改變輸出；一定要回報它們。
4. **雜訊輔助只修好一件事。** 它減少 mode mixing；它不能修好頻率接近的 tone，
   也不能去除資料中的雜訊（[ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md) 第 7 與第 9 節）。
5. **了解替代方法。** 如果 EMD 缺乏保證會影響您的結論，
   第 6 節中背後有理論的方法也許更好。

---

## 10. 本專案在時間軸上的位置

| 套件部分 | 對應的歷史步驟 |
|---|---|
| `emd`、`natural_cubic_spline` | 以 spline envelope 實作的 EMD（1998）；SD 停止（預設）或 Rilling–Flandrin 準則（`stopping="rilling"`） |
| `analytic_signal`、`hilbert`、`instantaneous_frequency` | Gabor/Ville、Boashash |
| `hilbert_spectrum`、`marginal_spectrum` | 1998 年的 Hilbert spectrum |
| `eemd`（及 `complementary=True`） | EEMD（2009）、CEEMD（2010） |
| `ceemdan` | CEEMDAN（2011）的改良版本（2014） |

尚未實作：第 6 節的替代方法、IMF 的顯著性檢定，以及更快的編譯式核心。

---

## 11. 參考文獻

* E. C. Titchmarsh, *Introduction to the Theory of Fourier Integrals* (Oxford: Clarendon Press, 1937; 2nd ed., 1948).
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). English translation: RAND Corp. T-92 (1958).
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* N. E. Huang, S. R. Long, Z. Shen, "The mechanism for frequency downshift in nonlinear wave evolution," *Adv. Appl. Mech.* **32** (1996).
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Shen, S. R. Long, "A new view of nonlinear water waves: the Hilbert spectrum," *Annu. Rev. Fluid Mech.* **31**, 417–457 (1999). doi:10.1146/annurev.fluid.31.1.417
* N. E. Huang, "Computer implemented empirical mode decomposition method, apparatus and article of manufacture," US Patent 5,983,162 (1999).
* NASA Goddard Space Flight Center, news release No. 99-32 (22 March 1999), announcing Huang's Space Act Award.
* G. Rilling, P. Flandrin, P. Gonçalvès, "On empirical mode decomposition and its algorithms," *IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing (NSIP-03)*, Grado, Italy, June 2003.
* Z. Wu, N. E. Huang, "A study of the characteristics of white noise using the empirical mode decomposition method," *Proc. R. Soc. Lond. A* **460**, 1597–1611 (2004). doi:10.1098/rspa.2003.1221
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
* N. E. Huang, S. S. P. Shen (eds.), *Hilbert–Huang Transform and Its Applications* (World Scientific, 2005; 2nd ed. 2014).
* J. S. Smith, "The local mean decomposition and its application to EEG perception data," *J. R. Soc. Interface* **2**(5), 443–454 (2005). doi:10.1098/rsif.2005.0058
* J. B. Camp, J. K. Cannizzo, K. Numata, "Application of the Hilbert–Huang transform to the search for gravitational waves," *Phys. Rev. D* **75**, 061101 (2007). doi:10.1103/PhysRevD.75.061101
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008). doi:10.1109/TSP.2007.906771
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* L. Lin, Y. Wang, H. Zhou, "Iterative filtering as an alternative algorithm for empirical mode decomposition," *Adv. Adapt. Data Anal.* **1**(4), 543–560 (2009).
* J.-R. Yeh, J.-S. Shieh, N. E. Huang, "Complementary ensemble empirical mode decomposition: a novel noise enhanced data analysis method," *Adv. Adapt. Data Anal.* **2**(2), 135–156 (2010). doi:10.1142/S1793536910000422
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
* I. Daubechies, J. Lu, H.-T. Wu, "Synchrosqueezed wavelet transforms: an empirical mode decomposition-like tool," *Appl. Comput. Harmon. Anal.* **30**(2), 243–261 (2011). doi:10.1016/j.acha.2010.08.002
* T. Y. Hou, Z. Shi, "Adaptive data analysis via sparse time-frequency representation," *Adv. Adapt. Data Anal.* **3**(1–2), 1–28 (2011). doi:10.1142/S1793536911000647
* J. Gilles, "Empirical wavelet transform," *IEEE Trans. Signal Process.* **61**(16), 3999–4010 (2013). doi:10.1109/TSP.2013.2265222
* K. Dragomiretskiy, D. Zosso, "Variational mode decomposition," *IEEE Trans. Signal Process.* **62**(3), 531–544 (2014). doi:10.1109/TSP.2013.2288675
* M. A. Colominas, G. Schlotthauer, M. E. Torres, "Improved complete ensemble EMD: a suitable tool for biomedical signal processing," *Biomed. Signal Process. Control* **14**, 19–29 (2014). doi:10.1016/j.bspc.2014.06.009
* W. Yu, Q.-C. Bu, et al., "Hilbert–Huang transform analysis of quasi-periodic oscillations in MAXI J1820+070," *Astrophys. J.* **951**, 130 (2023). doi:10.3847/1538-4357/acd756
