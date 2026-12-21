# EEMD、CEEMD 與 CEEMDAN：加入雜訊輔助的 EMD

*搭配 [why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md)、
[imf.zh-TW.md](imf.zh-TW.md) 與 [hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 閱讀。
English primary version: [ensemble_emd.md](ensemble_emd.md)。
以下所有數字皆由 [`demo_ensemble.py`](demo_ensemble.py) 印出。
程式碼：`hht.eemd`（以 `complementary=True` 即為 CEEMD）與 `hht.ceemdan`。*

---

## 1. 問題：mode mixing

一般 EMD 把「仍有足夠極值可定義 envelope 的最快振盪」分給每個 IMF。
當快速振盪是**間歇性**的，這條規則就會失效：快波不存在的地方，sifting 會改抓慢波，
於是一個 IMF 含有兩種不同物理成分的片段，慢成分又被拆散到好幾個 IMF。這就是 **mode mixing**。

測試訊號（E1）：振幅 1.5 的 0.5 Hz tone，加上只存在於 $`8<t<12`$ 秒、振幅 0.5 的 12 Hz 爆發
（100 Hz 取樣 20 秒）。

![mode mixing](figures/ensemble_mode_mixing.png)

*最上：訊號。其下：各方法的 IMF1（彩色）對照真實的爆發（灰色）。*

| 方法 | corr(IMF1, 爆發) | 與慢 tone 的最佳 corr | 重建 rms 誤差 | 時間 (s) |
|---|---|---|---|---|
| EMD | **0.147** | **0.668** | 2e-16 | 0.0 |
| EEMD（100 次） | 0.942 | 0.997 | 2.2e-2 | 1.2 |
| CEEMD（50 對） | 0.981 | 0.998 | 3e-16 | 1.4 |
| CEEMDAN（100 次） | 0.956 | 0.995 | 1e-16 | 2.4 |

EMD 的 IMF1 與爆發幾乎無相關，也沒有任何 IMF 與慢 tone 的相關超過 0.67。
三種加雜訊的方法都以高於 0.94 的相關還原兩個成分。以下各節解釋原因與各方法的代價。

---

## 2. 想法：把雜訊當作參考尺度

對資料加入小振幅的白雜訊 $`w`$。加了雜訊的訊號在*每個*尺度都有極值（雜訊保證如此），
所以 sifting 不會再因間歇波的空檔缺乏極值而失靈；雜訊提供了一組均勻、已知的時間尺度，
訊號成分被投影到最近的尺度上。單次抽樣是隨機且帶雜訊的答案；
**對許多獨立抽樣取平均**會抵消雜訊，而訊號在每個 IMF 中的份額會留下來。

這依賴 EMD 的一個值得直接看的性質：對白雜訊，EMD 的行為像一組濾波器，
每個 IMF 的頻率大約是前一個的一半（Wu 與 Huang 2004；Flandrin 等 2004）。
對 4096 個白雜訊樣本實測（E6），以每個 IMF 的零交越率（每樣本週期數）衡量：

| IMF | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| EMD 速率 | 0.3402 | 0.1398 | 0.0596 | 0.0256 | 0.0109 | 0.0046 | 0.0018 | 0.0007 |
| 與前一個之比 | | 2.43 | 2.35 | 2.32 | 2.36 | 2.34 | 2.53 | 2.50 |
| EEMD 速率（20 次） | 0.3280 | 0.1317 | 0.0562 | 0.0219 | 0.0106 | 0.0044 | 0.0015 | 0.0006 |
| 與前一個之比 | | 2.49 | 2.35 | 2.57 | 2.06 | 2.42 | 3.00 | 2.40 |

比值約在 2 到 3 之間（EMD 為 2.32-2.53，EEMD 為 2.06-3.00；零交越率只是粗略的頻率量度，最後幾個值只有很少的週期），並非恰為 2，
但「每個 IMF 約降一個 octave」的幾何結構很清楚，且 EMD 與 EEMD 相同。
所以加入的雜訊為訊號墊上了一組可預測的尺度階梯。

---

## 3. EEMD

**演算法**（Wu 與 Huang 2009）。對 $`i=1,\dots,n`$：抽取標準差為 $`\epsilon\,\mathrm{std}(x)`$ 的白雜訊 $`w_i`$，
用 EMD 分解 $`x+w_i`$，然後**對各次抽樣的第 $`k`$ 個 IMF 取平均**：

```math
\bar c_k(t)=\frac1n\sum_{i=1}^{n}c_k^{(i)}(t),\qquad c_k^{(i)}=x+w_i\text{ 的第 }k\text{ 個 IMF}.
```

**加不回去的部分。** 每次試驗都精確滿足 $`x+w_i=\sum_k c_k^{(i)}+r^{(i)}`$。對 $`i`$ 平均：

```math
x+\bar w=\sum_k\bar c_k+\bar r\quad\Longrightarrow\quad
x-\Bigl(\sum_k\bar c_k+\bar r\Bigr)=-\bar w ,
```

其中 $`\bar w`$ 是 $`n`$ 個獨立雜訊抽樣的平均，標準差為 $`\epsilon\,\mathrm{std}(x)/\sqrt n`$。
所以 **EEMD 並不精確重建訊號；它重建到平均雜訊為止。** 以 $`\epsilon=0.2`$ 實測（E2，重建誤差的 rms）：

| 抽樣數 $`n`$ | EEMD | 預測 $`\epsilon\,\mathrm{std}(x)/\sqrt n`$ | CEEMD（n/2 對） | CEEMDAN |
|---|---|---|---|---|
| 10 | 6.81e-2 | 6.78e-2 | 1.45e-16 | 1.07e-16 |
| 40 | 3.47e-2 | 3.39e-2 | 1.99e-16 | 1.05e-16 |
| 160 | 1.70e-2 | 1.69e-2 | 3.40e-16 | 1.02e-16 |

EEMD 這一欄符合 $`1/\sqrt n`$ 的預測；另外兩種方法在捨入誤差等級。
在 `hht` 中，`eemd(...)` 的 `residue` 是各次試驗 residue 的平均，
所以 `imfs.sum(0) + residue` 與 `x` 的差恰好就是這個 $`-\bar w`$。

```python
from hht import eemd
res = eemd(x, t, n_ensemble=100, noise_std=0.2, seed=0)   # EnsembleResult
res.imfs        # (n_imfs, N)    平均後的 IMF，由快到慢
res.imfs_std    # (n_imfs, N)    各次試驗間的離散程度（每個 mode 有多穩定）
res.residue     # (N,)           平均後的 residue
```

各次試驗產生的 IMF 數可能不同；`eemd` 最多保留 `max_imfs` 列
（預設 $`\lfloor\log_2N\rfloor-1`$），較短的分解以零補齊，所以平均永遠是對所有試驗取的。
沒有任何試驗產生的列會被省略，所以 `noise_std=0` 時結果就是 `emd` 的結果。

---

## 4. CEEMD（complementary EEMD）

**想法**（Yeh、Shieh 與 Huang 2010）。每個雜訊抽樣**用兩次，分別為 $`+w_i`$ 與 $`-w_i`$**，
並對兩者的分解取平均。因為 $`(x+w_i)+(x-w_i)=2x`$，這一對的 IMF 與 residue 之總和恰為 $`2x`$，
所以雜訊在**重建中**被精確抵消，而不只是平均上抵消：

```math
\frac12\Bigl[\bigl(x+w_i\bigr)+\bigl(x-w_i\bigr)\Bigr]=x
\ \Longrightarrow\
\sum_k\bar c_k+\bar r=x\ \text{（到捨入誤差）}.
```

這就是上表的「CEEMD」欄：重建誤差 $`10^{-16}`$ 而非 $`10^{-2}`$。兩個但書：

* $`x-w_i`$ 的 IMF **並不是** $`x+w_i`$ 的 IMF 的負值（EMD 是非線性的），
  所以抵消發生在*總和*上，而不是逐個 mode。每個 IMF 內部的雜訊仍以 $`1/\sqrt n`$ 下降。
* 每一對要做兩次分解。同樣成本（100 次分解）下，E1 中 CEEMD 得 0.981，EEMD 得 0.942；
  這個比較只用了一個訊號、一個 seed，所以只能視為與「CEEMD 稍好」一致，而非證明。

在 `hht` 中這是 `eemd(..., complementary=True)`；此時 `n_ensemble` 計的是雜訊抽樣數，
平均的是 $`2n`$ 次分解（`result.n_trials` 會回報）。

---

## 5. CEEMDAN

**想法**（Torres 等 2011；Colominas 等 2014 改良）。不是對*做完的*分解取平均，
而是**在每個階段**取平均，使 mode 一個一個從已經是集成平均的 residue 中取出。
令 $`M(y)=y-(y\text{ 的第一個 IMF})`$ 為 $`y`$ 的局部平均，$`E_k(w)`$ 為雜訊 $`w`$ 的第 $`k`$ 個 EMD mode，
$`\langle\cdot\rangle`$ 為對抽樣取平均：

```math
\begin{aligned}
r_1&=\bigl\langle M\bigl(x+\beta_0\,E_1(w_i)\bigr)\bigr\rangle, & d_1&=x-r_1,\\
r_k&=\bigl\langle M\bigl(r_{k-1}+\beta_{k-1}\,E_k(w_i)\bigr)\bigr\rangle, & d_k&=r_{k-1}-r_k .
\end{aligned}
```

由構造直接得到的性質：

* **精確重建：** $`\sum_k d_k+r_K=x`$ 是伸縮和，與雜訊無關。
* **每次抽樣的 mode 數相同：** 每個 mode 都由 $`n`$ 次 sift 的平均產生，
  所以 mode 數是資料的性質，不是某一次雜訊實現的性質。EEMD 則必須補齊不同數量的試驗。
  （E1：CEEMDAN 為 8 個 mode；EEMD/CEEMD 回報的 9 只是上限。）
* **第 $`k`$ 階段注入的雜訊是雜訊的一個 mode**（$`E_k(w_i)`$），而不是原始白雜訊。
  從第二階段起，這在 Torres 等人 2011 的原版中就已如此。2014「improved」版改變的是：
  (a) 平均的是**局部平均** $`M(\cdot)`$，而不是第一個 IMF，這消除了 mode 中殘留的雜訊並避免假 mode；
  (b) 第一階段也改用 $`\beta_0E_1(w_i)`$，而不是原始白雜訊。
* **雜訊量隨 residue 調整：** 程式對每次抽樣、每個階段設
  $`\beta_{k-1}=\epsilon\,\mathrm{std}(r_{k-1})/\mathrm{std}(E_k(w_i))`$，
  使注入的雜訊標準差永遠是 $`\epsilon\,\mathrm{std}(r_{k-1})`$。
  因此小的高頻階段不會被針對整個訊號縮放的雜訊淹沒。
  這與 Colominas 等人不同：他們只在第一階段除以雜訊 mode 的離散程度，
  $`\beta_0=\epsilon_0\,\mathrm{std}(x)/\mathrm{std}(E_1(w))`$，而 $`k\ge 1`$ 時用
  $`\beta_k=\epsilon_0\,\mathrm{std}(r_k)`$；因此在他們的版本中，後面階段注入的雜訊還會隨
  $`\mathrm{std}(E_{k+1}(w))`$ 縮小，而後者隨 $`k`$ 增加而遞減。

成本：先做 $`n`$ 次雜訊的完整 EMD，再每個 mode 做 $`n`$ 次 sift。
E1 中同樣的 $`n`$ 下約為 EEMD 時間的兩倍（2.4 秒對 1.2 秒）。

```python
from hht import ceemdan
res = ceemdan(x, t, n_ensemble=100, noise_std=0.2, seed=0)   # res.imfs_std 為 None
```

---

## 6. 要多少雜訊、多少次抽樣？（實驗）

### 6.1 雜訊振幅（E3；$`n=60`$）

| 雜訊 $`\epsilon`$ | EEMD 慢 | EEMD 爆發 | EEMD 重建誤差 | CEEMDAN 慢 | CEEMDAN 爆發 |
|---|---|---|---|---|---|
| 0.00 | 0.668 | 0.147 | 4e-15 | 0.668 | 0.147 |
| 0.05 | 0.809 | 0.998 | 6.9e-3 | 0.997 | 0.998 |
| 0.10 | 0.987 | 0.993 | 1.4e-2 | 0.970 | 0.993 |
| 0.20 | 0.995 | 0.916 | 2.8e-2 | 0.989 | 0.940 |
| 0.40 | 0.965 | 0.572 | 5.5e-2 | 0.991 | 0.879 |
| 1.00 | 0.985 | 0.251 | 1.4e-1 | 0.944 | 0.675 |

（$`\epsilon=0`$ 即一般 EMD。）極少量的雜訊就已經能治好這個 mixing；
**雜訊太多則會傷害快成分**（爆發振幅只有 0.5，雜訊一大就被淹沒），
對雜訊針對整個訊號縮放的 EEMD 最嚴重。CEEMDAN 退化得較慢，因為它的雜訊跟著 residue 走。
EEMD 的重建誤差隨 $`\epsilon`$ 線性成長。這裡合理的範圍是 0.05–0.2，
最佳值取決於訊號：請在兩三個值上看結果，而不要只信預設值。

### 6.2 抽樣次數（E4；corr(IMF1, 爆發)，6 個 seed 的平均 ± 標準差）

| $`n`$ | EEMD | CEEMDAN |
|---|---|---|
| 5 | 0.567 ± 0.032 | 0.710 ± 0.022 |
| 20 | 0.803 ± 0.012 | 0.880 ± 0.014 |
| 80 | 0.932 ± 0.006 | 0.951 ± 0.003 |

品質隨 $`n`$ 穩定提升，seed 間的離散也縮小。抽樣只有幾次時，您看到的多半是雜訊。
**經驗法則：** 打算發表的結果請用 $`n\ge100`$，並確認換 `seed` 後結果不變。

---

## 7. 加入雜訊的 EMD 無法修好的事

**頻率接近的 tone 仍然分不開**（E5）。兩個等振幅的 8 與 6 Hz tone
（頻率比 0.75，超過 Rilling 與 Flandrin 2008 的可分離極限 $`\approx0.67`$）：

| 方法 | IMF 數 | 與 8 Hz 的最佳 corr | 與 6 Hz 的最佳 corr |
|---|---|---|---|
| EMD | 7 | 0.712 | 0.698 |
| EEMD | 10 | 0.699 | 0.681 |
| CEEMD | 10 | 0.700 | 0.678 |
| CEEMDAN | 8 | 0.703 | 0.690 |

沒有任何方法能分開它們：雜訊幫助的是間歇性與尺度的安置，
而不是兩個頻率太近、無法由極值區分的成分。

**資料中的雜訊也沒有被去除。** 對 5 Hz tone 加白雜訊，
Hilbert marginal spectrum 的權重（所有 IMF，`trim=300`）落在 5 ± 0.5 Hz / 5 ± 2 Hz 內的比例為（E7）：

| 資料雜訊 $`\sigma`$ | EMD | EEMD | CEEMDAN |
|---|---|---|---|
| 0.2 | 0.35 / 0.87 | 0.50 / 0.96 | 0.54 / 0.95 |
| 0.5 | 0.37 / 0.75 | 0.51 / 0.80 | 0.58 / 0.82 |
| 1.0 | 0.26 / 0.55 | 0.32 / 0.57 | 0.33 / 0.60 |

ensemble 有幫助（$`\sigma=0.2`$ 時 0.35 → 0.50–0.54），但頻譜仍遠談不上乾淨；
一旦資料雜訊與 tone 相當，這些方法幾乎不比 EMD 好。
[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 先前的警告依然成立：
一定要與只有雜訊的替代資料比較。

---

## 8. Post-processing：讓平均結果重新成為 IMF

**為什麼平均不是 IMF。** 每次 trial 的第 $`k`$ 個 IMF 都是 IMF，但雜訊會讓同一個時間尺度在
各次 trial 之間落到相鄰的不同列，而且不同 trial 的極值位置也不同。這種列的平均帶有小的
riding wave：極大值在零以下、極小值在零以上，極值數多於零交越數。CEEMDAN 的 mode 是兩個
平均後 residue 的差，也有同樣的問題。Hilbert transform 以 IMF 為前提，不是 IMF 的列給出的
瞬時頻率品質較差。

**Post-processing EMD。** Hsieh & Chou（2020，第 3 節）與 Su et al.（2015，第 3.3 節）在
CEEMD 之後接一次 post-processing EMD。下面的做法是 [`hht.postprocess`](api.zh-TW.md#在重複分解中追蹤一個-imf) 對兩篇論文
描述的解讀；它是獨立的一步，不屬於 `hht.eemd` 或 `hht.ceemdan`。給定由快到慢的列
$`c_1,\dots,c_K`$ 與 $`s_0=0`$：

```math
y_k=c_k+s_{k-1},\qquad \hat c_k=y_k\text{ 的第一個 IMF},\qquad s_k=y_k-\hat c_k,
\qquad k=1,\dots,K,
```

最後的 $`s_K`$ 另外回傳成一列 $`\hat c_{K+1}`$。每一列只保留「自己加上較快各列留下的部分」
中最快的 IMF，其餘較慢的都往下帶。因此帶有較快 mode 洩漏的列會保留那個洩漏，它本來的
mode 移到下一列，輸出共 $`K+1`$ 列。各列的總和仍與輸入完全相同（習題 6）：

```math
\sum_{k=1}^{K+1}\hat c_k=\sum_{k=1}^{K}c_k .
```

**在 E1 上量測**（E8；100 次分解、seed 1，即第 1 節的那幾次執行）。「gap」是
$`\lvert\text{極值數}-\text{零交越數}\rvert`$，IMF 的 gap 至多為 1；「錯號」計算在零或零以下的
極大值加上在零或零以上的極小值，IMF 的錯號為 0。兩者都是所有列的總和：

| 方法 | 列數 | gap | 錯號 | rms(處理後總和 − 處理前總和) |
|---|---|---|---|---|
| EEMD | 7 → 8 | 314 → 34 | 158 → 16 | 1.5e-16 |
| CEEMD | 7 → 8 | 367 → 60 | 183 → 29 | 1.6e-16 |
| CEEMDAN | 8 → 9 | 528 → 81 | 263 → 39 | 1.3e-16 |

EEMD 逐列的結果：

| 列 | gap 前 → 後 | 與爆發的 corr 前 → 後 | 與慢速 tone 的 corr 前 → 後 |
|---|---|---|---|
| 1 | 161 → 16 | 0.942 → 0.938 | −0.004 → −0.005 |
| 2 | 94 → 3 | 0.989 → 0.989 | 0.003 → 0.000 |
| 3 | 55 → 11 | 0.008 → 0.022 | 0.190 → 0.020 |
| 4 | 0 → 0 | −0.002 → −0.002 | 0.997 → 0.995 |
| 5 | 0 → 1 | −0.002 → −0.002 | 0.866 → 0.840 |
| 8 | （新增）→ 2 | （新增）→ −0.000 | （新增）→ 0.001 |

四點觀察：

* IMF 條件成立的程度大幅提高，但不是處處成立：gap 降為原來的 1/6 到 1/9，沒有降到零。
  每個 $`\hat c_k`$ 都來自 `emd`，而它的 sifting 在達到 SD 門檻時停止，所以它回傳的 IMF
  本身也只是接近 IMF（習題 7）。
* 總和保持到 rounding 等級，所以第 3–5 節的重建性質在 post-processing 之後依然成立。
* 大的列幾乎不變：爆發所在的列與主要的慢速 tone 列，相關係數的變化至多 0.004。
  Post-processing **不能**修好 mode mixing，那是雜訊的工作。
* 小的列會改變。EEMD 的第 3 列失去了慢速 tone 的洩漏（0.190 → 0.020）。CEEMDAN 第 3 列與
  爆發的相關係數由 0.194 升到 0.305，第 6 列與慢速 tone 的由 0.615 降到 0.193。最後還多出
  一列（EEMD 的 rms 為 0.009）。小的列是被重新分配，而不是被清乾淨，所以 post-processing
  前後都要小心解讀它們。

當每一列接下來都要做 Hilbert transform 時（例如 [realtime_hht.zh-TW.md](realtime_hht.zh-TW.md)
第 8 節重複的 CEEMD），就使用 post-processing。只做一次，並回報有做（習題 7 說明為什麼做第二次會
改變結果）。

```python
from hht import postprocess
res = eemd(x, t, n_ensemble=100, seed=1)
rows = postprocess(res.imfs, t)           # (n_imfs + 1, N)；rows.sum(0) == res.imfs.sum(0)
```

---

## 9. 實務注意事項與陷阱

1. **平均後的 IMF 不保證仍是 IMF。** IMF 的平均不一定滿足極值／零交越條件，
   CEEMDAN 的 mode 則是平均後 residue 的差。第 8 節量測了這一點，以及減輕它的
   post-processing EMD。在信任瞬時頻率之前，先跑 `hilbert_spectrum` 並看 `dropped`
   （[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md) 的 8.1 節）。
2. **回報設定。** `n_ensemble`、`noise_std`、`seed`、使用哪種方法與 `max_imfs`。
   與 EMD 不同，結果是隨機的。
3. **`noise_std` 是相對值。** 對 EEMD/CEEMD，它是 $`\mathrm{std}(x)`$ 的比例；
   有很大趨勢或單一主導成分的訊號，會讓絕對雜訊相對於小成分過大。
   請先移除趨勢，或用雜訊跟著 residue 走的 CEEMDAN。
4. **加入的雜訊是 Gaussian 白雜訊。** 計數資料（Poisson）有不同的雜訊模型；
   對 light curve 加 Gaussian 雜訊是數值上的手段，並不描述光子統計。
5. **速度。** spline 步驟是純 Python 迴圈（見 README 的限制）。
   教材範例（2000 個樣本、100 次抽樣）需 1–3 秒；
   $`10^5`$ 個樣本、數百次抽樣的記錄會慢得多。
6. **顯著性檢定尚未實作。** Wu 與 Huang（2004）提出把 IMF 能量與雜訊預期的分布比較；
   本套件沒有這個檢定。
7. **內部 EMD 的選項。** 每個加了雜訊的副本都由 `emd()` 分解，
   `eemd` 與 `ceemdan` 會透過 `emd_options` 把 `emd()` 的額外選項
   （`stopping`、`theta1`、`theta2`、`alpha`、`boundary`、`interpolation`）轉傳進去，例如
   `eemd(x, t, seed=0, emd_options={"stopping": "rilling"})`。
   Sifting 的門檻與上限仍用各自的參數 `sd_threshold` 與 `max_sifts`。
   未知的鍵會被拒絕。這些選項的作用見 [emd_algorithms.zh-TW.md](emd_algorithms.zh-TW.md)，
   並請與其他設定一起回報。

---

## 10. 習題

1. 對您自己的訊號重現第 3 節的 $`1/\sqrt n`$ 定律，並確認 $`\epsilon`$ 是線性進入的。
2. 在 E1 中，保持 $`\epsilon=0.2`$，把爆發振幅從 0.5 降到 0.1。
   爆發在什麼振幅時不再被 EEMD 還原？被 CEEMDAN 呢？
3. 解釋為什麼 $`(x+w)+(x-w)=2x`$ 能給出精確重建，卻**不會**讓 $`x-w`$ 的 IMF 等於 $`x+w`$ 的 IMF 的負值。
4. 由 CEEMDAN 的遞迴式證明 $`\sum_{k\le K}d_k=x-r_K`$。
5. 以 `n_ensemble=1` 執行 `ceemdan`。得到什麼？與加上同樣雜訊後直接用 `emd` 有何不同？
6. 證明第 8 節的 post-processing 不論 EMD 對每個 $`y_k`$ 回傳什麼，都保持各列的總和。
   並在完全不是 IMF 的列（例如白雜訊）上驗算。
7. 對一個 1 Hz 的 tone 做 post-processing，再對 E8 已經 post-process 過的 EEMD 做第二次。
   Post-processing 是 idempotent 的嗎？為什麼？

---

## 11. 解答

本節所有數字皆來自以同一份 `hht` 程式碼與第 1 節 E1 訊號（$`\mathrm{std}(x)=1.072`$，100 Hz 取樣、20 s）執行的短腳本。

### 習題 1

**推導。** 第 3 節給出 $`x-\bigl(\sum_k\bar c_k+\bar r\bigr)=-\bar w`$，其中 $`\bar w=\frac1n\sum_i w_i`$。
各 $`w_i`$ 互相獨立、平均為零、標準差為 $`\sigma=\epsilon\,\mathrm{std}(x)`$，故 $`\mathrm{Var}(\bar w)=\sigma^2/n`$，

```math
\mathrm{rms}\Bigl(x-\sum_k\bar c_k-\bar r\Bigr)\approx\frac{\epsilon\,\mathrm{std}(x)}{\sqrt n}.
```

它正比於 $`\epsilon`$ 與 $`n^{-1/2}`$。

```python
import numpy as np
from hht import eemd
rms = lambda e: np.sqrt(np.mean(e**2))
for n in (10, 40, 160):
    err = [rms(x - (r := eemd(x, t, n_ensemble=n, seed=s)).imfs.sum(0) - r.residue)
           for s in range(5)]
    print(n, np.mean(err), 0.2 * np.std(x) / np.sqrt(n))
```

5 個 seed 的平均，$`\epsilon=0.2`$：

| $`n`$ | 實測 | $`\epsilon\,\mathrm{std}(x)/\sqrt n`$ |
|---|---|---|
| 10 | 6.74e-2 | 6.78e-2 |
| 40 | 3.43e-2 | 3.39e-2 |
| 160 | 1.72e-2 | 1.69e-2 |

$`n`$ 變為四倍，誤差減半。固定 $`n=40`$，改變 $`\epsilon`$：

| $`\epsilon`$ | 0.05 | 0.1 | 0.2 | 0.4 |
|---|---|---|---|---|
| 實測 | 8.56e-3 | 1.71e-2 | 3.43e-2 | 6.85e-2 |
| 預測 | 8.47e-3 | 1.69e-2 | 3.39e-2 | 6.78e-2 |
| 實測 / $`\epsilon`$ | 0.171 | 0.171 | 0.171 | 0.171 |

誤差除以 $`\epsilon`$ 為常數，所以 $`\epsilon`$ 是線性進入的。事實上這個關係是恆等式，而不只是統計定律：
重新產生同一串雜訊（每個 $`w_i`$ 為 `eps * np.std(x) * rng.standard_normal(N)`，`rng = np.random.default_rng(0)`），
$`x-\sum_k\bar c_k-\bar r+\bar w`$ 精確為零，到 $`8\times10^{-16}`$。

### 習題 2

**採用的詮釋。** 「被還原」指 corr(IMF1, 爆發) 大於 0.8；只改變爆發振幅 $`a`$，其餘為 $`\epsilon=0.2`$、$`n=100`$，
數值為 seed 0、1、2 的平均（seed 之間的差異至多 0.02）。

```python
for a in (0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1):
    burst = np.where((t > 8) & (t < 12), a * np.cos(2 * np.pi * 12 * t), 0.0)
    x = low + burst
    print(a, corr(eemd(x, t, n_ensemble=100, seed=0).imfs[0], burst),
             corr(ceemdan(x, t, n_ensemble=100, seed=0).imfs[0], burst))
```

| 爆發振幅 | EMD | EEMD | CEEMDAN |
|---|---|---|---|
| 0.5 | 0.147 | 0.941 | 0.958 |
| 0.4 | 0.123 | 0.876 | 0.941 |
| 0.3 | 0.091 | 0.728 | 0.918 |
| 0.25 | 0.078 | 0.623 | 0.892 |
| 0.2 | 0.063 | 0.529 | 0.857 |
| 0.15 | 0.047 | 0.420 | 0.803 |
| 0.1 | 0.032 | 0.293 | 0.698 |

EEMD 在振幅 0.4 與 0.3 之間（約 0.35）掉到 0.8 以下；CEEMDAN 到振幅 0.15 都仍在 0.8 以上，在 0.1 時掉到其下。
原因與雜訊大小有關：加入的雜訊標準差為 $`0.2\times1.072\approx0.21`$，由占主導的慢速 tone 決定，
當 $`a`$ 低於約 0.3 時就與爆發振幅相當。EEMD 在每個尺度注入這種大小的原始白雜訊。
CEEMDAN 在第一階段注入同樣標準差、經重新縮放的第一個雜訊 mode，從第二階段起雜訊依（較小的）residue 縮放；
這與它能撐到更小振幅一致，但本實驗並未將其單獨隔離驗證。門檻值取決於 0.8 這個準則、$`\epsilon`$ 與訊號；
較小的 $`\epsilon`$ 會把門檻移向更小的振幅（第 6.1 節）。

### 習題 3

**為什麼和是精確的。** 每一個分解都精確滿足 $`y=\sum_kc_k+r`$。對 $`y=x+w`$ 與 $`y=x-w`$ 各用一次，再相加：

```math
\Bigl(\sum_kc_k^{+}+r^{+}\Bigr)+\Bigl(\sum_kc_k^{-}+r^{-}\Bigr)=(x+w)+(x-w)=2x ,
```

所以不論 IMF 是什麼，$`w`$ 在總和中都消去。數值上，左邊與 $`2x`$ 的差為 rms $`2.5\times10^{-16}`$。

**為什麼 IMF 不是彼此的負值。** 假設對所有 $`k`$ 有 $`c_k^{-}=-c_k^{+}`$ 且 $`r^{-}=-r^{+}`$。
把 $`x-w`$ 的分解相加，得 $`x-w=\sum_kc_k^-+r^-=-\bigl(\sum_kc_k^++r^+\bigr)=-(x+w)`$，因此 $`x=0`$。
所以對任何非零的 $`x`$，$`x-w`$ 的 IMF 不可能全部是 $`x+w`$ 的 IMF 的負值。

EMD 確實滿足的是奇對稱：$`y\to-y`$ 時極值互換角色、包絡互換，每個 IMF 變號，
所以 $`-(x+w)`$ 的 IMF 恰為 $`x+w`$ 的 IMF 的負值（已檢查：差為 0.0）。
但 $`x-w=-(-x+w)`$，並不是 $`-(x+w)`$：把雜訊變號不等於把訊號變號，而 EMD 不具可加性，
所以 $`\mathrm{EMD}(x-w)`$ 與 $`\mathrm{EMD}(x+w)`$ 之間沒有簡單關係。

數值例（一次抽樣，$`\epsilon=0.2`$）：$`x+w`$ 得到 7 個 IMF，$`x-w`$ 得到 6 個。
以 $`c^{\pm}_k`$ 表示 $`x\pm w`$ 的第 $`k`$ 個 IMF，若它們互為負值，
則 $`\mathrm{rms}(c_k^-+c_k^+)/\mathrm{rms}(c_k^+)`$ 應為 0；實測 $`k=1,\dots,5`$ 為 0.94、1.54、0.86、3.83、1.55。
因此抵消只對總和成立，這正是第 4 節第二項提醒所說的。

### 習題 4

**證明。** 令 $`r_0=x`$。依定義，對每個 $`k\ge1`$ 有 $`d_k=r_{k-1}-r_k`$（$`k=1`$ 時即 $`d_1=x-r_1`$）。於是

```math
\sum_{k=1}^{K}d_k=\sum_{k=1}^{K}\bigl(r_{k-1}-r_k\bigr)
=r_0-r_K=x-r_K ,
```

因為每個中間的 $`r_k`$ 各以正負號出現一次。論證只用到 $`d_k`$ 的定義，而不涉及 $`r_k`$ 如何算出，
所以對每一次雜訊抽樣與每個 $`n`$ 都成立。令 $`K`$ 為最後一階段，即得 $`\sum_kd_k+r_K=x`$。

數值檢查（`n_ensemble=20`、`seed=5`）：完整執行得到 7 個 mode，$`x-\sum_kd_k-r_K`$ 的 rms 為 $`9\times10^{-17}`$。
以 `max_imfs=K` 執行，前 $`K`$ 個 mode 與完整執行相同（差為 0.0），
且 $`K=1,2,3`$ 時 $`x-\sum_{k\le K}d_k-r_K`$ 的量級為 $`10^{-18}`$，所以取出 $`K`$ 個 mode 後回傳的 residue 就是 $`r_K`$。

### 習題 5

只抽一次時，對 $`i`$ 的平均消失。程式碼在第 1 階段注入的雜訊，是白雜訊抽樣的第一個 EMD mode $`E_1(w)`$，
並重新縮放為標準差 $`\epsilon\,\mathrm{std}(x)`$（這就是遞迴式中 $`k=1`$ 的 $`E_k`$ 形式）。
把這個縮放後的雜訊記為 $`v`$，$`h_1`$ 為 $`x+v`$ 的第一個 IMF。則 $`r_1=M(x+v)=x+v-h_1`$，

```math
d_1=x-r_1=h_1-v .
```

所以第一個 mode 是加噪訊號的第一個 IMF，**並把注入的雜訊減了回去**。數值檢查（`seed=2`）：
`ceemdan(x, t, n_ensemble=1, seed=2).imfs[0]` 與 `emd(x + v).imfs[0] - v` 相等，到 rms $`7\times10^{-17}`$；
而 `emd(x + v).imfs[0]` 本身與 $`d_1`$ 相差 $`v`$（rms 0.214）。後續階段同理：
把新的雜訊 mode $`E_k`$ 加到 residue 上，再減回去。

與對同一訊號做 `emd(x + v)` 相比，得到：

| | `ceemdan`，`n_ensemble=1` | `emd(x + v)` |
|---|---|---|
| IMF 數量 | 8 | 5 |
| 重建 rms 誤差 | 1.2e-16 | 1.3e-16 |
| IMF1 的 rms | 0.110 | 0.232 |
| corr(IMF1, 爆發) | 0.479 | 0.239 |
| 與慢速 tone 的最佳 corr | 0.590 | 0.836 |

作為對照，`emd(x)` 為 0.147 與 0.668，`n_ensemble=100` 的 `ceemdan` 為 0.961 與 0.993。
兩種分解都是精確的，也都只是一次隨機樣本，所以單次抽樣的數字會隨 seed 起伏
（此處 `n_ensemble=1` 的慢速 tone 相關係數比單純 `emd` 低，但這只是一個 seed，不應由順序下結論）。
結構上的差別就是上面推導的：`ceemdan` 不會把注入的雜訊留在 mode 中，`emd(x + v)` 會，
而且 mode 數量不同（8 對 5）。CEEMDAN 的統計效益只有在 $`n`$ 大到讓平均收斂時才出現（第 6.2 節）。

### 習題 6

**證明。** 依定義 $`s_k=y_k-\hat c_k`$，所以對每個 $`k`$ 都有 $`\hat c_k+s_k=y_k=c_k+s_{k-1}`$。
對 $`k=1,\dots,K`$ 求和：

```math
\sum_{k=1}^{K}\hat c_k+\sum_{k=1}^{K}s_k=\sum_{k=1}^{K}c_k+\sum_{k=0}^{K-1}s_k
\quad\Longrightarrow\quad
\sum_{k=1}^{K}\hat c_k+s_K=\sum_{k=1}^{K}c_k+s_0 .
```

因為 $`s_0=0`$ 且 $`\hat c_{K+1}=s_K`$，這就是 $`\sum_{k=1}^{K+1}\hat c_k=\sum_kc_k`$。
推導只用到 $`s_k`$ 的定義，沒用到 $`\hat c_k`$ 是什麼：即使 EMD 回傳的 IMF 品質很差，
或根本沒有 IMF（$`\hat c_k=0`$，這是 `postprocess` 在 $`y_k`$ 沒有 IMF 時的做法），總和仍然保持。

**驗算。** 對 E8 的 EEMD（7 列 → 8 列），兩個總和相差 $`1.5\times10^{-16}`$ rms。
對 4 列白雜訊（seed 6），它們不是 IMF，輸出為 5 列，總和相差 $`2.6\times10^{-16}`$ rms。

### 習題 7

**一個 tone。** 1 Hz 的 cosine 是精確的 IMF，`emd` 把它原封不動地當成唯一的 IMF 回傳。
Post-processing 給出兩列：tone 本身（差為 0.0）與一個空的最後一列（rms 0.0）。精確的 IMF 是不動點。

**E8 的 EEMD 做兩次。** 第一次把 7 列變成 8 列，第二次變成 9 列。第二次改變了每一個非空的列：

| 列 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| 第一次後的 rms | 0.064 | 0.099 | 0.009 | 0.914 | 0.181 | 0.008 | 0.014 | 0.009 |
| rms(第二次 − 第一次) | 0.0041 | 0.0035 | 0.0031 | 0.0116 | 0.0077 | 0.0059 | 0.0075 | 0.0089 |

並多出 rms 為 $`4.2\times10^{-3}`$ 的第 9 列。所以 post-processing **不是** idempotent。
原因在停止準則：$`\hat c_1`$ 是 `emd` 回傳的第一個 IMF，它的 sifting 在 SD 準則達成時就停止，
而不是在 mean envelope 恰為零時。對第一次的第 1 列再跑 `emd` 會繼續 sifting，回傳 8 個 IMF，
其中第一個與第 1 列相差 0.0041 rms，正是表中的變化。每做一次也會多一列。
Post-processing 只做一次，並與其他設定一起回報（第 9 節第 2 點）。

---

## 12. 參考文獻

* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* J.-R. Yeh, J.-S. Shieh, N. E. Huang, "Complementary ensemble empirical mode decomposition: a novel noise enhanced data analysis method," *Adv. Adapt. Data Anal.* **2**(2), 135–156 (2010). doi:10.1142/S1793536910000422
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
* M. A. Colominas, G. Schlotthauer, M. E. Torres, "Improved complete ensemble EMD: a suitable tool for biomedical signal processing," *Biomed. Signal Process. Control* **14**, 19–29 (2014). doi:10.1016/j.bspc.2014.06.009
* Z. Wu, N. E. Huang, "A study of the characteristics of white noise using the empirical mode decomposition method," *Proc. R. Soc. Lond. A* **460**, 1597–1611 (2004). doi:10.1098/rspa.2003.1221
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008). doi:10.1109/TSP.2007.906771
* H.-E. Hsieh, Y. Chou, "Phase-resolved analyses of mHz quasi-periodic oscillations in 4U 1636-53 using Hilbert-Huang transform," *ApJ* (2020). [arXiv:2008.09321](https://arxiv.org/abs/2008.09321)
* Y.-H. Su, Y. Chou, C.-P. Hu, T.-C. Yang, "Characterizing intermittency of 4-Hz quasi-periodic oscillation in XTE J1550-564 using Hilbert-Huang transform," *ApJ* **815**, 74 (2015). [arXiv:1510.09122](https://arxiv.org/abs/1510.09122)
