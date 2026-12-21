# API 參考

這裡列出的名稱都能從最上層套件匯入（`from hht import ...`），也是支援的公開介面。以底線開頭的模組與名稱屬於內部實作，可能不經通知就改動。各部分如何組合，見 [architecture.zh-TW.md](architecture.zh-TW.md)。

* [慣例](#慣例)
* [選擇方法](#選擇方法)：`decompose`
* [分解](#分解)：`emd`、`EMDOptions`、`EMDResult`、`find_extrema`
* [Ensemble 方法](#ensemble-方法)：`eemd`、`ceemdan`、`EnsembleResult`
* [Hilbert transform 與 instantaneous frequency](#hilbert-transform-與-instantaneous-frequency)：`analytic_signal`、`hilbert`、`instantaneous_frequency`、`InstantaneousFrequency`
* [Hilbert spectrum](#hilbert-spectrum)：`hilbert_spectrum`、`marginal_spectrum`、`HilbertSpectrum`
* [在重複分解中追蹤一個 IMF](#在重複分解中追蹤一個-imf)：`postprocess`、`phase_rate`、`repeat_ceemd`、`RepeatResult`、`FOLLOW_RULES`
* [內插](#內插)：`natural_cubic_spline`
* [套件 metadata](#套件-metadata)：`__version__`、`backend`
* [錯誤](#錯誤)

## 慣例

* **訊號**是 1 維陣列（`numpy.asarray` 能接受的都行），元素必須是有限浮點數。出現 NaN 或無限大會丟 `ValueError`。
* **取樣時間** `t` 預設為 `0, 1, 2, ...`，必須是有限值且嚴格遞增，否則丟 `ValueError`。`emd`、`eemd`、`ceemdan` 接受不等間隔的時間；Hilbert transform 相關函式需要等間隔取樣（內部用 FFT），因此改用取樣率 `fs`。
* **頻率**的單位是「每單位時間軸的週期數」（`fs` 用 Hz 就得到 Hz）。
* **結果**是 `NamedTuple`，可以解包（`imfs, residue, n_sifts = emd(x)`）或用欄位名稱讀取（`res.imfs`）。
* **後端。**數值 kernel（極值、spline、sifting、ensemble 迴圈）在 NumPy reference 上執行，或在已建置時於編譯式 C 核心上執行；見 [compiled_core.zh-TW.md](compiled_core.zh-TW.md)。分解結果到最後一個位元都相同；核心的 Hilbert transform 用自己的 FFT，在捨入誤差內一致。`backend()` 會說明下一次呼叫由哪一個處理。
* **隨機性**只來自 `eemd`、`ceemdan` 與 `repeat_ceemd` 的 `seed` 參數；seed 相同，輸出就能重現。`emd` 與其他函式都是確定性的。
* **數值**參數（`fs`、`dt`、`power`、`t0`、`noise_std`、頻率）必須是實數，bool 不算；個數必須是整數。
* **輸入只在進入處驗證一次**（也就是公開函式）；其後的程式碼信任收到的資料。

## 選擇方法

### `decompose`

```python
decompose(x, t=None, *, method="emd", **options) -> EMDResult | EnsembleResult
```

四種方法的單一入口。它只是一個薄的分派函式：用 `x`、`t` 和 `options` 呼叫同名函式，並原封不動回傳其結果。

| `method` | 呼叫 | 回傳 |
|---|---|---|
| `"emd"`（預設） | `emd(x, t, **options)` | [`EMDResult`](#emdresult) |
| `"eemd"` | `eemd(x, t, **options)` | [`EnsembleResult`](#ensembleresult) |
| `"ceemd"` | `eemd(x, t, complementary=True, **options)` | `EnsembleResult` |
| `"ceemdan"` | `ceemdan(x, t, **options)` | `EnsembleResult` |

**丟出** `ValueError`：`method` 未知（訊息會列出可選的值），或同時給了 `"ceemd"` 與 `complementary`（`"ceemd"` 已經蘊含它）。所選方法不接受的選項（`"emd"` 搭配 `n_ensemble`、`"ceemdan"` 搭配 `complementary`）會丟 `TypeError`，與直接呼叫該方法的行為相同。回傳型別取決於方法；若需要區分，可用 `isinstance` 判斷，或用你傳入的方法名稱。

```python
from hht import decompose

res = decompose(x, t, method="ceemdan", n_ensemble=50, seed=0)
```

## 分解

### `emd`

```python
emd(x, t=None, max_imfs=None, sd_threshold=0.05, max_sifts=100,
    stopping="sd", theta1=0.05, theta2=0.5, alpha=0.05,
    boundary="mirror", interpolation="cubic") -> EMDResult
```

把 `x` 分解成 intrinsic mode function（IMF）加上 residue，使 `imfs.sum(axis=0) + residue` 在捨入誤差內等於 `x`。

| 參數 | 意義 |
|---|---|
| `x` | 1 維訊號。 |
| `t` | 取樣時間，形狀與 `x` 相同，有限且嚴格遞增。預設 `0, 1, 2, ...`。允許不等間隔。 |
| `max_imfs` | 取到這麼多個 IMF 就停。`None` 表示一直做到 residue 單調為止。 |
| `sd_threshold` | SD 準則低於此值時，sifting 停止（`stopping="sd"` 時使用）。 |
| `max_sifts` | 每個 IMF 的 sifting 次數上限。 |
| `stopping` | `"sd"` 或 `"rilling"`。 |
| `theta1`、`theta2`、`alpha` | Rilling 準則的門檻；`stopping="rilling"` 時才使用。 |
| `boundary` | `"mirror"` 把極值對兩端鏡射延伸；`"none"` 只用原本的極值。 |
| `interpolation` | `"cubic"`（natural cubic spline）或 `"linear"`。 |

最後六個參數正是 [`EMDOptions`](#emdoptions) 的欄位；`emd` 用它們建出一個 `EMDOptions`，所以預設值與驗證都只在那一處。

**回傳** [`EMDResult`](#emdresult)。
**丟出** `ValueError`：訊號不是 1 維或含 NaN/inf、`t` 的形狀與 `x` 不同或不是有限且嚴格遞增，`max_imfs` 或 `max_sifts` 不是至少為 1 的整數、`sd_threshold` 為負或非有限值，或 `stopping`、`boundary`、`interpolation` 不是允許的值。`stopping="rilling"` 時還會拒絕非正的 `theta1`/`theta2`，以及不在 `[0, 1]` 的 `alpha`。

```python
import numpy as np
from hht import emd

t = np.arange(0, 10, 0.01)
x = np.cos(2 * np.pi * 10 * t) + 2 * np.cos(2 * np.pi * t)
imfs, residue, n_sifts = emd(x, t=t)
```

容易忽略的行為：極值是嚴格的局部極大/極小，平台（plateau）算一個極值，位置在平台的最後一個樣本；分解在 residue 少於 3 個極值、只剩捨入雜訊，或達到 `max_imfs` 時結束。每項選擇的理由見 [emd_algorithms.zh-TW.md](emd_algorithms.zh-TW.md)。

### `EMDOptions`

```python
EMDOptions(stopping="sd", theta1=0.05, theta2=0.5, alpha=0.05,
           boundary="mirror", interpolation="cubic")
EMDOptions.coerce(value) -> EMDOptions
```

把 sifting 選項包在一起的 frozen dataclass。它在建構時自己驗證（規則與訊息和對應的 `emd` 參數相同），所以只要 `EMDOptions` 存在，就一定有效。它不含 `sd_threshold` 與 `max_sifts`：ensemble 方法自行管理這兩個值。

`EMDOptions.coerce(value)` 把 `None`（全部預設）、選項名稱的 mapping 或 `EMDOptions` 轉成 `EMDOptions`。mapping 含未知的 key 會丟 `ValueError`；其他型別會丟 `TypeError`。

### `EMDResult`

| 欄位 | 型別 | 意義 |
|---|---|---|
| `imfs` | `ndarray (n_imfs, n_samples)` | IMF，振盪最快的在最前面。沒有 IMF 時形狀為 `(0, n_samples)`。 |
| `residue` | `ndarray (n_samples,)` | 扣掉所有 IMF 之後剩下的部分。 |
| `n_sifts` | `list[int]` | 每個 IMF 用掉的 sifting 次數。 |

### `find_extrema`

```python
find_extrema(x) -> (maxima_idx, minima_idx)
```

回傳 `x` 內部嚴格局部極大與極小的索引（整數陣列）。平台只算一個，位置在最後一個樣本；第一個與最後一個樣本永遠不是極值。少於 3 個樣本時回傳兩個空陣列。`x` 不是 1 維或含 NaN/inf 時丟出 `ValueError`。

## Ensemble 方法

兩種方法都是對許多加了雜訊的分解取平均，以減輕 mode mixing；理論見 [ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md)。

### `eemd`

```python
eemd(x, t=None, n_ensemble=100, noise_std=0.2, *, complementary=False,
     max_imfs=None, seed=None, sd_threshold=0.05, max_sifts=100,
     emd_options=None, n_jobs=1) -> EnsembleResult
```

Ensemble EMD；`complementary=True` 時即 CEEMD（每個雜訊 draw 都以 `+w` 與 `-w` 各用一次）。

| 參數 | 意義 |
|---|---|
| `n_ensemble` | 雜訊 draw 的次數（至少 1）。`complementary=True` 時，會平均 `2 * n_ensemble` 次分解。 |
| `noise_std` | 加入的白雜訊標準差，以 `std(x)` 的比例表示（非負）。`0` 等同普通 EMD。 |
| `complementary` | 使用成對的 `+w`/`-w` 雜訊（CEEMD）。 |
| `max_imfs` | 最多保留的 IMF 個數；預設 `floor(log2 N) - 1`。IMF 較少的 trial 以零補齊；沒有任何 trial 產生的 IMF 會被省略。 |
| `seed` | `numpy.random.default_rng` 接受的任何值。 |
| `sd_threshold`、`max_sifts` | 與 `emd` 相同，套用到每一次內部分解。 |
| `emd_options` | `EMDOptions`，或含其欄位的 dict，套用到每一次內部分解。 |
| `n_jobs` | worker 數：`1`（預設）在呼叫端 thread 內執行，較大的整數在編譯式核心上使用該數量的 worker thread，在 NumPy reference 上使用 worker 行程，`-1` 使用所有核心。 |

**回傳**填好 `imfs_std` 的 [`EnsembleResult`](#ensembleresult)。`imfs.sum(0) + residue` 在平均後的雜訊範圍內（EEMD）或捨入誤差內（CEEMD）等於 `x`。
**丟出** `ValueError`：`x` 少於 8 個樣本、`n_ensemble`、`max_imfs` 或 `max_sifts` 不是至少為 1 的整數、`noise_std` 為負或非有限值（或大到加了雜訊的訊號溢位）、`sd_threshold` 為負或非有限值、`n_jobs` 不是正整數也不是 `-1`、`t` 不符合 `emd` 的要求，或 `emd_options` 含未知 key 或無效值。

**平行執行。** 在同一個後端上，對同一個 `seed`，不論 `n_jobs` 為何，結果都 bit-for-bit 相同：雜訊在呼叫端行程以相同順序產生，各 trial 也以相同順序合併。在 NumPy reference 上，只要啟動方式是 "spawn" 或 "forkserver"（Windows 與 macOS 的預設，Linux 則從 Python 3.14 起；之前是 "fork"），使用 `n_jobs > 1` 的腳本就必須用 `if __name__ == "__main__":` 保護進入點。啟動行程池約需一秒，因此只有執行時間達數秒的情況才划算；量測結果見 [user_guide.zh-TW.md](user_guide.zh-TW.md#可重現性與成本)。

### `ceemdan`

```python
ceemdan(x, t=None, n_ensemble=100, noise_std=0.2, *, max_imfs=None, seed=None,
        sd_threshold=0.05, max_sifts=100, emd_options=None, n_jobs=1) -> EnsembleResult
```

Improved complete ensemble EMD with adaptive noise（Colominas et al. 2014）。參數與錯誤（含 `n_jobs`）同 `eemd`，只是沒有 `complementary`。各個 mode 依建構方式必然精確加總成 `x`，mode 的個數也不受雜訊 draw 影響。`imfs_std` 為 `None`。

**記憶體。** `ceemdan` 會把每次 draw 的雜訊 mode 全部留在記憶體裡：預設 `max_imfs` 時約為 `n_ensemble * floor(log2(n)) * n * 8` bytes，2 萬個樣本約 0.22 GB，但 100 萬個樣本、預設 100 次 draw 時約 15 GB。紀錄很長時請降低 `n_ensemble` 或 `max_imfs`。

### `EnsembleResult`

| 欄位 | 型別 | 意義 |
|---|---|---|
| `imfs` | `ndarray (n_imfs, n_samples)` | ensemble 平均後的 IMF，最快的在最前面。 |
| `residue` | `ndarray (n_samples,)` | 平均後的 residue。 |
| `imfs_std` | `ndarray (n_imfs, n_samples)` 或 `None` | 各 IMF 在各 trial 之間的離散程度（`eemd`）；`ceemdan` 為 `None`。 |
| `n_trials` | `int` | 被平均的分解次數。 |

## Hilbert transform 與 instantaneous frequency

取樣點必須等間隔。FFT 把整段紀錄當成週期性的，所以開頭與結尾的幾個週期會受到 end effect 影響；下結論前要先捨棄這些部分（[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)）。

### `analytic_signal`

```python
analytic_signal(x) -> ndarray (complex)
```

`z = x + i H[x]`，做法是保留 FFT 的正頻率部分並加倍。
**丟出** `ValueError`：訊號不是 1 維、少於 2 個樣本，或含非有限值。

### `hilbert`

```python
hilbert(x) -> ndarray
```

Hilbert transform `H[x]`，即 `analytic_signal(x)` 的虛部（`H[cos] = sin`）。錯誤同 `analytic_signal`。

### `instantaneous_frequency`

```python
instantaneous_frequency(x, fs=1.0) -> InstantaneousFrequency
```

`x` 的 instantaneous frequency、振幅與相位。對 IMF 才有意義，對未分解的多成分訊號沒有（[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)）。相位先 unwrap，再用中央差分微分。
**丟出** `ValueError`：`fs` 不是正的有限值，或 `analytic_signal` 的輸入錯誤。

### `InstantaneousFrequency`

| 欄位 | 意義 |
|---|---|
| `frequency` | 單位與 `fs` 相同（每單位時間的週期數）。 |
| `amplitude` | `abs(z)`。 |
| `phase` | unwrap 後的相位，單位為弧度。 |

## Hilbert spectrum

### `hilbert_spectrum`

```python
hilbert_spectrum(imfs, fs=1.0, *, n_freq=128, fmin=0.0, fmax=None,
                 n_time=None, power=2.0, trim=0, t0=0.0) -> HilbertSpectrum
```

把各 IMF 的每個 `(f_k(t), a_k(t) ** power)` 樣本分箱到網格上，得到時間–頻率分布，並以頻率與時間的密度形式回傳。

| 參數 | 意義 |
|---|---|
| `imfs` | 形狀 `(K, N)` 的陣列，單一 IMF 可用 `(N,)`。必須等間隔取樣，不能是未分解的多成分訊號。 |
| `fs` | 取樣率（必須為正）。 |
| `n_freq` | 涵蓋 `[fmin, fmax)` 的線性頻率 bin 數（至少 1）。 |
| `fmin`、`fmax` | 頻率範圍；`fmax` 預設為 Nyquist 頻率 `fs / 2`，且必須大於 `fmin`。 |
| `n_time` | 時間 bin 數；`None` 表示每個樣本一個 bin。介於 1 與 `N` 之間。每個樣本一個 bin 時，格子有 `n_freq * N` 個格，填格子時只動到有收到權重的格；結果與整個格子密集填入相同。 |
| `power` | 振幅權重的指數（`2` 為能量，`1` 為振幅）；必須為正。 |
| `trim` | 每個 IMF 兩端各排除的樣本數（end effect）；需 `0 <= trim` 且 `2 * trim < N`。 |
| `t0` | 第一個樣本的時間。 |

頻率為 NaN、為負，或落在 `[fmin, fmax)` 之外的樣本無法放上網格，會被排除；被排除的權重比例以 `dropped` 回傳。
**丟出** `ValueError`：任何參數超出上述範圍（`n_freq`、`n_time`、`trim` 這類個數必須是整數；`fs`、`fmin`、`fmax`、`power`、`t0` 必須是有限值，`power` 必須為正）、`imfs` 不是 1 維或 2 維，或 IMF 含非有限值。

### `marginal_spectrum`

```python
marginal_spectrum(hs: HilbertSpectrum) -> ndarray (n_freq,)
```

Hilbert spectrum 對時間的積分：訊號在每個 instantaneous frequency 上花了多少權重。`power=2` 時，它對頻率的積分就是落在網格內那些 IMF 的總能量（[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md)）。傳入 `HilbertSpectrum` 以外的東西時**丟出** `TypeError`。

### `HilbertSpectrum`

| 欄位 | 型別 | 意義 |
|---|---|---|
| `spectrum` | `ndarray (n_freq, n_time)` | 每單位頻率、每單位時間的密度。 |
| `freq` | `ndarray (n_freq,)` | bin 中心。 |
| `time` | `ndarray (n_time,)` | 每個 bin 內樣本的平均時間。 |
| `df` | `float` | 頻率 bin 的寬度。 |
| `dt` | `ndarray (n_time,)` | 時間 bin 的寬度（最後一個可能較短）。 |
| `dropped` | `float` | 無法放上網格的總權重比例。 |

## 在重複分解中追蹤一個 IMF

加入雜訊的分解是一個隨機過程的一次抽樣。用不同雜訊重複分解、在每次重複中追蹤同一個 IMF，就得到平均頻率與它的離散程度；理論與量測見 [realtime_hht.zh-TW.md](realtime_hht.zh-TW.md)。

### `postprocess`

```python
postprocess(imfs, t=None) -> ndarray
```

對 ensemble 平均做 post-processing EMD（平均出來的不一定是 IMF）。由最快的成分到最慢的，保留「該成分加上前面各成分留下的部分」的第一個 IMF（用預設參數的 `emd`），其餘往下帶；最後一個成分之後剩下的成為多出的一列。`imfs` 為 `(K, n)`，結果為 `(K + 1, n)`，各列總和等於輸入的總和；`(repeats, K, n)` 的批次給出 `(repeats, K + 1, n)`，每一筆各自處理。`t` 與 `emd` 相同。它改變什麼、不改變什麼，見 [ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md) 第 8 節。

**丟出** `ValueError`：`imfs` 不是 2 維或 3 維、沒有成分或含非有限值，或 `t` 不符合 `emd` 的要求。

### `phase_rate`

```python
phase_rate(phase, dt, lag) -> ndarray
```

由以弧度表示、已 unwrap 的相位，沿最後一軸以相隔 `lag` 個樣本的差分求頻率（單位是 `1 / dt` 的單位）：內部用中央差分，兩端用跨 `lag // 2` 個樣本的單側差分。在最新的樣本上，估計值是最後 `lag // 2` 個樣本的平均頻率，所以會落後真實值。**丟出** `ValueError`：`phase` 沿最後一軸少於 2 個樣本或含非有限值、`lag` 不是至少為 2 的整數，或 `dt` 不是正的有限值。差分不會超出兩端，所以 `lag` 與紀錄一樣長或更長時，每個樣本得到的都是整段紀錄的平均頻率。

### `repeat_ceemd`

```python
repeat_ceemd(x, t=None, *, band, reference, repeats=1000, n_ensemble=10, noise_std=0.2,
             rule="continuity", lag=48, post=True, seed=None, n_jobs=1, chunk=64) -> RepeatResult
```

對視窗 `x` 做 CEEMD（`complementary=True` 的 `eemd`），以不同雜訊重複 `repeats` 次，`post` 時每次接著做 `postprocess`；再在每次重複中，從中位瞬時頻率落在 `band` 內的成分裡選出要追蹤的 IMF：最接近 `reference` 的（`rule="continuity"`）或能量最大的（`rule="energy"`）。它的頻率由跨 `lag` 個樣本的 `phase_rate` 求得，振幅取自 analytic signal。

| 參數 | 意義 |
|---|---|
| `x`、`t` | 視窗：至少 8 個樣本，等間隔。 |
| `band`、`reference` | `(low, high)`，以及 "continuity" 規則要靠近的頻率，單位是 `1 / t` 的單位。 |
| `repeats`、`n_ensemble`、`noise_std` | 重複次數；每次 CEEMD 的雜訊抽樣數，每個抽樣以 `+w` 與 `-w` 各用一次；雜訊相對於 `std(x)` 的比例。 |
| `seed` | `None`、整數或 `SeedSequence`：第 `r` 次重複由 `numpy.random.SeedSequence(seed)`（或傳入的那個）的第 `r` 個 child 抽樣，與 `eemd(..., seed=child)` 完全相同。`Generator` 會自己產生 child，所以相同的 generator 給出相同的結果。 |
| `n_jobs`、`chunk` | worker 數（與 `eemd` 相同）與每批在 kernel 上計算的重複次數；兩者都不改變結果。 |

**丟出** `ValueError`：視窗不符合 `eemd` 的要求或不是等間隔、個數不是至少為 1 的整數（`lag` 至少為 2）、`noise_std` 為負或非有限值、未知的 `rule`、`band` 不是 `low <= high` 的兩個有限頻率、`reference` 不是有限的數、`post` 不是 `True` 或 `False`，或 `seed` 是其他種類。

### `RepeatResult`

| 欄位 | 型別 | 意義 |
|---|---|---|
| `found` | `ndarray (repeats,)` bool | 有某個成分的中位頻率落在 band 內。 |
| `component` | `ndarray (repeats,)` int | 選中的 IMF 所在的列。 |
| `freq`、`amp` | `ndarray (repeats, n)` | 它的頻率與振幅。 |
| `medians` | `ndarray (repeats,)` | `freq` 在視窗上的中位數。 |

`found` 為 false 的重複，其他欄位都是零。

### `FOLLOW_RULES`

`repeat_ceemd` 的 `rule` 可接受的值：`("continuity", "energy")`。

## 內插

### `natural_cubic_spline`

```python
natural_cubic_spline(xk, yk, xq) -> ndarray
```

在查詢位置 `xq` 上計算通過節點 `(xk, yk)` 的 natural cubic spline（兩端節點的二階導數為零），以 Thomas algorithm 解三對角方程組。超出 `[xk[0], xk[-1]]` 的部分，會把兩端的區段延伸出去。
**丟出** `ValueError`：節點少於 2 個、`len(xk) != len(yk)`、`xk` 或 `yk` 不是 1 維、`xk` 不是嚴格遞增，或 `xk`、`yk`、`xq` 含 NaN 或無限大。

**可選的加速。** 三對角求解（一個 Python 迴圈）與在每個查詢點上對 spline 求值，是 `emd` 最大的兩項成本。安裝 numba（`pip install ".[fast]"`）並設定環境變數 `HHT_NUMBA=1`，就會把這兩者編譯起來，用的是同樣的程式碼、不開 `fastmath`，浮點運算會維持原本的順序。程式碼只用加、乘、除（三次方寫成 `a*a*a` 而不是 `pow`，`pow` 的最後一個 bit 取決於平台的數學函式庫），所以兩條路徑的數字到最後一個 bit 都相同；`tests/test_spline_accel.py` 要求這一點，[bench_parallel.py](bench_parallel.py) 的 `numba` 部分會印出 `array_equal` 的比對。預設關閉，因為 import numba 與編譯約需一秒，比一次短的分解還久；若設了 `HHT_NUMBA=1` 卻沒裝 numba，第一次呼叫會丟出 `ImportError`，而不是悄悄走慢的路徑。`n_jobs > 1` 的 worker 行程會繼承這個變數。編譯後的求值只接受遞增排列的查詢點（EMD 傳入的就是這種）；其他的 `xq`（未排序或不是 1 維）會像沒設 `HHT_NUMBA` 時一樣由 NumPy 求值。

## 套件 metadata

`hht.__version__` 是已安裝 distribution 的版本；若是從未安裝的原始碼目錄匯入，則為 `"0+unknown"`。

### `backend`

```python
backend() -> str
```

編譯式核心處理呼叫時回傳 `"core"`，由 NumPy 程式碼處理時回傳 `"reference"`。由環境變數 `HHT_CORE` 決定：`auto`（預設）在核心已建置時使用它，`0` 不使用，`1` 要求使用，若無法使用則丟出 `RuntimeError`（並說明原因：未建置、無法載入，或是為另一個版本建置的），而不是退回 NumPy。每次呼叫都會重新判斷；但函式庫能否載入，每個 process 只在第一次呼叫時檢查一次，所以建置前就已啟動的 process 會繼續回報 `"reference"`。

**建置核心。** `pip install` 不會編譯它。每份安裝建置一次：

```powershell
python -m hht._build_core
```

它需要 C 編譯器（Windows 上是透過 Visual Studio Build Tools 的 MSVC，否則是 `$CC`、`gcc`、`clang` 或 `cc`），把
`_lib/hhtcore.dll`（`.so`、`.dylib`）寫進已安裝的套件並印出路徑；失敗時以非零狀態結束並印出原因。`src/hht/_c`
有任何變動後都要重新建置，包含 `hht` 的升級：建置時會在函式庫旁記下原始碼的 digest，載入器會拒絕用其他原始碼建出的
函式庫。要安裝哪些編譯器、怎麼確認結果，以及錯誤訊息與處理方式，見
[user_guide.zh-TW.md](user_guide.zh-TW.md#安裝與建置編譯式核心)。

**環境變數。** 全部都是選用的：

| 變數 | 由誰讀取 | 作用 |
|---|---|---|
| `HHT_CORE` | 每次公開呼叫 | `auto`（預設）、`0` 或 `1`，如上；其他值丟出 `ValueError` |
| `HHT_LIBRARY` | 載入器與建置，import 時 | 要載入、以及建置時要寫入的函式庫路徑，取代 `_lib/hhtcore.*`（供 sanitizer build，或 `site-packages` 不可寫入的安裝使用）；路徑錯誤時核心不可用 |
| `HHT_NUMBA` | NumPy reference | `1` 用 numba 編譯它的 spline（[natural_cubic_spline](#natural_cubic_spline)）；對核心沒有作用 |
| `HHT_WERROR` | `python -m hht._build_core` | `1` 把編譯器警告視為錯誤 |
| `CC` | `python -m hht._build_core` | MSVC 之後第一個嘗試的編譯器 |

## 錯誤

函式庫只丟標準例外：

| 例外 | 時機 |
|---|---|
| `ValueError` | 訊號、時間軸或選項超出函式接受的範圍（各函式的情況見上文）。 |
| `TypeError` | 傳給 `EMDOptions.coerce`（也就是 `emd_options`）的不是 `None`、mapping 或 `EMDOptions`。 |
