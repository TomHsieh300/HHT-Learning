# 使用指南：從訊號到 Hilbert spectrum

用單一入口 `decompose` 走完整條流程：選方法、取得 IMF、讀出頻率、建出頻譜。這是操作指南，不是推導；理論在[教材](../README.zh-TW.md#教材)，每個函式的規格在 [api.zh-TW.md](api.zh-TW.md)。方法比較、可重現性表、成本倍數與常見陷阱中的數字由 [demo_user_guide.py](demo_user_guide.py) 印出；平行與 numba 的計時由 [bench_parallel.py](bench_parallel.py) 印出；記憶體的數字則由隨附的公式算出。

* [安裝與建置編譯式核心](#安裝與建置編譯式核心)
* [五行完成整條流程](#五行完成整條流程)
* [一個呼叫，四種方法](#一個呼叫四種方法)
* [同一個訊號跑過四種方法](#同一個訊號跑過四種方法)
* [該用哪一種方法？](#該用哪一種方法)
* [可重現性與成本](#可重現性與成本)
* [常見陷阱](#常見陷阱)
* [重現這些數字](#重現這些數字)

## 安裝與建置編譯式核心

需要 Python 3.10 以上，執行時唯一的相依套件是 NumPy（1.25 以上）。在 checkout 中：

```powershell
pip install .            # 當成函式庫使用
pip install -e ".[dev]"  # 開發用：editable 安裝，含 pytest 與 matplotlib
```

這樣每個函式都能用：沒有編譯式核心時，它們在 NumPy 程式碼上執行。編譯式核心讓 `emd`、`eemd`、`ceemd` 與
`ceemdan` 快 6 到 20 倍（[compiled_core.zh-TW.md](compiled_core.zh-TW.md#速度)）。`pip install` 不會編譯它，
安裝後要建置一次：

```powershell
python -m hht._build_core
```

成功時，指令會印出寫入的函式庫路徑，例如 `...\src\hht\_lib\hhtcore.dll`（Linux 是 `hhtcore.so`，macOS 是
`hhtcore.dylib`）。它放在已安裝套件的 `_lib` 資料夾：editable 安裝時在 checkout 裡，否則在 `site-packages` 裡，
所以那個資料夾必須可寫入（virtual environment 可以）。若不可寫入，建置與執行時都把 `HHT_LIBRARY`
設成一個可寫入的路徑：建置會把函式庫寫到那裡，套件也從那裡載入。wheel 永遠不含這個函式庫，
因為那會把 wheel 綁在單一平台上；每個安裝各自建置。

### C 編譯器

| 系統 | 要安裝什麼 | 怎麼被找到 |
|---|---|---|
| Windows | Visual Studio Build Tools（或 Visual Studio），勾選工作負載「使用 C++ 的桌面開發」（Desktop development with C++），它會帶入元件「MSVC x64/x86 build tools」 | 透過 `vswhere` 找到，所以不需要 Developer Command Prompt；`PATH` 上已有 `cl` 時直接使用 |
| Windows，沒有 MSVC | `PATH` 上的 gcc 或 clang（MinGW-w64、LLVM） | 在 MSVC 之後嘗試 |
| macOS | Command Line Tools：`xcode-select --install` | `clang` / `cc` |
| Linux | 發行版的 gcc，例如 `sudo apt install build-essential` | `gcc` |

搜尋順序是 MSVC（僅 Windows），接著 `$CC`、`gcc`、`clang`、`cc`。要指定編譯器就設 `CC`：PowerShell 中
`$env:CC = "clang"`，POSIX shell 中 `CC=clang python -m hht._build_core`。Windows 上先用 MSVC，是因為 MinGW gcc
建出的函式庫可能要 `PATH` 上有 MinGW 的 runtime DLL 才能載入。

### 確認有用到核心

```powershell
python -c "import hht; print(hht.backend())"
```

`core` 表示由編譯式核心服務呼叫，`reference` 表示由 NumPy 程式碼服務。建置後要開一個新的 Python process：
執行中的 process 只在第一次呼叫時檢查一次函式庫，之後沿用那個答案。

要強制指定，就在呼叫前設 `HHT_CORE`：`0` 一律用 NumPy；`1` 必須用核心，核心不在時丟出帶原因的
`RuntimeError`；`auto`（預設）在核心能載入時使用它。`backend()` 回報 `reference` 時，`HHT_CORE=1` 也是查出原因最快的方法：

```powershell
$env:HHT_CORE = "1"; python -c "import hht; hht.backend()"; Remove-Item Env:HHT_CORE
```

### 什麼時候要重新建置

* **每次 `src/hht/_c` 有變動之後**，包含帶來變動的 `git pull` 或 `hht` 升級。建置時會在函式庫旁寫下原始碼的
  digest（`hhtcore.dll.sha256`），載入器發現它與現有原始碼不符就拒絕載入，所以過時的函式庫會被回報，而不是
  執行舊程式碼。升級時 `pip` 不會移除函式庫，因為它不是 `pip` 安裝的。手動建置、沒有這個檔案的函式庫不做比對。
  另一個 process（notebook、測試）正在使用函式庫時也能重新建置：新的函式庫先在暫存資料夾編譯好再放到原位，舊的
  被移到一旁，等沒有 process 使用時由之後的建置刪除；建置失敗時舊的函式庫保持原樣。
* **換到另一個作業系統或處理器架構時。** 函式庫是建置它的那台機器的原生程式碼。
* **換新的 Python 版本本身不需要**：函式庫透過 `ctypes` 載入，不依賴 Python 的 ABI。不過把 `hht` 裝進另一個
  Python 的 `site-packages` 是套件的新副本，需要另外建置。

### 疑難排解

| 看到什麼 | 原因 | 怎麼處理 |
|---|---|---|
| `no C compiler found (set CC, or install gcc or clang)` | 沒有 MSVC，`PATH` 上也沒有 `$CC`、`gcc`、`clang`、`cc` | 依上表安裝編譯器，開新的終端機讓 `PATH` 重新載入，再建置一次 |
| `cl failed:` 或 `gcc failed:`，後面接著編譯器輸出 | 原始碼沒有編譯成功 | 後面幾行是編譯器自己的訊息，回報時附上編譯器版本。只有警告不會讓建置失敗，除非設了 `HHT_WERROR=1` |
| 建置時出現 `PermissionError` | 套件資料夾不可寫入（系統的 Python） | 改用 virtual environment 或 editable 安裝 |
| 建置成功後 `backend()` 仍回報 `reference` | 同一個 Python process 在建置前就檢查過，或設了 `HHT_CORE=0` | 開新的 process；取消 `HHT_CORE` |
| `HHT_CORE=1 but the compiled core is unavailable: not built (hhtcore.dll is missing)` | 函式庫不在套件找的位置 | 建置它；若設了 `HHT_LIBRARY`，它指定的是改為載入的檔案，請建置到那個路徑或取消設定 |
| `... could not be loaded (...)` | 檔案存在但系統無法載入：為另一種架構所建，或 MinGW 的 build 缺 runtime DLL | Windows 上用 MSVC 建置，或用這台機器的編譯器建置 |
| `... has ABI version N, expected M` | 函式庫與已安裝的 Python 程式碼來自不同的原始碼 | 重新建置 |
| `... was built from other sources than these` | 建置之後 C 原始碼有變動（`git pull`、升級） | 重新建置 |

## 五行完成整條流程

```python
import numpy as np
from hht import decompose, instantaneous_frequency, hilbert_spectrum, marginal_spectrum

fs = 100.0
t = np.arange(0, 20, 1 / fs)
x = ...                                              # 你的等間隔取樣訊號

res = decompose(x, t, method="ceemdan", n_ensemble=30, seed=0)   # IMF + residue
f = instantaneous_frequency(res.imfs[1], fs)                      # 單一 IMF 的頻率、振幅、相位
hs = hilbert_spectrum(res.imfs, fs, fmax=20.0, trim=100)          # 所有 IMF 的時間–頻率圖
h = marginal_spectrum(hs)                                         # 各頻率上的權重
```

`trim=100` 會把每個 IMF 頭尾各 100 個樣本（這裡是 1 秒）排除：EMD 與以 FFT 實作的 Hilbert transform 在紀錄兩端都不可靠。

## 一個呼叫，四種方法

`decompose(x, t=None, *, method="emd", **options)` 呼叫同名函式，並原封不動回傳其結果：

| `method` | 等同於 | 結果 | 可用的選項 |
|---|---|---|---|
| `"emd"`（預設） | `emd(x, t, ...)` | `EMDResult` | `max_imfs`、`sd_threshold`、`max_sifts`、`stopping`、`theta1`、`theta2`、`alpha`、`boundary`、`interpolation` |
| `"eemd"` | `eemd(x, t, ...)` | `EnsembleResult` | `n_ensemble`、`noise_std`、`complementary`、`max_imfs`、`seed`、`sd_threshold`、`max_sifts`、`emd_options`、`n_jobs` |
| `"ceemd"` | `eemd(x, t, complementary=True, ...)` | `EnsembleResult` | 同 `eemd`，但沒有 `complementary` |
| `"ceemdan"` | `ceemdan(x, t, ...)` | `EnsembleResult` | 同 `eemd`，但沒有 `complementary` |

兩種結果型別都有 `.imfs`（每列一個 IMF，最快的在最前面）與 `.residue`。只有 `EMDResult` 有 `.n_sifts`；只有 `EnsembleResult` 有 `.n_trials` 與 `.imfs_std`。傳入所選方法不接受的選項會得到 `TypeError`。

## 同一個訊號跑過四種方法

測試訊號是 0.5 Hz 的慢速正弦、一段只在 8 秒到 12 秒出現的 12 Hz burst，再加一點白雜訊（標準差 0.05）。這個 burst 是間歇性的，正是讓普通 EMD 發生 mode mixing 的典型做法。四種方法都用 `decompose` 在同一份資料上執行；ensemble 方法用 30 份加雜訊的副本（`ceemd`：15 次 draw，每次以 `+w` 與 `-w` 各用一次）。

| 方法 | 結果型別 | IMF 數 | max&#124;sum − x&#124; | 與慢速正弦的相關 | 與 burst 的相關 | burst 出現在 IMF | 該 IMF 在 burst 之外的 rms |
|---|---|---|---|---|---|---|---|
| `emd` | `EMDResult` | 6 | 4.4e-16 | 0.798 | 0.960 | 1 | 0.043 |
| `eemd` | `EnsembleResult` | 9 | 1.5e-01 | 0.990 | 0.958 | 2 | 0.026 |
| `ceemd` | `EnsembleResult` | 9 | 8.9e-16 | 0.993 | 0.973 | 2 | 0.021 |
| `ceemdan` | `EnsembleResult` | 8 | 4.4e-16 | 0.994 | 0.977 | 2 | 0.023 |

![各方法中與 burst 最吻合的 IMF](figures/guide_methods.png)

表中可以看到：

* **四種方法都找得到 burst**（相關 0.96 到 0.98），所以在這個訊號上，burst 不是區分它們的關鍵。
* **普通 EMD 最處理不好的是慢速正弦。** 在各 IMF 與 residue 之中，與它最吻合者的相關，`emd` 是 0.80，每個 ensemble 方法都是 0.99。
* **雜訊的去向不同。** `emd` 的 burst IMF 是 IMF 1，而且還帶有較多背景雜訊（burst 之外的 rms 為 0.043）。ensemble 方法的 IMF 1 吸收了雜訊，burst 是 IMF 2，它在 burst 之外的 rms 較低（0.021 到 0.026）。
* **`eemd` 不會精確加總。** `imfs.sum(0) + residue` 與 `x` 最多差 0.15，也就是加入雜訊的平均殘留。`ceemd` 把它抵消（到 9e-16），`ceemdan` 依建構方式就是精確的。
* **IMF 的個數不同**（6、9、9、8），所以某方法的 IMF 2 不是另一個方法的 IMF 2。要依內容找出你要的 IMF，就像相關那幾欄所做的。

沒有哪個方法在每一項都勝出。在 burst 之內，burst IMF 的瞬時振幅中位數，`emd` 是 0.51（真實振幅為 0.5），ensemble 方法卻只有 0.31 到 0.38；burst IMF 只含有真實 burst 在該處能量的 0.41 到 0.59（`emd` 是 1.04，因為它也含有雜訊）。其餘一部分落在 IMF 1：`eemd` 是 burst 能量的 18%，`ceemd` 是 14%，`ceemdan` 是 8%。ensemble 方法用振幅的保真度和速度，換來較好的分離與較乾淨的慢速成分。

## 該用哪一種方法？

| 情況 | 方法 | 理由 |
|---|---|---|
| 先看個大概、訊號乾淨，或需要速度 | `emd` | 只分解一次、確定性、重建精確。 |
| 有間歇性成分或雜訊，且希望 IMF 加總等於 `x` | `ceemd` 或 `ceemdan` | mode mixing 較少；重建精確（或在捨入誤差內）。 |
| 同上，且希望 mode 的個數不受雜訊 draw 影響 | `ceemdan` | 每個 mode 都是 `n_ensemble` 次 sift 的平均。它最慢。 |
| 想要各 IMF 在各 trial 之間的離散程度 | `eemd` 或 `ceemd` | 它們回傳 `imfs_std`；`ceemdan` 回傳 `None`。 |
| 單純平均即可，且可接受殘留雜訊 | `eemd` | 最簡單的 ensemble；重建誤差約為 `noise_std * std(x) / sqrt(n_ensemble)` 的量級。 |

這些是出發點，不是規則。請用你的資料判斷結果：IMF 的頻率是否符合預期？改變 `seed` 或 `n_ensemble` 時，令人意外的那幾個 IMF 會不會消失？機制的推導見 [ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md)。

## 可重現性與成本

`emd` 是確定性的。ensemble 方法帶有隨機性，只有固定 `seed` 才能重現：

| 方法 | 同一個 seed 跑兩次的最大 &#124;差異&#124; | seed 1 與 seed 2 的最大 &#124;差異&#124; |
|---|---|---|
| `emd` | 0 | 0 |
| `eemd` | 0 | 0.47 |
| `ceemd` | 0 | 0.42 |
| `ceemdan` | 0 | 0.31 |

結果要被引用時一定要給 `seed`，並同時報告 `n_ensemble` 與 `noise_std`。在只有幾秒的訊號上，不同 seed 之間出現這種大小的差異，表示雜訊輔助的方法對 draw 很敏感，所以要增加 `n_ensemble`，直到你在意的量不再變動為止。

以下的成本是 NumPy reference（`HHT_CORE=0`）的成本。建好編譯式核心（見[安裝與建置編譯式核心](#安裝與建置編譯式核心)）後，`emd`、`eemd`、`ceemd` 與 `ceemdan` 快 6 到 20 倍，下面的 numba 開關也不再適用；見 [compiled_core.zh-TW.md](compiled_core.zh-TW.md#速度)。

成本：ensemble 執行就是 `n_ensemble` 次分解（`ceemd` 是 draw 數的兩倍）。在這個 2000 個樣本、`n_ensemble=30` 的訊號上，`eemd` 與 `ceemd` 約為 `emd` 的 36 倍與 37 倍時間，`ceemdan` 約 63 倍（印出這些數字的那台機器上分別是 0.01 秒、0.37 秒、0.38 秒與 0.65 秒；倍數可作參考，秒數不能）。spline 求解器是 Python 迴圈，所以成本隨紀錄長度增加。

安裝 numba 後，`HHT_NUMBA=1` 會把這個迴圈與 spline 的求值編譯起來（見 [api.zh-TW.md](api.zh-TW.md#natural_cubic_spline)）。[bench_parallel.py](bench_parallel.py) 的 `numba` 部分用同樣的呼叫比較關閉與開啟（三次執行中的第二次，編譯在計時前完成；每次的加速都在 2.2 到 3.8 倍之間），並檢查 IMF 是否相同：

| 呼叫 | `HHT_NUMBA` 未設 | `HHT_NUMBA=1` | 加速 | IMF 相同 |
|---|---|---|---|---|
| `emd`，20000 個樣本 | 0.12 s | 0.04 s | 3.09 倍 | 是 |
| `emd`，1000000 個樣本、4 個 IMF | 6.38 s | 1.75 s | 3.64 倍 | 是 |
| `eemd`，2000 個樣本、30 次 draw | 0.40 s | 0.16 s | 2.55 倍 | 是 |
| `ceemdan`，2000 個樣本、30 次 draw | 0.83 s | 0.34 s | 2.42 倍 | 是 |
| `eemd`，20000 個樣本、30 次 draw | 3.80 s | 1.31 s | 2.90 倍 | 是 |
| `ceemdan`，20000 個樣本、30 次 draw | 8.03 s | 2.88 s | 2.79 倍 | 是 |

只有這兩個步驟被編譯，其餘仍是 NumPy，所以整體快 2 到 4 倍，而不是幾十倍。它與 `n_jobs` 互不相干，兩者可以合用。

**頻譜格子。** 預設 `n_time=None` 時，`hilbert_spectrum` 會建出有 `n_freq * N` 個格的格子，過去每個 IMF 都密集地填一次，是它大部分的時間。現在只要格子每個樣本對應超過 16 個格，套件就只動到有收到權重的格，結果不變；這不需要 numba。`bench_parallel.py spectrum` 把它和密集填入相比（噪訊紀錄的 10 個與 12 個 IMF，`fmax=25`）：

| 樣本數 | 密集填入 | 預設 | 加速 | 各欄位相同 |
|---|---|---|---|---|
| 20000 | 0.108 s | 0.043 s | 2.48 倍 | 是 |
| 200000 | 1.435 s | 0.614 s | 2.34 倍 | 是 |

`n_time` 較粗時格子很小，就用密集填入。

**記憶體。** `ceemdan` 會把每次 draw 的雜訊 mode 全部留在記憶體裡：預設 `max_imfs` 時約為 `n_ensemble * floor(log2(n)) * n * 8` bytes，2 萬個樣本約 0.22 GB，但 100 萬個樣本、預設 100 次 draw 時約 15 GB。紀錄很長時請降低 `n_ensemble` 或 `max_imfs`。

**平行執行。** `n_jobs` 會把 `eemd`、`ceemd` 與 `ceemdan` 的各個 trial 分散到 worker 行程（在編譯式核心上則是 thread，沒有啟動成本），對同一個 `seed`，在同一個 backend 上不論 `n_jobs` 為何，IMF 都 bit-for-bit 相同（`decompose(..., method="ceemdan", n_jobs=8)` 也一樣）。啟動行程池約需一秒，所以只有串列執行需要數秒以上時才划算。[bench_parallel.py](bench_parallel.py) 在 22 核心的機器上以 `n_ensemble=100` 對 reference 計時：

| 方法 | 樣本數 | `n_jobs=1` | 2 | 4 | 8 | 16 | -1（全部 22） |
|---|---|---|---|---|---|---|---|
| `eemd` | 2000 | 1.10 s | 1.28 s | 1.01 s | 0.95 s | 1.48 s | 2.05 s |
| `ceemdan` | 2000 | 5.84 s | 2.19 s | 1.24 s | 1.20 s | 1.82 s | 2.26 s |
| `eemd` | 20000 | 26.4 s | 11.6 s | 5.3 s | 3.2 s | 3.2 s | 3.9 s |
| `ceemdan` | 20000 | 49.0 s | - | - | 6.4 s | - | - |

在較短的 `eemd` 執行上，行程池不划算：2 到 4 個 worker 不比單一行程快，用全部核心反而更慢。在需要數十秒的執行上，8 個 worker 可得到 8.4 倍（`eemd`）與 7.7 倍（`ceemdan`），再多的 worker 並無幫助（16 個與全部核心都沒有更快）。預設請用 4 到 8 這類適中的數字，而不是 `-1`。秒數與機器有關，倍數可作參考。只要啟動方式是 "spawn" 或 "forkserver"（Windows 與 macOS 的預設，Linux 則從 Python 3.14 起），設定 `n_jobs > 1` 的腳本就需要常見的 `if __name__ == "__main__":` 保護。

## 常見陷阱

* **不要對原始訊號直接取 instantaneous frequency。** 對這個雙成分訊號，它在 −4.6 Hz 到 +4.0 Hz 之間亂擺，毫無意義。要先分解，再對單一 IMF 使用：在 burst 之內，`ceemdan` 的 burst IMF 頻率中位數為 11.98 Hz。
* **裁掉兩端。** `hilbert_spectrum(..., trim=...)` 會排除每個 IMF 的端點樣本。`trim=100` 時，無法放上網格的權重是 0.2%（`hs.dropped`）；`dropped` 很大表示輸入不是乾淨的 IMF 集合，或頻率範圍太窄。
* **不要用編號在不同方法或不同 `seed` 之間比較 IMF**（見上文）。
* **Hilbert 部分需要等間隔取樣。** `decompose` 接受不等間隔的 `t`，但 `instantaneous_frequency` 與 `hilbert_spectrum` 假設等間隔，並使用 `fs`。
* **residue 也是分解的一部分。** 慢速成分可能落在 residue 而不是某個 IMF（上面與慢速正弦的相關就是因此把 residue 也算進去）。
* **檢查你沒設定的選項。** 預設值（`sd_threshold=0.05`、mirror 邊界、cubic spline、`noise_std=0.2`、`n_ensemble=100`）是合理的起點，但並沒有為你的資料調過；EMD 那幾項的影響在 [emd_algorithms.zh-TW.md](emd_algorithms.zh-TW.md) 中量測過，ensemble 那幾項在 [ensemble_emd.zh-TW.md](ensemble_emd.zh-TW.md)。

## 重現這些數字

```powershell
python docs/demo_user_guide.py
```

約需 30 秒，會印出本指南中的每個數字，並寫出 `docs/figures/guide_methods.png`。計時結果與機器有關。
