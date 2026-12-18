# 編譯式核心

套件的熱點路徑，也就是極值、spline envelope、sifting 與 ensemble 方法的迴圈，各有兩份實作：NumPy 程式碼（**reference**，
正確性的定義）與 C 函式庫（**核心**）。公開函式不論用哪一份都相同；`hht.backend()` 會說明下一次呼叫由哪一份服務。

* [建置與選擇](#建置與選擇)
* [分層](#分層)
* [記憶體規則](#記憶體規則)
* [決定性](#決定性)
* [哪些不在 C 裡，以及原因](#哪些不在-c-裡以及原因)
* [速度](#速度)
* [驗證](#驗證)

## 建置與選擇

```powershell
python -m hht._build_core
```

這個指令用找到的第一個編譯器（先 `$CC`，再 gcc、clang、cc；Windows 上先找 Visual Studio build tools 的 MSVC）把
`src/hht/_c/*.c` 編成 `src/hht/_lib/` 下的函式庫，並關閉 floating-point contraction 與 fast-math，因為核心要與 reference 在捨入誤差內一致。
`HHT_WERROR=1` 把警告視為錯誤。`pip install` 本身不需要編譯器：沒有函式庫的安裝就在 reference 上執行。

環境變數 `HHT_CORE` 在每次呼叫時讀取：

| 值 | 意義 |
|---|---|
| `auto`（預設） | 函式庫已建置且能載入時用核心，否則用 reference |
| `0` | 一律用 reference |
| `1` | 用核心，否則丟出 `RuntimeError` 並說明原因：未建置、無法載入，或為另一版介面所建 |

必須用到核心的執行（CI 的 `core` job）設 `HHT_CORE=1`，核心缺席時整個執行失敗，而不是悄悄地測試 reference。

## 分層

```text
公開 API              驗證、選項物件、結果型別、文件   (decomposition.py, ensemble.py, ...)
  |
Kernels 介面          _kernels.py：find_extrema、spline、sift_rows、emd_rows；open_kernels(n_jobs)
  |                         |
ReferenceKernels         CoreKernels
_reference.py            _core.py   <- 唯一 import ctypes 的模組
（NumPy 程式碼，原地）       |
                         src/hht/_c/   extrema, spline, envelope, sift, emd
```

Kernel 以一批 row 為單位：`emd_rows` 分解矩陣的每一 row，`sift_rows` 取每一 row 的第一個 IMF。`eemd`、`ceemd`、`ceemdan`
用 NumPy 抽雜訊、組出一批 row、交給 kernel，再依 trial 順序合併結果；由這兩個呼叫組成的新分解方法不需要新的 C 程式碼。
`decompose` 以 registry（`hht.methods.METHODS`）查出方法。

## 記憶體規則

* 核心從不配置、釋放或回傳指標。每個 buffer，包含 scratch 空間，都由 NumPy 配置、由 NumPy 釋放；C 函式只在橋接層傳入的大小之內讀寫，
  大小由 `hht_scratch_doubles(n)` 與 `hht_scratch_ints(n)` 決定。因此沒有可洩漏的東西，也沒有可能失敗的配置。
* 沒有全域或 static 的可變狀態。每次呼叫（每個 thread）都有自己的 scratch。
* 每個函式都回傳 status。不遞增的 knot 與 reference 一樣得到 `ValueError`；錯誤的 buffer 大小在 C 程式碼執行前就被橋接層拒絕。
  極值太少只是結束分解，不是錯誤。
* 大小與索引都是 `int64_t`。

## 決定性

各 row 彼此獨立、各自寫在自己的位置，所以結果與執行它們的 thread 數、以及 row 如何切分無關。對 trial 的加總在 NumPy 中依 trial 順序進行。
因此 `n_jobs` 只改變時間。核心與 reference 在捨入誤差內一致（測試對語料要求 1e-9），但不是逐位元相同：sifting 會做離散的決策，
最後一位元的加總差異原則上可能翻轉其中一個。

## 哪些不在 C 裡，以及原因

* **Hilbert transform、analytic signal、instantaneous frequency。** FFT 已經是編譯過的（NumPy 的 pocketfft），其餘只是幾個向量化呼叫；
  量測到的比值是 1.0（見[速度](#速度)）。
* **頻譜的分格。** 對六個 IMF、每個 20000 個樣本的 `hilbert_spectrum` 做 profile（`python docs/solutions/core_speed.py spectrum`），
  分格（`_add_sparse`）占 14 % 的時間，FFT 占 18 %，排序占 10 %，`unwrap` 與 `angle` 占 13 %，其餘是格點的除法。把分格搬到 C 最多快 1.2 倍，
  而且必須把每個格子的權重分組加總，才會與 NumPy 版逐位元相同。

## 速度

每次呼叫的毫秒數，取五輪的中位數，兩欄在各輪中交錯執行；機器為 Windows 11、MSVC、22 個 thread（`n_jobs=None`）。最後一欄是最低與最高的
一輪，因為桌上型機器的速度會漂移。由 `python docs/solutions/core_speed.py` 產生。

| 函式 | reference ms | 核心 ms | 倍數 | 各輪範圍，reference / 核心 ms |
|---|---:|---:|---:|---|
| find_extrema (n=2000) | 0.055 | 0.025 | 2.2x | 0.048-0.081 / 0.025-0.029 |
| natural_cubic_spline (200 knots, 2000 queries) | 0.466 | 0.034 | 13.7x | 0.457-0.743 / 0.034-0.038 |
| emd (n=2000) | 17.220 | 0.800 | 21.5x | 16.773-19.530 / 0.715-1.109 |
| emd (n=20000) | 217.257 | 13.231 | 16.4x | 192.000-239.621 / 12.658-14.636 |
| emd, rilling/none/linear (n=2000) | 143.576 | 21.144 | 6.8x | 113.216-270.597 / 19.338-21.480 |
| eemd (n=2000, 20 draws) | 858.523 | 22.080 | 38.9x | 435.109-879.103 / 19.425-23.223 |
| eemd complementary (n=2000, 20 draws) | 1748.409 | 42.690 | 41.0x | 852.357-1862.476 / 39.470-45.209 |
| ceemdan (n=2000, 20 draws) | 1568.150 | 115.111 | 13.6x | 1035.344-1882.352 / 57.325-121.823 |
| decompose method=ceemd (n=2000, 20 draws) | 1727.085 | 94.580 | 18.3x | 953.572-1861.781 / 43.307-97.110 |
| analytic_signal (n=2000) | 0.208 | 0.212 | 1.0x | 0.128-0.212 / 0.094-0.221 |
| instantaneous_frequency (n=2000) | 0.641 | 0.660 | 1.0x | 0.313-0.654 / 0.259-0.668 |
| hilbert_spectrum (6 IMFs, n=20000) | 147.837 | 166.892 | 0.9x | 95.327-162.855 / 80.316-178.744 |
| marginal_spectrum (n_freq=128) | 1.986 | 2.223 | 0.9x | 1.264-2.286 / 1.093-2.404 |

Ensemble 方法的 reference 欄範圍很寬；那裡兩個中位數的比值約有兩倍的不確定度，核心欄則穩得多。不在 C 裡的函式停在 1.0，
它們之間的差異是雜訊。

`docs/bench_parallel.py` 的大小，兩輪（`python docs/solutions/core_speed.py big`）：

| 函式 | reference ms | 核心 ms | 倍數 |
|---|---:|---:|---:|
| eemd (n=2000, 100 draws) | 2594 | 58.9 | 44x |
| ceemdan (n=2000, 100 draws) | 5595 | 134.9 | 41x |
| eemd (n=20000, 100 draws) | 31612 | 1730 | 18x |

`docs/` 教學腳本的端到端時間，各執行一次（`python docs/solutions/core_speed.py demos`）：

| 腳本 | reference s | 核心 s | 倍數 |
|---|---:|---:|---:|
| demo_emd_algorithms.py | 11.4 | 2.1 | 5.4x |
| demo_ensemble.py | 118.3 | 6.7 | 17.5x |
| demo_realtime.py | 613.9 | 21.8 | 28.2x |
| demo_hilbert_spectrum.py | 1.7 | 1.5 | 1.1x |
| demo_user_guide.py | 12.1 | 2.1 | 5.8x |

Ensemble 方法的加速來自 C 迴圈與 thread 兩者合起來；`n_jobs=1` 時核心只用一個 thread。呼叫的時間大多花在 FFT、排序與分格時，
例如 Hilbert spectrum，核心不會改變什麼。

## 驗證

* `tests/test_kernels.py`、`tests/test_ensemble_backends.py`、`tests/test_realtime_batched.py`：核心對 reference，涵蓋語料、八種選項組合、
  退化訊號、不等間距時間、錯誤的 knot；重建；與 thread 數無關。
* `tests/c/run_sanitizers.sh`：用剛好大小的 buffer 的獨立 driver，在 AddressSanitizer、UBSan、LeakSanitizer 下執行（已安裝時也用 valgrind）；
  在 AddressSanitizer 下，scratch buffer 的各陣列之間有被標為 poisoned 的空隙。
* `tests/test_memory.py`：數百次呼叫之間 resident memory 不增長，包含失敗的路徑。
* `tools/crap.py`、`tools/mutate_c.py`：Python 函式的 CRAP，以及對 C 原始碼的 mutation 測試。
