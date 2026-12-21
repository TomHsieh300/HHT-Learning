# 編譯式核心

套件的熱點路徑，也就是極值、spline envelope、sifting、ensemble 方法的迴圈，以及[即時教學](realtime_hht.zh-TW.md)中重複 CEEMD 的 Hilbert transform 階段，各有兩份實作：NumPy 程式碼（**reference**，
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
Kernels 介面          _kernels.py：find_extrema、spline、sift_rows、emd_rows、analytic_rows、follow_rows；open_kernels(n_jobs)
  |                         |
ReferenceKernels         CoreKernels
_reference.py            _core.py   <- 唯一 import ctypes 的模組
（NumPy 程式碼，原地）       |
                         src/hht/_c/   extrema, spline, envelope, sift, emd, fft, analytic, phase, follow
```

Kernel 以一批 row 為單位：`emd_rows` 分解矩陣的每一 row，`sift_rows` 取每一 row 的第一個 IMF。`eemd`、`ceemd`、`ceemdan`
用 NumPy 抽雜訊、組出一批 row、交給 kernel，再依 trial 順序合併結果；由這兩個呼叫組成的新分解方法不需要新的 C 程式碼。
`decompose` 以 registry（`hht.methods.METHODS`）查出方法。

`follow_rows` 取一批 repeat 的各個 component，也就是形狀為 `(repeats, components, n)` 的陣列，對每個 repeat 做追蹤器所做的事：
對每個 component 以 FFT 求 analytic signal、unwrapped phase、instantaneous frequency 的中位數，再選 component（中位數落在頻帶內、
且最接近參考頻率的第一個，或能量最大的那個），並取出該 component 的頻率與振幅。每個 repeat 回傳：是否找到 component、是哪一個、整個窗口上的頻率與振幅、
以及該頻率的中位數；頻帶內沒有 component 的 repeat 全為零。`analytic_rows` 則單獨求矩陣各 row 的 analytic signal。
核心的 FFT 接受任何長度：prime factor 只有 2、3、5 的長度（250、500、2500）用 radix 4、2、3、5 的 Stockham FFT，其餘長度（844 = 4 · 211）在這個 FFT 之上用
Bluestein 演算法。轉換所需的表（twiddle factor，Bluestein 還有 chirp 及其頻譜）每次呼叫建一次，放在 NumPy 擁有的 buffer 中，之後只讀，因此各 thread 共用。

## 記憶體規則

* 核心從不配置、釋放或回傳指標。每個 buffer，包含 scratch 空間，都由 NumPy 配置、由 NumPy 釋放；C 函式只在橋接層傳入的大小之內讀寫，
  大小由 `hht_scratch_doubles(n)` 與 `hht_scratch_ints(n)` 決定；Hilbert 階段另有 `hht_plan_doubles(n)`（FFT 的表，由 `hht_plan_build` 建立，
  所有 thread 唯讀共用）與 `hht_analytic_scratch_doubles(n)`、`hht_follow_scratch_doubles(n)`（每個 thread 一塊）。因此沒有可洩漏的東西，也沒有可能失敗的配置。
* 沒有全域或 static 的可變狀態。每次呼叫（每個 thread）都有自己的 scratch。
* 每個函式都回傳 status。不遞增的 knot 與 reference 一樣得到 `ValueError`；錯誤的 buffer 大小在 C 程式碼執行前就被橋接層拒絕。
  極值太少只是結束分解，不是錯誤。
* 大小與索引都是 `int64_t`。

## 決定性

各 row 彼此獨立、各自寫在自己的位置，所以結果與執行它們的 thread 數、以及 row 如何切分無關。對 trial 的加總在 NumPy 中依 trial 順序進行。
因此 `n_jobs` 只改變時間。核心與 reference 的分解到最後一個位元都相同（測試對每一種選項組合要求 `assert_array_equal`）：
兩邊以相同順序做相同的運算，停止準則的平方和從第一個樣本加到最後一個，spline 的三次方寫成 `a*a*a`，linear envelope 自己寫出，
而核心在關閉 contraction 下建置。這很重要，因為 sifting 會做離散的決策，與門檻比較的加總只要差最後一個位元，sift 次數就會改變。

`follow_rows` 也是如此：每個 repeat 寫在自己的位置，thread 數與 repeat 如何切成區塊都不會改變結果的任何一個位元（測試以 `assert_array_equal`
比較 1、2、3、8、40 個 thread）。對 NumPy 程式碼，頻率在語料上一致到 1e-12 Hz，振幅一致到 1e-10，analytic signal 在長度至多 4099（含質數）時一致到 1e-11（兩邊的 FFT 不同）。
有三個離散決策原則上可能在捨入邊界上不同：相位的步階幾乎正好是半圈（`unwrap`）、中位數頻率正好落在頻帶邊緣、
以及兩個 component 分數相同（兩邊都取第一個；能量以相同順序相加）。若轉換留下 -0，`atan2(0, -0)` 會變成 π，所以核心把 analytic signal 的每個零都變成 +0；
NumPy 的 FFT 對某些長度（211、844）的靜音 row 會給出 -0，但這樣的 row 的中位數頻率仍是 0，所以選擇相同。

## 哪些不在 C 裡，以及原因

* **公開的 Hilbert transform：`analytic_signal`、`instantaneous_frequency` 與頻譜。** 它們留在 NumPy：一次呼叫就是 NumPy 已編譯的 pocketfft 的一次 FFT，
  核心的 FFT 在單一 thread 上並不比它快（`analytic_rows` 的速度見[速度](#速度)）。核心在即時教學中得到的，是整個階段 `follow_rows`：它在所有 thread 上執行而不是在呼叫端的 thread，
  unwrap、中位數與選擇也不經過中間陣列。
* **重複 CEEMD 的雜訊。** 它由 `numpy.random.default_rng` 對每個 `SeedSequence` child 抽出。要在 C 中得到同一組抽樣，需要在 C 中實作 NumPy 的 SeedSequence、PCG64 與 ziggurat 取樣器，
  連同它們的表以及平台的 `log` 與 `exp`。它只占 250 個樣本一個 repeat 的 1.1 ms 中約 0.03 ms（見 [realtime_hht.zh-TW.md](realtime_hht.zh-TW.md)），所以留在 NumPy。
* **頻譜的分格。** 對六個 IMF、每個 20000 個樣本的 `hilbert_spectrum` 做 profile（`python docs/solutions/core_speed.py spectrum`），
  分格（`_add_sparse`）占 14 % 的時間，FFT 占 18 %，排序占 10 %，`unwrap` 與 `angle` 占 13 %，其餘是格點的除法。把分格搬到 C 最多快 1.2 倍，
  而且必須把每個格子的權重分組加總，才會與 NumPy 版逐位元相同。

## 速度

每次呼叫的毫秒數，取七輪的中位數，兩欄在各輪中交錯執行；機器為 Windows 11、MSVC。最後一欄是最低與最高的一輪。`n_jobs=None` 在兩個 backend 上都是
串列執行，所以沒有 `n_jobs` 的列與 `n_jobs=1` 的列是同一個計算。由 `python docs/solutions/core_speed.py` 在其他程式閒置的機器上產生；機器忙碌時，
尤其是 reference 欄可能加倍。

| 函式 | reference ms | 核心 ms | 倍數 | 各輪範圍，reference / 核心 ms |
|---|---:|---:|---:|---|
| find_extrema (n=2000) | 0.027 | 0.014 | 2.0x | 0.027-0.028 / 0.014-0.014 |
| natural_cubic_spline (200 knots, 2000 queries) | 0.262 | 0.019 | 13.6x | 0.259-0.268 / 0.019-0.020 |
| emd (n=2000) | 9.280 | 0.461 | 20.1x | 8.943-11.355 / 0.449-0.467 |
| emd (n=20000) | 125.361 | 7.545 | 16.6x | 112.605-131.858 / 7.346-8.299 |
| emd, rilling/none/linear (n=2000) | 70.201 | 12.144 | 5.8x | 68.412-77.942 / 11.784-12.772 |
| eemd (n=2000, 20 draws) | 243.824 | 12.521 | 19.5x | 235.831-370.598 / 12.072-15.100 |
| eemd complementary (n=2000, 20 draws) | 499.120 | 25.047 | 19.9x | 485.633-1179.789 / 24.248-26.584 |
| ceemdan (n=2000, 20 draws) | 525.396 | 32.173 | 16.3x | 514.762-1312.239 / 30.559-36.723 |
| eemd (n=2000, 20 draws, n_jobs=1) | 250.863 | 12.946 | 19.4x | 229.838-644.435 / 12.414-16.393 |
| ceemdan (n=2000, 20 draws, n_jobs=1) | 528.070 | 29.336 | 18.0x | 503.410-1312.166 / 27.341-32.010 |
| decompose method=ceemd (n=2000, 20 draws) | 509.895 | 25.594 | 19.9x | 484.130-1314.667 / 23.405-27.141 |
| analytic_signal (n=2000) | 0.045 | 0.046 | 1.0x | 0.045-0.093 / 0.046-0.047 |
| instantaneous_frequency (n=2000) | 0.133 | 0.136 | 1.0x | 0.133-0.448 / 0.132-0.138 |
| hilbert_spectrum (6 IMFs, n=20000) | 40.845 | 40.663 | 1.0x | 35.938-127.817 / 35.870-45.023 |
| marginal_spectrum (n_freq=128) | 0.656 | 0.671 | 1.0x | 0.638-1.496 / 0.654-0.676 |

個別偏慢的輪次（多半在 reference）來自機器上的其他程式，影響範圍，不影響中位數。不在 C 裡的函式停在 1.0。

即時 CEEMD 的 Hilbert 階段，單一 thread，64 個 repeat、每個 9 個分量，以及 576 列（`python docs/solutions/core_speed.py hilbert`）：

| function | reference ms | core ms | speed-up | range over the rounds, reference / core ms |
|---|---:|---:|---:|---|
| follow_rows (64 repeats of 9 components, n=250) | 15.489 | 7.299 | 2.1x | 14.466-15.938 / 7.195-9.043 |
| analytic_rows (576 rows, n=250) | 3.671 | 4.060 | 0.9x | 3.435-3.917 / 3.991-4.432 |
| follow_rows (64 repeats of 9 components, n=500) | 29.613 | 13.933 | 2.1x | 28.944-31.815 / 13.420-14.521 |
| analytic_rows (576 rows, n=500) | 7.352 | 6.988 | 1.1x | 7.241-8.135 / 6.841-7.186 |
| follow_rows (64 repeats of 9 components, n=844) | 82.198 | 84.867 | 1.0x | 74.773-86.777 / 81.858-93.409 |
| analytic_rows (576 rows, n=844) | 42.135 | 72.751 | 0.6x | 39.271-42.629 / 69.190-76.266 |
| follow_rows (64 repeats of 9 components, n=2500) | 247.571 | 82.224 | 3.0x | 199.101-315.429 / 78.334-93.109 |
| analytic_rows (576 rows, n=2500) | 88.074 | 117.043 | 0.8x | 67.892-90.797 / 100.682-138.211 |

在 250、500 與 2500 點時，`follow_rows` 比 NumPy 的階段快，省下中間陣列與 unwrap；844 點時兩者相當。單獨的 `analytic_rows` 並不比 pocketfft 快：長度含大質因數時（844 = 4 x 211），核心用 Bluestein 演算法，成本約等於兩次較長的 5-smooth 長度的轉換，因此在那裡較慢（0.6 倍）。即時教學中的收益來自讓這個階段在所有 thread 上執行，不是來自轉換本身。


`docs/bench_parallel.py` 的大小，兩輪、串列（`python docs/solutions/core_speed.py big`）：

| 函式 | reference ms | 核心 ms | 倍數 |
|---|---:|---:|---:|
| eemd (n=2000, 100 draws) | 1230 | 66.0 | 19x |
| ceemdan (n=2000, 100 draws) | 2412 | 159.7 | 15x |
| eemd (n=20000, 100 draws) | 11930 | 872 | 14x |

`docs/` 教學腳本的端到端時間，各執行一次（`python docs/solutions/core_speed.py demos`）：

| 腳本 | reference s | 核心 s | 倍數 |
|---|---:|---:|---:|
| demo_emd_algorithms.py | 9.0 | 2.4 | 3.8x |
| demo_ensemble.py | 69.5 | 5.7 | 12.3x |
| demo_realtime.py | 345.3 | 24.0 | 14.4x |
| demo_hilbert_spectrum.py | 1.9 | 1.8 | 1.1x |
| demo_user_guide.py | 12.2 | 2.0 | 6.1x |

Ensemble 方法的加速是 C 迴圈本身的：預設是串列執行，`n_jobs` 再加上 thread（thread 的比例見 [realtime_hht.zh-TW.md](realtime_hht.zh-TW.md)
中即時 CEEMD 的一節）。呼叫的時間大多花在 FFT、排序與分格時，例如 Hilbert spectrum，核心不會改變什麼。`demo_realtime.py` 那一列是在 Hilbert 階段移到 C 之前量的，尚未重量。

## 驗證

* `tests/test_kernels.py`、`tests/test_ensemble_backends.py`、`tests/test_realtime_batched.py`：核心對 reference，涵蓋語料、八種選項組合、
  退化訊號、不等間距時間、錯誤的 knot；重建；與 thread 數無關。
* `tests/c/run_sanitizers.sh`：用剛好大小的 buffer 的獨立 driver，在 AddressSanitizer、UBSan、LeakSanitizer 下執行（已安裝時也用 valgrind）；
  在 AddressSanitizer 下，scratch buffer 的各陣列之間有被標為 poisoned 的空隙。
* `tests/test_memory.py`：數百次呼叫之間 resident memory 不增長，包含失敗的路徑。
* `tests/test_follow_rows.py`、`tests/test_follow_core.py`：`analytic_rows` 與 `follow_rows` 對 NumPy oracle，涵蓋兩種規則、平手、頻帶邊界、lag 與長度的限制、至 4099 的 FFT 長度（含大質數）；1、2、3、8、40 個 thread 的結果逐位元相同。
* `tests/c/driver_hilbert.c`：以剛好大小的 buffer 測 FFT、unwrap、median 與選擇，plan 與 scratch 的大小有固定值，拒絕的情形也檢查；新原始碼的每一行都被執行，AddressSanitizer 下 poisoned 的空隙會被寫入。
* 對 `fft.c`、`analytic.c`、`phase.c`、`follow.c`、`scratch.c` 的 `tools/mutate_c.py`：274 個 mutant 中 262 個被抓到。其餘 12 個結果相同：比較移到平手點、兩個分支給出同一個值的 `<` 換成 `<=`、`>` 換成 `>=`（`phase.c`：剛好半圈的跳變的 unwrap、median 的極值、`phase_rate` 的下標）、模一圈的 `+π` 換成 `-π`、radix 4 對兩個 radix-2 階段（同一個轉換，捨入不同），以及 `fft.c` 迴圈中多寫一個相鄰 scratch 槽位的 `<` 換成 `<=`（該槽位之後會被覆寫）。
* `tools/crap.py`、`tools/mutate_c.py`：Python 函式的 CRAP，以及對 C 原始碼的 mutation 測試。
