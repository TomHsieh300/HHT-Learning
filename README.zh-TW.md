# HHT-Learning

一個 **from-scratch、僅使用 NumPy** 的 Hilbert–Huang Transform（經驗模態分解 + Hilbert 頻譜分析）實作，
作為學習專案，並附有詳細教材，說明每個步驟*為什麼*成立。

*English: [README.md](README.md)*

動機來自實務：分析長的、非穩態的、有雜訊的時間序列的頻率演化
（最初是頻率漂移的 mHz 準週期振盪 QPO 的 X-ray light curve），
而不是把黑盒子的實作當成基準真值。

## 目前進度

| 元件 | 狀態 |
|---|---|
| Natural cubic spline（Thomas algorithm） | 完成，有測試 |
| EMD（sifting、鏡射延拓的 envelope、SD 停止準則） | 完成，有測試 |
| Analytic signal、Hilbert transform | 完成，有測試 |
| Instantaneous frequency（phase gradient） | 完成，有測試 |
| Hilbert spectrum、marginal spectrum | 完成，有測試 |
| EEMD、CEEMD、CEEMDAN | 完成，有測試 |
| 編譯式核心 | 選用的 C 核心，涵蓋極值、spline envelope、sifting 與 ensemble 迴圈（`python -m hht._build_core`，見 [docs/compiled_core.zh-TW.md](docs/compiled_core.zh-TW.md)）；NumPy 程式碼仍是 reference 與備援；reference 的 spline 另有選用的 numba 路徑（`HHT_NUMBA=1`） |
| 與 MATLAB `emd` 比對 | 未做：預設值不同，IMF 不會逐值相同 |
| Real-time（sliding window） | 原型與教材在 `docs/`（`_realtime.py`），含重複 1000 次的 CEEMD；不在套件內 |

## 安裝與測試

Python 3.10 以上。唯一的執行期相依套件是 NumPy（1.25 以上）。

若要當成函式庫使用，請先安裝（在 checkout 中執行 `pip install .`，或用 `python -m build` 建 wheel）；
安裝後在任何目錄都能 `import hht`，`hht.__version__` 會回報已安裝的版本。開發時：

```powershell
pip install -e ".[dev]"
python -m pytest
```

可選的加速之一，編譯式核心：`python -m hht._build_core` 用任何 C 編譯器（gcc、clang，或透過 Visual Studio build tools 的 MSVC）編譯 `src/hht/_c`，之後公開函式的 kernel 就在它上面執行，`emd`、`eemd`、`ceemdan` 快 6 到 20 倍（表格見 [docs/compiled_core.zh-TW.md](docs/compiled_core.zh-TW.md#速度)）。沒有編譯器時 `pip install` 照常運作，一切在 NumPy 程式碼上執行；`hht.backend()` 會說明目前使用哪一個，`HHT_CORE=0` 或 `1` 可強制指定。要安裝哪個編譯器、何時要重新建置、錯誤訊息的意思，見 [docs/user_guide.zh-TW.md](docs/user_guide.zh-TW.md#安裝與建置編譯式核心)。

可選的加速之二，加速 reference：`pip install ".[fast]"` （從 checkout 安裝，如上；PyPI 上的 `hht` 是另一個專案）會安裝 numba，設定 `HHT_NUMBA=1` 就會編譯 spline 的三對角求解與求值：在 [docs/bench_parallel.py](docs/bench_parallel.py) 的執行上整體快 2.2 到 3.8 倍，而且該腳本會以 `array_equal` 比對 IMF（見 [docs/api.zh-TW.md](docs/api.zh-TW.md#natural_cubic_spline)）。

教材的示範腳本（`docs/demo_*.py`）另有一個較慢的煙霧測試，確認它們仍能從頭跑到尾
（約 65 分鐘，其中即時教材佔 33 分鐘，真實資料以較少的重複次數佔 11 分鐘；不會重寫圖檔）：

```powershell
python -m pytest -m slow
```

（`pytest` 已設定 `pythonpath = src`，所以不安裝、直接在 checkout 中也能跑測試。）

## 快速上手

```python
import numpy as np
from hht import emd, instantaneous_frequency

fs = 100.0
t = np.arange(0, 10, 1 / fs)
x = np.cos(2 * np.pi * 10 * t) + 2 * np.cos(2 * np.pi * 1 * t)   # 兩個 tone

res = emd(x, t=t)                       # res.imfs (K, N)，res.residue (N,)
f1 = instantaneous_frequency(res.imfs[0], fs=fs)
print(np.median(f1.frequency[100:-100]))  # 約 10.0 Hz（裁掉兩端）
```

若改對原始的 `x` 直接用 `instantaneous_frequency`，得到的頻率會在約 −6 到 +4 Hz 之間擺動。
這就是 HHT 要先分解的原因；見下方教材。

### API

一步步走完整條流程：[docs/user_guide.zh-TW.md](docs/user_guide.zh-TW.md)。完整參考（參數、回傳型別、錯誤）：[docs/api.zh-TW.md](docs/api.zh-TW.md)。套件如何組成
（模組、相依關係、UML 與流程圖）：[docs/architecture.zh-TW.md](docs/architecture.zh-TW.md)。

| 函式 | 用途 |
|---|---|
| `emd(x, t=None, max_imfs=None, sd_threshold=0.05, max_sifts=100, stopping="sd", boundary="mirror", interpolation="cubic")`（`stopping="rilling"` 另有 `theta1`、`theta2`、`alpha`） | 分解成 IMF 與 residue（`EMDResult`） |
| `decompose(x, t=None, *, method="emd", **options)` | 單一入口：`method` 可為 `"emd"`、`"eemd"`、`"ceemd"`、`"ceemdan"`；回傳該方法的結果 |
| `find_extrema(x)` | 內部極大值與極小值的索引 |
| `natural_cubic_spline(xk, yk, xq)` | natural cubic spline 內插 |
| `analytic_signal(x)` | 複數 analytic signal $`x + i\mathcal H[x]`$ |
| `hilbert(x)` | Hilbert transform（analytic signal 的虛部） |
| `instantaneous_frequency(x, fs=1.0)` | 頻率、振幅與相位（`InstantaneousFrequency`） |
| `hilbert_spectrum(imfs, fs, n_freq=128, ...)` | 時頻網格上的能量（或振幅）密度（`HilbertSpectrum`） |
| `marginal_spectrum(hs)` | Hilbert spectrum 對時間的積分 |
| `eemd(x, t, n_ensemble=100, noise_std=0.2, complementary=False, seed=None, emd_options=None, n_jobs=1)` | ensemble EMD；`complementary=True` 即 CEEMD（`EnsembleResult`）；`emd_options`（dict 或 `EMDOptions`）設定內部 EMD 的 `stopping`、`boundary` 等 |
| `EMDOptions(stopping="sd", theta1=0.05, theta2=0.5, alpha=0.05, boundary="mirror", interpolation="cubic")` | 不可變、建構時即驗證的 sifting 選項組合；這些預設值只在這裡定義一次。`EMDOptions.coerce(x)` 接受 `None`、dict 或實例 |
| `ceemdan(x, t, n_ensemble=100, noise_std=0.2, seed=None, emd_options=None, n_jobs=1)` | improved complete ensemble EMD with adaptive noise |

## 教材

每份教材都以英文為主、附繁體中文翻譯。本文中的每個數字與圖，都由表中列出的 `docs/demo_*.py` 腳本重新產生；
習題解答中引用的數字，則由 `docs/solutions/<教材名>.py` 重新產生。EMD 教材解答中的實測計時與機器有關。

| # | 主題 | English | 繁體中文 | 腳本 |
|---|---|---|---|---|
| 0 | HHT 發展史（從這裡開始） | [hht_history.md](docs/hht_history.md) | [繁中](docs/hht_history.zh-TW.md) |  |
| 1 | Fourier 分析（級數、轉換、DFT、window、STFT） | [fourier_analysis.md](docs/fourier_analysis.md) | [繁中](docs/fourier_analysis.zh-TW.md) | `demo_fourier.py` |
| 2 | Wavelet 分析（CWT、Morlet、Haar） | [wavelet_analysis.md](docs/wavelet_analysis.md) | [繁中](docs/wavelet_analysis.zh-TW.md) | `demo_wavelet.py` |
| 3 | Non-linear 與 non-stationary 訊號（名詞的意思、HHT 為什麼在意） | [nonlinear_nonstationary.md](docs/nonlinear_nonstationary.md) | [繁中](docs/nonlinear_nonstationary.zh-TW.md) | `demo_nonlinear_nonstationary.py` |
| 4 | Hilbert transform：定義、性質與範例 | [hilbert_transform_basics.md](docs/hilbert_transform_basics.md) | [繁中](docs/hilbert_transform_basics.zh-TW.md) | `demo_hilbert_theory.py` |
| 5 | Analytic signal | [analytic_signal.md](docs/analytic_signal.md) | [繁中](docs/analytic_signal.zh-TW.md) | `demo_analytic_signal.py` |
| 6 | Hilbert transform 實作面（離散、end effect、causal） | [hilbert_transform.md](docs/hilbert_transform.md) | [繁中](docs/hilbert_transform.zh-TW.md) | `demo_hilbert_if.py` |
| 7 | Bedrosian 定理（analytic signal 何時精確） | [bedrosian.md](docs/bedrosian.md) | [繁中](docs/bedrosian.zh-TW.md) | `demo_bedrosian.py` |
| 8 | Nuttall 定理（quadrature 近似錯多少） | [nuttall.md](docs/nuttall.md) | [繁中](docs/nuttall.zh-TW.md) | `demo_nuttall.py` |
| 9 | Instantaneous frequency | [instantaneous_frequency.md](docs/instantaneous_frequency.md) | [繁中](docs/instantaneous_frequency.zh-TW.md) | `demo_hilbert_if.py` |
| 10 | 為什麼 EMD 讓頻率可讀 | [why_emd_gives_frequency.md](docs/why_emd_gives_frequency.md) | [繁中](docs/why_emd_gives_frequency.zh-TW.md) | `demo_why_emd.py` |
| 11 | IMF 是什麼（實例） | [imf.md](docs/imf.md) | [繁中](docs/imf.zh-TW.md) | `demo_imf.py` |
| 12 | EMD 實作：sifting、停止準則、邊界處理 | [emd_algorithms.md](docs/emd_algorithms.md) | [繁中](docs/emd_algorithms.zh-TW.md) | `demo_emd_algorithms.py` |
| 13 | HHT 文獻中的 instantaneous frequency（Huang 等人 2009） | [huang_instantaneous_frequency.md](docs/huang_instantaneous_frequency.md) | [繁中](docs/huang_instantaneous_frequency.zh-TW.md) | `demo_huang_if.py` |
| 14 | Hilbert spectrum 與 marginal spectrum | [hilbert_spectrum.md](docs/hilbert_spectrum.md) | [繁中](docs/hilbert_spectrum.zh-TW.md) | `demo_hilbert_spectrum.py` |
| 15 | Hilbert spectrum 發展史 | [hilbert_spectrum_history.md](docs/hilbert_spectrum_history.md) | [繁中](docs/hilbert_spectrum_history.zh-TW.md) |  |
| 16 | EEMD、CEEMD 與 CEEMDAN | [ensemble_emd.md](docs/ensemble_emd.md) | [繁中](docs/ensemble_emd.zh-TW.md) | `demo_ensemble.py` |
| 17 | Fourier、wavelet 與 HHT 比較（同樣的訊號、附數字） | [fourier_wavelet_hht.md](docs/fourier_wavelet_hht.md) | [繁中](docs/fourier_wavelet_hht.zh-TW.md) | `demo_fourier_wavelet_hht.py` |
| 18 | 即時的 HHT：以 sliding window 追蹤漂移的 mHz QPO | [realtime_hht.md](docs/realtime_hht.md) | [繁中](docs/realtime_hht.zh-TW.md) | `demo_realtime.py` |
| 19 | 用 HHT 分析真實資料：XMM-Newton light curve 中 4U 1636-53 的 mHz QPO | [real_mhz_qpo.md](docs/real_mhz_qpo.md) | [繁中](docs/real_mhz_qpo.zh-TW.md) | `demo_real_qpo.py` |

建議閱讀順序：*發展史* → *Fourier* → *wavelet* → *non-linear 與 non-stationary 訊號* → *Hilbert transform* → *analytic signal* → *Hilbert transform 實作面* → *Bedrosian* → *Nuttall* → *instantaneous frequency* → *為什麼 EMD* → *IMF* → *EMD 實作* → *HHT 文獻中的 IF* → *Hilbert spectrum* → *Hilbert spectrum 發展史* → *EEMD / CEEMDAN* → *Fourier、wavelet 與 HHT 比較* → *即時的 HHT* → *用 HHT 分析真實資料*

重新產生全部內容（圖會存到 `docs/figures/`）：

```powershell
python docs/demo_fourier.py
python docs/demo_wavelet.py
python docs/demo_nonlinear_nonstationary.py
python docs/demo_why_emd.py
python docs/demo_imf.py
python docs/demo_hilbert_theory.py
python docs/demo_analytic_signal.py
python docs/demo_hilbert_if.py
python docs/demo_bedrosian.py
python docs/demo_nuttall.py
python docs/demo_emd_algorithms.py
python docs/demo_huang_if.py
python docs/demo_hilbert_spectrum.py
python docs/demo_ensemble.py
python docs/demo_fourier_wavelet_hht.py
python docs/demo_realtime.py
python docs/demo_real_qpo.py
python docs/demo_user_guide.py
```

## 值得知道的設計選擇

* **極值：** plateau 算一個極值，位置在最後一個樣本；端點永遠不是極值。
* **Envelope：** 通過極值的 natural cubic spline，並對兩端做鏡射延拓以減輕 end effect。
* **Sifting 停止條件：** $`\sum m^2/\sum h^2`$ < `sd_threshold`（預設 0.05，比 MATLAB `emd` 的 0.2 嚴格，
  所以結果不會與它完全一致），或達到 `max_sifts`。`stopping="rilling"` 改用 Rilling–Flandrin 準則；`boundary="none"` 關閉鏡射延拓（見 [emd_algorithms.zh-TW.md](docs/emd_algorithms.zh-TW.md)）。
* **分解停止條件：** residue 的極值少於 3 個、取出的 IMF 只帶有 residue 能量中可忽略的一小部分，
  或達到 `max_imfs`。
* **不均勻取樣：** `emd(x, t=...)` 接受，但以 FFT 為基礎的 Hilbert transform 需要均勻取樣。

## 已知限制

* 在 NumPy reference 上，spline 求解器是純 Python 迴圈，但單次分解的時間與紀錄長度成線性（在使用的機器上，一百萬個樣本、4 個 IMF 約 6 秒）；編譯式核心去掉了其中大部分。ensemble 方法會把成本乘上 `n_ensemble`，而且 `ceemdan` 還會把每次 draw 的雜訊 mode 留在記憶體裡（一百萬個樣本、100 次 draw 約 15 GB）；`n_jobs` 可把工作分散到多個 thread（核心）或行程（reference）（見 [docs/user_guide.zh-TW.md](docs/user_guide.zh-TW.md#可重現性與成本)）。
* Instantaneous frequency 沒有不確定度估計。請以模擬判斷顯著性。
* EMD 有 mode mixing、end effect 與對雜訊敏感的問題；教材以實測記錄了這些，
  包括一個純 EMD 失敗的案例。
* 尚未在真實資料上與其他實作比對驗證。

## 授權

[MIT](LICENSE) © 2026 Tom Hsieh
