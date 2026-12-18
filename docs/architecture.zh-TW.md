# 架構

`hht` 套件如何組織：哪個模組負責什麼、誰依賴誰、資料如何從訊號流到 Hilbert spectrum，以及程式碼如何測試與發佈。每個公開函式的簽名與契約見 [api.zh-TW.md](api.zh-TW.md)；數學內容見[教材](../README.zh-TW.md#教材)。圖使用 [Mermaid](https://mermaid.js.org/)，可直接在 GitHub 上渲染。

* [設計目標](#設計目標)
* [套件與模組](#套件與模組)
* [模組相依關係](#模組相依關係)
* [資料型別](#資料型別)
* [資料流](#資料流)
* [EMD 細節](#emd-細節)
* [Ensemble 方法細節](#ensemble-方法細節)
* [設計決策](#設計決策)
* [測試與品質關卡](#測試與品質關卡)
* [建置與發佈](#建置與發佈)

## 設計目標

* **從頭寫起、可讀。** 執行期只依賴 NumPy；spline、sifting 與 Hilbert transform 都明寫出來，每一步都能檢視、也能在教材中引用。
* **數字穩定。** 教材引用的是這份程式碼的結果，所以重構不能改變任何輸出；golden test 把它們固定下來。
* **公開介面小。** `hht.__all__` 只有十七個公開名稱（外加 `__version__`），其餘都是內部的。
* **早失敗，內部信任。** 輸入只在公開邊界驗證一次；內部函式假設資料有效。

## 套件與模組

```text
src/hht/
├── __init__.py       公開 API：re-export、__version__
├── options.py        EMDOptions：sifting 選項，只驗證一次
├── decomposition.py  emd、find_extrema、EMDResult；sifting 與停止規則
├── methods.py        decompose：四種方法的單一入口
├── ensemble.py       eemd、ceemdan、EnsembleResult
├── analytic.py       analytic_signal、hilbert、instantaneous_frequency
├── spectrum.py       hilbert_spectrum、marginal_spectrum、HilbertSpectrum
├── spline.py         natural_cubic_spline
├── _kernels.py       Kernels 介面與實作的選擇（內部）
├── _reference.py     以 NumPy 程式碼實作的 kernel（內部）
├── _core.py          以 C 實作、經由 ctypes 的 kernel（內部）
├── _library.py       編譯後函式庫的位置（內部）
├── _build_core.py    python -m hht._build_core：編譯 src/hht/_c
├── _c/               核心的 C 原始碼
├── _input.py         as_signal、as_times：輸入邊界（內部）
└── py.typed          標示此套件帶有型別資訊
```

| 模組 | 職責 | 公開名稱 |
|---|---|---|
| `options` | 六個 sifting 選項、它們的預設值與驗證，放在一個 frozen 值裡。 | `EMDOptions` |
| `decomposition` | 極值、envelope、sifting、兩種停止規則、EMD 主迴圈。 | `emd`、`find_extrema`、`EMDResult` |
| `methods` | 依 `method` 名稱分派到 `emd`、`eemd`、`ceemdan` 的薄函式。 | `decompose` |
| `ensemble` | 對許多分解做雜訊輔助的平均。 | `eemd`、`ceemdan`、`EnsembleResult` |
| `analytic` | 頻域的 analytic signal 與瞬時量。 | `analytic_signal`、`hilbert`、`instantaneous_frequency`、`InstantaneousFrequency` |
| `spectrum` | 把 instantaneous frequency 與振幅分箱成時間–頻率密度；每個樣本對應很多格子的格子網會以稀疏方式填入。 | `hilbert_spectrum`、`marginal_spectrum`、`HilbertSpectrum` |
| `spline` | 以 Thomas algorithm 實作 natural cubic spline（reference）；求解與求值都可用 numba 編譯。 | `natural_cubic_spline` |
| `_input` | 唯一檢查外部訊號與時間軸的地方。 | 無（內部） |
| `_kernels` | 公開模組與數值程式碼之間的窄介面（`Kernels`：極值、spline、`sift_rows`、`emd_rows`），以及每次呼叫時選用哪個實作（`HHT_CORE`）。 | `backend` |
| `_reference` | 以 NumPy 程式碼實作的 kernel：是 `decomposition` 與 `spline` 之上的轉接層，`n_jobs` 用行程池。 | 無（內部） |
| `_core`、`_c/` | 以 C 實作的 kernel，並且是唯一 import `ctypes` 的模組；`n_jobs` 用 thread。見 [compiled_core.zh-TW.md](compiled_core.zh-TW.md)。 | 無（內部） |

沒有任何公開名稱與子模組同名，所以 `import hht.decomposition` 一定得到模組，`hht.emd` 一定得到函式。

## 模組相依關係

箭頭從一個模組指向它 import 的對象。公開模組依賴的是介面 `_kernels`，而不是 `ctypes` 或 C 程式碼。`_kernels` 只在呼叫發生時才 import 這兩個實作，這使得唯一一條往上指的箭頭（`_reference` 使用 `decomposition` 與 `spline` 的 NumPy 函式）不會成為 import 循環；`options`、`_input` 與 `_kernels` 本身不 import 任何更上層的模組。

```mermaid
flowchart TB
    subgraph API["公開 API（hht）"]
        init["__init__"]
    end
    subgraph high["高階"]
        methods["methods"]
        ensemble["ensemble"]
        spectrum["spectrum"]
    end
    subgraph mid["核心演算法"]
        decomposition["decomposition"]
        analytic["analytic"]
    end
    subgraph leaf["葉節點"]
        options["options"]
        spline["spline"]
        input["_input"]
    end
    init --> methods & ensemble & spectrum & decomposition & analytic & options & spline
    methods --> decomposition
    methods --> ensemble
    ensemble --> decomposition
    ensemble --> options
    ensemble --> input
    spectrum --> analytic
    decomposition --> options
    decomposition --> spline
    decomposition --> input
    analytic --> input
    kernels["_kernels"]
    reference["_reference"]
    core["_core (ctypes)"]
    clib[("src/hht/_c")]
    decomposition --> kernels
    spline --> kernels
    ensemble --> kernels
    kernels -. "呼叫時才 import" .-> reference
    kernels -. "呼叫時才 import" .-> core
    reference --> decomposition
    reference --> spline
    core --> clib
    numpy[("NumPy")]
    leaf -.-> numpy
    mid -.-> numpy
    high -.-> numpy
```

## 資料型別

結果是 `NamedTuple`（不可變、可解包）；選項是 frozen dataclass。

```mermaid
classDiagram
    class EMDOptions {
        <<dataclass>>
        +stopping: str
        +theta1: float
        +theta2: float
        +alpha: float
        +boundary: str
        +interpolation: str
        +coerce(value) EMDOptions
    }
    class EMDResult {
        <<NamedTuple>>
        +imfs: ndarray
        +residue: ndarray
        +n_sifts: list
    }
    class EnsembleResult {
        <<NamedTuple>>
        +imfs: ndarray
        +residue: ndarray
        +imfs_std: ndarray or None
        +n_trials: int
    }
    class InstantaneousFrequency {
        <<NamedTuple>>
        +frequency: ndarray
        +amplitude: ndarray
        +phase: ndarray
    }
    class HilbertSpectrum {
        <<NamedTuple>>
        +spectrum: ndarray
        +freq: ndarray
        +time: ndarray
        +df: float
        +dt: ndarray
        +dropped: float
    }
    class decompose {
        <<function>>
    }
    class emd {
        <<function>>
    }
    class eemd {
        <<function>>
    }
    class ceemdan {
        <<function>>
    }
    class instantaneous_frequency {
        <<function>>
    }
    class hilbert_spectrum {
        <<function>>
    }
    class marginal_spectrum {
        <<function>>
    }
    decompose ..> emd : method emd
    decompose ..> eemd : method eemd 與 ceemd
    decompose ..> ceemdan : method ceemdan
    emd ..> EMDOptions : 由關鍵字參數建立
    emd ..> EMDResult : 回傳
    eemd ..> EMDOptions : 轉換 emd_options
    ceemdan ..> EMDOptions : 轉換 emd_options
    eemd ..> EnsembleResult : 回傳
    ceemdan ..> EnsembleResult : 回傳
    instantaneous_frequency ..> InstantaneousFrequency : 回傳
    hilbert_spectrum ..> InstantaneousFrequency : 對每個 IMF 使用
    hilbert_spectrum ..> HilbertSpectrum : 回傳
    marginal_spectrum ..> HilbertSpectrum : 讀取
```

## 資料流

從量測訊號到時間–頻率圖。每個方塊是一次公開呼叫；箭頭上的文字是它們之間傳遞的資料。

```mermaid
flowchart LR
    x["訊號 x（與時間 t）"] -->|decompose，或直接呼叫 emd / eemd / ceemdan| imfs["IMF + residue"]
    imfs -->|對每個 IMF 做 instantaneous_frequency| inst["頻率、振幅、相位"]
    inst -->|hilbert_spectrum 分箱| hs["Hilbert spectrum H(f, t)"]
    hs -->|marginal_spectrum| marg["marginal spectrum h(f)"]
    x -.->|hilbert、analytic_signal| z["analytic signal"]
    z -.->|相位梯度，只對 IMF 有效| inst
```

`hilbert_spectrum` 直接接收 IMF，並自己呼叫 `instantaneous_frequency`；中間那個方塊單獨畫出，是因為同樣的量也可以單獨取得。

## EMD 細節

`emd` 與單次 sift 的控制流程。停止規則與兩個迴圈守衛都是只吃陣列的純函式，所以每一個都能用手工構造的資料測試。

```mermaid
flowchart TD
    start(["emd(x, t, ...)"]) --> check["as_signal、as_times、EMDOptions(...)"]
    check --> loop{"_is_exhausted(residue)？<br/>極值少於 3 個，或只剩捨入雜訊"}
    loop -- 是 --> done(["回傳 EMDResult"])
    loop -- 否 --> sift["_sift(residue)"]
    sift --> prog{"_made_no_progress(imf)？"}
    prog -- 是 --> done
    prog -- 否 --> take["加入 imf，residue = residue - imf"]
    take --> cap{"達到 max_imfs？"}
    cap -- 是 --> done
    cap -- 否 --> loop

    subgraph one["一次 _sift 呼叫"]
        direction TB
        s0["h = residue"] --> s1{"h 的極值少於 3 個？"}
        s1 -- 是 --> sout(["回傳 h"])
        s1 -- 否 --> s2["上、下 envelope<br/>鏡射延伸的極值加上 spline"]
        s2 --> s3["mean = (upper + lower) / 2"]
        s3 --> s4{"停止規則"}
        s4 -- "sd" --> s5["_sd_converged"]
        s4 -- "rilling" --> s6["_rilling_converged"]
        s5 --> s7["h = h - mean"]
        s6 --> s7
        s7 --> s8{"已收斂，或達到 max_sifts？"}
        s8 -- 是 --> sout
        s8 -- 否 --> s1
    end
    sift -.-> s0
```

### 一次分解的時序

```mermaid
sequenceDiagram
    participant U as 呼叫者
    participant E as emd
    participant I as _input
    participant O as EMDOptions
    participant S as _sift
    participant P as natural_cubic_spline
    U->>E: emd(x, t, ...)
    E->>I: as_signal(x), as_times(t, x)
    E->>O: EMDOptions(stopping, ..., interpolation)
    O-->>E: 驗證過的選項（或 ValueError）
    loop 直到 residue 耗盡
        E->>S: _sift(t, residue, sd_threshold, max_sifts, opts)
        loop 直到停止規則成立
            S->>P: 上、下 envelope
            P-->>S: envelope 的值
        end
        S-->>E: imf、sifting 次數
    end
    E-->>U: EMDResult(imfs, residue, n_sifts)
```

## Ensemble 方法細節

`eemd` 與 `ceemdan` 重用分解的程式碼，並共用參數處理（`_setup`）。它們的差別在於平均發生的位置。`n_jobs > 1` 時，「workers」是一個行程池；`n_jobs=1` 時它就是呼叫端行程本身，沒有行程池。

```mermaid
sequenceDiagram
    participant U as 呼叫者
    participant G as eemd
    participant W as workers
    participant E as emd
    U->>G: eemd(x, n_ensemble, noise_std, seed, emd_options, n_jobs)
    G->>G: _setup：驗證、EMDOptions.coerce、mode 數
    loop 每次 n_jobs 個 draw
        G->>G: 在這裡依序產生雜訊
        G->>W: 每個 draw 的 x + 雜訊，complementary 時再加 x - 雜訊
        W->>E: emd(x + 雜訊, max_imfs, 相同選項)
        E-->>W: imfs、residue
        W-->>G: 依提交順序回傳結果
    end
    G-->>U: EnsembleResult(平均 imfs、平均 residue、imfs_std、n_trials)
```

```mermaid
sequenceDiagram
    participant U as 呼叫者
    participant C as ceemdan
    participant W as workers
    participant E as emd
    participant S as _sift
    U->>C: ceemdan(x, n_ensemble, noise_std, seed, emd_options, n_jobs)
    C->>C: _setup：驗證、EMDOptions.coerce、mode 數
    C->>C: 在這裡依序產生所有白雜訊
    C->>W: 每個 draw 一份白雜訊，只做一次
    W->>E: emd(白雜訊, max_imfs + 1)
    E-->>W: 雜訊的 mode
    W-->>C: 依提交順序回傳雜訊 mode
    loop 每個 mode，直到耗盡
        C->>W: 每個 draw 的 residue 與該 mode 的雜訊（_ceemdan_stage）
        W->>S: _sift(residue + 縮放後的雜訊 mode)
        S-->>W: sift 後的訊號，局部平均 = 輸入減去 sift 結果
        W-->>C: 依提交順序回傳局部平均
        C->>C: 新 residue = 局部平均的平均，mode = residue 減去新 residue
    end
    C-->>U: EnsembleResult(modes, residue, None, n_trials)
```

## 設計決策

| 決策 | 理由 |
|---|---|
| `EMDOptions` 是在 `__post_init__` 驗證的 frozen dataclass。 | 無效的選項組合根本無法存在；預設值與訊息只放一處，不再散在四處。`emd` 保留關鍵字參數，所以公開簽名沒變。 |
| `sd_threshold` 與 `max_sifts` 不屬於 `EMDOptions`。 | ensemble 方法把它們與每個 IMF 的選項分開管理；`emd_options` mapping 若含這兩個 key，會被當成未知 key 拒絕。 |
| 輸入只在 `_input` 檢查，別處都不檢查。 | 一個決策只放一處；內部函式不必寫防禦式程式碼。 |
| 停止規則與迴圈守衛是純函式。 | 可用手工構造的陣列測試，`emd` 與 `ceemdan` 也共用同一組守衛。 |
| 模組以內容命名（`decomposition`、`analytic`），不以函式命名。 | 名為 `emd` 的模組會被套件匯出的函式 `emd` 蓋掉。 |
| 預設的邊界處理是 mirror 延伸。 | 不延伸、直接用原始極值的做法，在乾淨訊號上 end error 較小，但在有雜訊時非常大（見 [emd_algorithms.zh-TW.md](emd_algorithms.zh-TW.md)）。 |
| 不用 SciPy。 | spline 與 Hilbert transform 本來就是教材要教的內容。 |
| `n_jobs` 以一批 trial 的各列為單位做平行化（核心用 thread，reference 用行程），雜訊在呼叫端行程產生，結果依 trial 順序合併。 | 在同一個後端上，對任何 `n_jobs`，輸出都 bit-for-bit 相同，因此不必另備 golden 檔。 |
| Kernel 處理一批列（`emd_rows`、`sift_rows`），ensemble 方法在 Python 裡由它們組成。 | 一次進入 C 的呼叫把跨越邊界的成本攤到整批上，加總順序留在 NumPy，新的分解方法也不需要新的 C。 |
| C 核心從不配置記憶體，所有 buffer 都由 NumPy 擁有。 | C 裡沒有可洩漏的東西，也沒有要處理的配置失敗；證明靠 sanitizer driver 與記憶體測試，而不是靠約定。 |
| numba 路徑是選用的（`HHT_NUMBA=1`），在不開 `fastmath` 下編譯同樣的 `_thomas` 與 `_eval_sorted` 函式；求值把 `a**3` 算成 `math.pow`，因為 `a*a*a` 的捨入與 NumPy 不同。 | 參考實作仍是可讀的 Python，運算順序不變，`test_spline_accel.py` 要求兩條路徑在捨入誤差內一致（設 `HHT_ACCEL_EXACT=1` 則要求 `array_equal`，這在開發用的機器上成立，在 GitHub runner 上不成立），而且那一秒的 import 與編譯時間不會算在短的執行上。 |

已知限制：spline 求解器是 Python 迴圈（profile 顯示它在噪訊訊號上占 40% 到 50% 的時間，在乾淨訊號上不到 10%；`HHT_NUMBA=1` 可去掉大部分）；這裡也沒有對 instantaneous frequency 估計不確定度（見 README）。`ceemdan` 會把每次 draw 的雜訊 mode 留在記憶體裡，一百萬個樣本、100 次 draw 約 15 GB；而在啟動方式是 spawn 或 forkserver 的地方（Windows、macOS，以及 Python 3.14 起的 Linux），`n_jobs > 1` 需要 `__main__` 保護。

## 測試與品質關卡

```mermaid
flowchart BT
    unit["單元測試：停止規則、選項、輸入邊界、spline"] --> prop["性質測試：IMF 加總等於 x、時間平移、零雜訊 ensemble 等於 EMD"]
    prop --> golden["golden test：固定 62 個公開 API 的輸出陣列"]
    golden --> demos["slow 煙霧測試：24 支教材腳本都能執行"]
```

| 層次 | 檔案 | 保護的對象 |
|---|---|---|
| 單元 | `test_stopping_rules.py`、`test_options.py`、`test_input.py`、`test_package.py`、`test_emd.py`、`test_hilbert.py`、`test_spectrum.py` | 各規則的邊界、驗證與錯誤訊息、套件的結構。 |
| 性質 | `test_emd.py`、`test_ensemble.py`、`test_stopping_rules.py` | 重建、mode 分離、各種不變性。 |
| Golden | `test_golden.py`、`golden_cases.py`、`golden/golden.npz` | 教材引用的那些數字。預設用很嚴的容差，設 `HHT_GOLDEN_EXACT=1` 則要求 bit-for-bit 相同。 |
| 煙霧（slow） | `test_demos.py` | 每個 `docs/demo_*.py` 與 `docs/solutions/*.py` 仍能執行。 |

golden 檔只在刻意時才重新產生，指令是 `python tests/golden_cases.py --write`。

## 建置與發佈

```mermaid
flowchart LR
    src["src/hht + pyproject.toml"] -->|python -m build| wheel["hht-x.y.z-py3-none-any.whl"]
    wheel -->|在全新環境 pip install| inst["已安裝的 hht"]
    inst --> test["對已安裝的套件跑 pytest"]
    inst --> smoke["import hht，hht.__version__"]
```

版本只在 `pyproject.toml` 宣告一次；`hht.__version__` 從已安裝 distribution 的 metadata 讀取。wheel 內含九個模組與 `py.typed`。
