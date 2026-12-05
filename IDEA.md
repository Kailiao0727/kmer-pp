# Proposal 方向：CPU + GPU 分批 Pipeline 的 k-mer 計數

> 這份文件是給組員看的高階說明，所有數字都來自我們的初步實驗（詳見 `REPORT.md`）。
> 標「實測」的是量到的數字；標「推估」的是根據實測數字推算，還沒有實作驗證。

## 一句話

把 kc-c3 的 **producer–consumer pipeline** 概念搬到 CPU + GPU 上：**多個 CPU 執行緒負責解析 FASTA，GPU 負責計數，兩邊分批同時進行**，而不是像現在的 cuda-fast 那樣「先全部讀完，再整批丟給 GPU」。

## 為什麼要做：cuda-fast 的時間花在哪裡

以完整資料（約 496 萬條 reads，k=31）實測 cuda-fast，wall time 為 1.52 s：

| 階段 | 時間 | 執行者 |
|---|---|---|
| 讀檔、解析、整理 reads | 0.71 s（47%） | CPU，單執行緒 |
| 建立 CUDA context | 0.12 s | CPU／driver |
| 傳輸到 GPU + 計數 kernel | 0.52 s（約 34%） | PCIe + GPU |
| 其他（釋放記憶體、程式啟動與結束） | 約 0.16 s | CPU |

**問題：這些階段完全依序執行。** CPU 讀檔時 GPU 閒著，GPU 計數時 CPU 閒著。

另外兩個觀察（實測）：

- **GPU 的加速主要來自硬體，不是平行化設計。** cuda-fast 相對單執行緒的 c1 快 12 倍，但相對用滿 12 個執行緒的 c4 只快 1.6 倍。
- **只優化 GPU kernel 的效益有限。** 兩個 kernel 只佔 wall time 約 29%；就算 kernel 快到不花時間，整體最多也只快 1.4 倍。

## 為什麼預期有效

**pipeline 在各階段時間差不多時最有效。** 我們量到：

- CPU 單執行緒解析 FASTA 並整理成 GPU 需要的格式：**0.62 s**（實測）
- GPU 端傳輸加計數：**0.52 s**（實測）

兩邊時間相當，所以讓它們重疊，可以藏掉其中一邊的大部分時間。

**有趣的對比：** 同樣的 pipeline 概念，在 CPU 上的 c3 幾乎沒效（c3 只比 c1 快約 5%），因為 CPU 計數遠比讀檔慢。GPU 把計數加速後，兩邊時間變得接近，pipeline 才變得有價值。

## 設計概念

```
  CPU 執行緒 1 ─┐
  CPU 執行緒 2 ─┼─> 解析好的 batch ─> [pinned buffer A/B] ─> 非同步 H2D ─> GPU 計數 kernel
  CPU 執行緒 N ─┘        （生產者）         （雙 buffer）     （CUDA streams）  （消費者，共用一張 hash table）

  時間軸（理想狀況）：
  CPU:  解析 b1 | 解析 b2 | 解析 b3 | 解析 b4 | ...
  PCIe:         | 傳 b1   | 傳 b2   | 傳 b3   | ...
  GPU:          |         | 計數 b1 | 計數 b2 | ...
```

分三個階段，每一步都由前一步量到的瓶頸驅動：

1. **Pipeline（核心）**：分批讀取，用 pinned memory、CUDA streams、雙 buffer，讓解析、傳輸、計數三者重疊。建立 CUDA context 也和讀第一批同時進行。
2. **多執行緒解析**：pipeline 之後的瓶頸會是單執行緒解析。把未壓縮 FASTA 依位元組位置切段（每段從下一個 `>` 開始），交給多個 CPU 執行緒平行解析。c1～c4 都沒有平行化這一步。
3. **Kernel 優化（延伸目標）**：解析夠快之後，瓶頸移到 GPU kernel。Nsight Compute 顯示 kernel 卡在記憶體延遲（97% 的 stall 在等 global memory，DRAM 頻寬只用了 21%）。可以嘗試的方向：調整 block 大小以提高 occupancy、把 hash table 切成能放進 L2 的小表。

## 預期結果（推估，尚未驗證）

- Pipeline 之後的 wall time 約 0.8～0.9 s：相對 cuda-fast 約 1.7～1.9 倍，相對 c4 `-t 12` 約 2.7～3 倍。
- 加上多執行緒解析後，瓶頸會移到 GPU 端，上限大約由 GPU 傳輸加計數的 0.5 s 決定。

## 比較對象（Baselines）

| Baseline | 用來回答的問題 |
|---|---|
| c1（單執行緒） | 循序基準，用來算 speedup／efficiency |
| c4 `-t 12`（CPU 用滿所有核心） | 我們的方法有沒有贏過最好的 CPU 平行版本？ |
| cuda-fast（現有 GPU 版本） | 我們的改進比原本的 GPU 版本好多少？（主要比較對象） |

## 評估指標

- 和三個 baseline 比較的 speedup
- 用 nsys 時間軸看解析、傳輸、計數的實際重疊程度
- 改變解析執行緒數和 batch 大小時的 scalability
- CPU 與 GPU 的負載平衡（各自閒置多久）

## 已知限制

- **gzip 輸入**：一般的 `.gz` 只能從頭依序解壓，無法平行處理。單執行緒解壓加解析就要 1.88 s（實測），是 GPU 計算時間的 3.6 倍。所以本專案以**未壓縮 FASTA** 為主要輸入；BGZF 這類分塊壓縮格式列為未來工作。
- **公平性**：現在的 cuda-fast 讀的是事先轉好的純文字檔，轉檔時間沒算進去。我們的版本直接讀 FASTA，和 CPU 版本的輸入相同，比較會更公平。

## 平行化技術

C++ / CUDA（GPU 計數、streams、非同步傳輸）+ Pthreads（多執行緒解析，以及和 c3/c4 一致的執行緒模型）。課程不允許把內建平行化的現成函式庫當作設計的一部分，所以不使用 Thrust、CUB 等。
