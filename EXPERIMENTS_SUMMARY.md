# 實驗摘要（給組員看）

- 資料：完整資料（4,963,328 條 reads，100 bp，k=31）。
- **正式數字來自 cmpt046**：i5-10500，Slurm 配給 6 CPUs；RTX 5050 8 GB；PCIe Gen3 x8。括號裡是開發機的數字（RTX 4070 SUPER、Ryzen 5 8500G 6 核 12 緒）。
- 「僅開發機」標記的實驗或數據只在開發機上量過。cmpt046 沒有 Nsight，也省略了幾組已有結論的實驗。
- 量測方式：每個版本暖機 1 次後跑 5 次，多個版本交錯執行，取中位數，單位 ms。
- 正確性：所有版本都和 Python oracle、V0、CPU 參考程式 kc-c1 比對過，全部一致。兩台機器上整張 hash table 的指紋相同。

詳細數據見 `REPORT_cmpt046.md`（cmpt046）和 `REPORT_versions.md`（開發機，含 Nsight 分析）。

## 實驗一覽

| # | 實驗 | 動機（前面的結果顯示…） | 結果：cmpt046（開發機） | 結論 |
|---|---|---|---|---|
| 0 | **重建 baseline**：V0、R-STD-LL、S-BULK | 原始程式先用 linked list 存 reads，再整理成連續陣列。需要一個公平的單執行緒 baseline，才能衡量之後的平行化 | V0 1840 → R-STD-LL 1698 → S-BULK 1091（1459 → 1333 → 959） | 拿掉 linked list 最有效，快 1.56×（1.39×）。之後以 S-BULK 為主要 baseline。這時瓶頸已經移到 GPU：count kernel 661 ms（410），佔 wall 的 61%（43%） |
| 1 | **count kernel block size**（1024/512/256/128）＋ Nsight Compute（**僅開發機**） | count kernel 是最大的階段，先試最常見的調整：提高 occupancy | 四種 block size 都約 410 ms。occupancy 從 63% 提高到 95%，但每個 warp 的等待時間也變成 1.5 倍 | 問題不在 latency。ncu 顯示每個 k-mer 需要約 4 次 DRAM 隨機存取，推論瓶頸是 DRAM 隨機存取的交易速率（memory bound） |
| 2 | **hash table 改成 AoS**：key 與 count 放在同一個 16-byte slot | 實驗 1 發現 key 和 count 分成兩個陣列，每個 k-mer 會碰到兩個不同的 DRAM sector | count kernel 661 → **363**，快 1.82×（410 → 217，1.89×）。開發機的 ncu 量到每個 k-mer 的 DRAM sectors 從 4.05 降到 2.13 | 驗證了實驗 1 的推論，這是唯一有效的 kernel 優化。cmpt046 的 kernel 比開發機慢約 1.6 倍，接近兩張卡記憶體頻寬的比例（推論） |
| 3 | **P-BULK**：Pthreads 平行解析（1/2/3/6 緒；開發機 1–12），加上 huge pages（`-H`） | AoS 之後，host 解析變得相對重要 | 解析 149 → 70 ms，3 緒時 2.1×，6 緒沒有更快（開發機 223 → 37，12 緒 6.0×）。cmpt046 的 THP 預設就是 always，`-H` 沒有作用 | wall 只降約 80 ms，因為 CUDA 初始化和 GPU 端仍是串行的。cmpt046 上 3 緒就到頂，推論是 VM 裡第一次寫入記憶體的 page fault，不是 CPU 不夠：buffer 重複使用時（實驗 6），解析能隨執行緒數接近線性加速 |
| 4 | **CUDA 初始化與解析重疊**：另開執行緒做 `cudaFree(0)` | 時間分解中，cuda_init（約 105 ms）和解析互相獨立，卻是串行執行 | S-BULK 1097 → 997（955 → 843）。最佳的不分批版本 P-BULK-4-H-AOS-I 是 658（539） | 解析變快之後，初始化本身變成關鍵路徑。剩下可以隱藏的是 H2D 傳輸（75 ms） |
| 5 | **分批與 pipeline**：S-BATCH vs S-PIPE，batch 16K–1M × streams 1/2/4（Nsight Systems **僅開發機**） | H2D 75 ms 和解析都在等 kernel，pinned memory 也不會更快，只能用重疊把傳輸藏起來 | 64K、2 streams：SoA 1091 → 871（959 → 646）。只分批不重疊沒有幫助。pipeline 時間 663 ≈ count kernel 661。開發機的 nsys 顯示 96% 的傳輸被 kernel 蓋住 | pipeline 的速度就等於 count kernel 的速度，GPU 已經滿載 |
| 6 | **P-PIPE**：pipeline 配多個 parser（1/2/3/6） | 想確認 pipeline 中的解析還能不能再加速 | 1 到 6 個 parser 都是約 566–571（AoS），差異在誤差內（開發機約 470）。實際解析時間 136 → 26 ms | buffer 重複使用後，單緒解析只要約 136 ms，比 kernel（351）快得多，一個 parser 就夠 |
| 7 | **最終評估**：消融、和 CPU 程式（kc-c1/kc-c4）比較、不同輸入大小、記憶體峰值 | 期末報告需要完整的比較 | 最終版 P-PIPE-2-AOS 是 **569 ms**（468）：相對 V0 3.35×（3.20×），相對 kc-c4 -t 4（3261）快 **5.7×**（相對 kc-c4 -t 12 快 5.3×）。小資料時 CPU 較快：1 萬條 reads 時 24 對 183 ms | GPU 版本有約 160 ms 的固定成本（初始化、程式啟動與結束）。交叉點約 15–23 萬條 reads（30 萬，推估）。pipeline 版本的 host 和 GPU 記憶體各少約 450 MiB |

**關於第 7 項的 3.35×**：cmpt046 上 V0 在 final 那一輪的 CUDA 初始化偏高（206 ms，平常約 103 ms），推論是 GPU 閒置後喚醒的成本。修正後，最終版相對 V0 約 3.17×。報告中建議兩個數字都列出，說明見 `REPORT_cmpt046.md` 第 8.1 節。

## 一句話總結

瓶頸一路轉移：linked list（host）→ count kernel（GPU，DRAM 隨機存取）→ 解析與初始化（host）→ 最後回到 count kernel。兩台機器都是這個路徑。

- **最大的兩項改進**：AoS 省約 290 ms（194），pipeline 重疊省約 210 ms（300），兩者效果大致可以相加。cmpt046 的 GPU 比較慢，所以 AoS 省得更多；解析比較快，所以 pipeline 能藏的時間比較少。
- **還沒決定的事**：最終版本要用 P-PIPE-2-AOS 還是 S-PIPE-AOS（只用 1 個 parser）。兩台機器上兩者都打平：cmpt046 569.3 對 569.1，開發機 468.4 對 469.8。需要組內討論。
