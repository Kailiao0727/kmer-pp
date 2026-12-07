# 實驗摘要（給組員看）

- 資料：完整資料（4,963,328 reads，k=31）
- 機器：RTX 4070 SUPER（PCIe 4.0 x4）、Ryzen 5 8500G（6 核 12 緒）
- 量測方式：暖機 1 輪 + 5 輪交錯執行，取中位數，單位 ms
- 正確性：所有版本的輸出都與 V0 和 CPU 參考程式 kc-c1 比對過，全部一致

詳細數據與分析見 `REPORT_versions.md`。

## 實驗一覽

| # | 實驗 | 動機（前面的結果顯示…） | 結果 | 結論 |
|---|---|---|---|---|
| 0 | **重建 baseline**：V0、R-STD-LL、S-BULK | 原始程式用 linked list 存 reads，再整理成連續陣列。需要一個公平的單執行緒 baseline，才能衡量之後的平行化 | V0 1459 → R-STD-LL 1333 → S-BULK 959 | 拿掉 linked list 最有效（1.39×）。S-BULK 當主要 baseline。此時瓶頸已移到 GPU：count kernel 410 ms 是最大的單一階段 |
| 1 | **count kernel block size**（1024/512/256/128）＋ Nsight Compute | count kernel 是最大的階段，先試最常見的調整：提高 occupancy | 四種 block size 都是約 410 ms。occupancy 從 63% 提高到 95%，但每個 warp 的等待時間也變成 1.5 倍 | 不是 latency 問題。ncu 顯示每個 k-mer 需要約 4 次 DRAM 隨機存取，推論瓶頸是 DRAM 隨機存取的交易速率（memory bound） |
| 2 | **hash table 改成 AoS**（key 與 count 放在同一個 16-byte slot） | 實驗 1 發現 key 和 count 分成兩個陣列，每個 k-mer 要碰到兩個不同的 DRAM sector | count kernel 410 → **217**（1.89×），每個 k-mer 的 DRAM sectors 從 4.05 降到 2.13 | 驗證了實驗 1 的推論。這是唯一有效的 kernel 優化。之後 host 端的比重變大（佔 wall 的 29%） |
| 3 | **P-BULK**：Pthreads 平行解析（1/2/4/6/12 緒），加上 huge pages（-H） | AoS 之後，host 解析（約 225 ms）變得相對重要 | 解析 223 → 37 ms（12 緒，6.0×）。huge pages 讓單緒解析 223 → 107 ms（約一半的時間是第一次寫入記憶體的 page fault） | 解析平行化效果很好，但 wall 只降約 180 ms，因為 CUDA 初始化（約 120 ms）和 GPU 端仍是串行的 |
| 4 | **CUDA 初始化與解析重疊**（另開執行緒做 `cudaFree(0)`） | 時間分解中，cuda_init（約 120 ms）與解析互相獨立，卻是串行執行 | S-BULK 955 → 843。最佳的不分批版本 P-BULK-4-H-AOS-I 為 539 | 解析很快時，初始化本身變成關鍵路徑。剩下可以藏的是 H2D 傳輸（75 ms） |
| 5 | **分批與 pipeline**：S-BATCH vs S-PIPE，batch 16K–1M × streams 1/2/4，加上 Nsight Systems | H2D 75 ms 和解析都在等 kernel。PCIe 只有 x4（6.7 GB/s），pinned memory 也不會更快，只能用重疊把傳輸藏起來 | 64K、2 streams 最好：SoA 959 → 646。nsys 顯示 96% 的傳輸被 kernel 蓋住，GPU 閒置只有 0.2 ms | pipeline 的速度就等於 count kernel 的速度，GPU 已經滿載 |
| 6 | **P-PIPE**：pipeline 配多個 parser（1–12） | 想確認 pipeline 中的解析是否還能再加速 | 1 到 12 個 parser 都是約 470（AoS），差異在誤差內 | buffer 重複使用後，單緒解析只要約 130 ms，比 kernel（217）快，一個 parser 就夠。parser 等 buffer 的時間不影響總時間（buffer pool 加到 80 也一樣） |
| 7 | **最終評估**：消融、與 CPU 程式（kc-c1/kc-c4）比較、不同輸入大小、記憶體峰值 | 期末報告需要完整的比較 | 最終版 P-PIPE-2-AOS 為 **468 ms**：相對 V0 3.20×，相對 kc-c4 -t 12（2472）5.3×。小資料時 CPU 較快（1 萬 reads：14 vs 209 ms） | GPU 版本有約 200 ms 的固定成本（初始化、啟動）。依兩個資料點外推，交叉點約 30 萬 reads（沒有實測）。pipeline 版本的 host 與 GPU 記憶體各少約 450 MiB |

## 一句話總結

瓶頸一路轉移：linked list（host）→ count kernel（GPU，DRAM 隨機存取）→ 解析與初始化（host）→ 最後回到 count kernel。

- **最大的兩項改進**：AoS 省約 190 ms，pipeline 重疊省約 300 ms，兩者效果大致可以相加。
- **還沒決定的事**：最終版本要用 P-PIPE-2-AOS 還是 S-PIPE-AOS（只用 1 個 parser）。兩者差距在誤差內，需要組內討論。
