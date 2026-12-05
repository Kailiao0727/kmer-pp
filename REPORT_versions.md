# 修訂版實驗結果：V0、R-STD-LL、S-BULK

日期：2026-12-05。所有數字都是本機實測，原始 logs 在 `logs/versions/`，每次執行的紀錄在 `results/versions_runs.csv`。標「推估」的是根據實測數字推算，尚未實作驗證。

前一份報告是 `REPORT.md`（2026-10-26）。本報告依修訂後的實驗設計（`kmer_baseline_and_experiment_revision.md`），先建立讀取標準 FASTA 的單執行緒 baseline，再進行平行化。

## 1. 摘要

- 新的單執行緒版本 **S-BULK**（直接把 reads 寫進連續 buffer，不用 linked list）在完整資料上只要 **0.959 s**，比 V0 的 1.459 s 快 **1.52 倍**。這段加速完全不涉及平行化。
- linked list 是 host 端最大的成本。同一個 parser 下，拿掉 linked list 讓 host 準備時間從 528 ms 降到 229 ms。
- 三個版本的 GPU 階段時間完全相同，正確性檢查全部通過，包括整張 hash table 的比對。
- **瓶頸已經從 host 移到 GPU。** S-BULK 的 host 準備只剩 229 ms，GPU 端（H2D + 兩個 kernel）約 518 ms，count kernel（410 ms）是最大的單一階段。
- 因此平行化的 speedup 應該以 S-BULK 為分母，而 host 端平行化（pipeline、多執行緒解析）的空間比原先預期小。

## 2. 環境

| 項目 | 內容 |
|---|---|
| CPU / GPU | AMD Ryzen 5 8500G（6C/12T）；NVIDIA GeForce RTX 4070 SUPER（sm_89，12 GB），同時驅動桌面，非獨佔 |
| Driver | **580.196.07**（2026-12-05 系統自動更新後重開機；`REPORT.md` 的數字是在 580.178.04 下量的） |
| 編譯 | `nvcc 12.3 -O3 --ptxas-options=-O3 -arch=sm_89`，與 V0 相同 |
| 資料 | `data/full.fa`／`data/full.txt`：4,963,328 條 reads，皆為 100 bp、只含 ACGT、沒有 31 個連續 A 或 T（與 `REPORT.md` §8.2 相同） |
| 參數 | k=31，p=27（2^27 slots，負載約 55%），每個 block 1024 threads |
| 量測 | 每個版本暖機 1 次 + 5 次，每次都是新 process，依序執行。報告中位數與最小～最大值。輸入檔在暖機後已在 page cache 中 |

## 3. 版本定義

| ID | 程式 | 輸入 | host 資料結構 | 用途 |
|---|---|---|---|---|
| V0（R-TXT） | `patched/cuda-fast.cu` | 純文字，每行一條 read | linked list → 整理成連續陣列 | 原始實作的參考點（只加了正確性修補與計時） |
| R-STD-LL | `src/kc-gpu.cu -s ll` | FASTA | linked list → 整理成連續陣列 | 對照組：保留 V0 的資料結構，改用新的 parser |
| S-BULK | `src/kc-gpu.cu -s pack` | FASTA | 直接寫入一個連續 buffer | **單執行緒 baseline**，之後平行化版本的比較基準 |

`src/kc-gpu.cu` 的 GPU 端（hash function、insert、兩個 kernel、launch 設定、table 大小）照搬 V0。唯一的差別是 count kernel 改成用參數傳入 read 數與長度，而不是從共用的 `HashTable` 讀取，之後分批處理時需要這個改動。

R-STD-LL 和 S-BULK 用同一個 parser（`parse_range`）：用 `mmap` 讀檔，依 byte range 解析，每一行用 `memchr` 找換行。兩者只差在 parser 把 bases 交給 linked list 還是連續 buffer。parser 已經支援從任意 byte 位置開始，之後的多執行緒版本會直接沿用。

## 4. 正確性

用 `scripts/versions.py verify` 檢查，全部通過。

| 檢查 | 方法 | 結果 |
|---|---|---|
| 小資料精確比對 | 10,240 reads，獨立的 Python oracle 逐一比對每個 canonical k-mer 的 count | 三個版本都和 oracle 完全一致：658,356 個 keys，wrong=0，沒有重複 key |
| 多行 FASTA | 同一批 reads 改成每行 60 bases 的多行格式 | R-STD-LL、S-BULK 都和 oracle 完全一致 |
| 完整資料整張表 | `tools/dumpsum` 對整張 hash table 算與 slot 位置無關的指紋（keys 數、count 總和、64-bit hash 的和與 xor） | 三個版本指紋相同：73,601,803 個 keys，總數 347,432,960（= 4,963,328 × 70） |
| 完整資料直方圖 | 和 kc-c1 的輸出比對 | 三個版本都相同 |
| parser 輸出 | `-w` 模式把整理好的 reads 寫出，不呼叫 CUDA | `full.fa` 的輸出和 V0 讀的 `full.txt` 逐 byte 相同；多行、CRLF、記錄間空行、檔尾沒有換行也都相同；長度不是 100 的 read 會報錯結束，不會被截斷 |

## 5. 效能結果（完整資料，4,963,328 reads）

中位數，單位 ms：

| 版本 | wall | 最小～最大 | host_read | cuda_init | alloc | h2d | count kernel | hist kernel | cleanup | 程式內合計 |
|---|---|---|---|---|---|---|---|---|---|---|
| V0 | **1458.6** | 1438–1459 | 663.7 | 112.4 | 3.7 | 74.6 | 409.6 | 33.5 | 72.6 | 1376.2 |
| R-STD-LL | **1333.0** | 1321–1343 | 528.2 | 112.9 | 3.7 | 74.6 | 410.0 | 33.6 | 86.8 | 1250.4 |
| S-BULK | **958.9** | 956–965 | 228.8 | 114.0 | 3.7 | 74.5 | 410.0 | 33.6 | 41.4 | 908.7 |

- `host_read`：開檔、解析、建立 host 端資料結構，直到 reads 變成連續陣列為止
- `cleanup`：釋放 GPU 與 host 記憶體
- wall 減去程式內合計（約 50～80 ms）是 process 啟動、載入 CUDA library 與結束的開銷

Speedup（wall 中位數比值）：

| 比較 | 改變的因素 | Speedup |
|---|---|---|
| V0 → R-STD-LL | 輸入格式與讀檔方式（`getline` → `mmap` + `memchr`），資料結構不變 | 1.09× |
| R-STD-LL → S-BULK | 只拿掉 linked list，parser 相同 | **1.39×** |
| V0 → S-BULK | 兩者合計 | **1.52×** |

S-BULK 的時間分布：host 準備 24%，GPU 端（H2D + 兩個 kernel）54%，其中 count kernel 佔 43%。

## 6. 分析

### 6.1 linked list 是 host 端主要成本（實測）

R-STD-LL 和 S-BULK 的差別只有資料結構。拿掉 linked list 後，host 準備少了 299 ms，cleanup 少了 45 ms。linked list 的成本來自三處：

1. 每條 read 兩次 `malloc`（node 和 sequence），全部約 1000 萬次配置
2. 解析完後走過 500 萬個分散的 node，把每條 read 再複製一次到連續陣列
3. 結束時再釋放這 1000 萬個配置

S-BULK 的 buffer 一開始就配置成檔案大小，因為 sequence bytes 不可能超過檔案大小，所以不需要 realloc。多配置的約 200 MB 從來沒有被寫入，作業系統不會真的分配這些記憶體。

### 6.2 FASTA 版本比 V0 快，原因是讀檔方式而不是格式（推測）

FASTA 檔其實比較大（708 MB 對 501 MB），因為每條 read 多了約 40 bytes 的 header。V0 和 R-STD-LL 都用 linked list，差別在讀檔：V0 每條 read 經過 `getline`、`strcspn`、三次 `strlen` 和 `strcpy`，大約掃過資料 6 次，還有 stdio 的緩衝與鎖。新的 parser 每行只做一次 `memchr` 和一次 `memcpy`。這是根據程式碼推測，還沒有用新 parser 讀純文字檔來直接驗證。

### 6.3 新 parser 比 kseq 快（實測，但條件不完全相同）

`REPORT.md` §8.4 用 kseq 單執行緒解析 `full.fa` 要 432 ms（只解析），解析加複製要 619 ms。新 parser 解析加寫入連續 buffer 只要 229 ms。注意兩者的量測範圍不完全相同：kseq 的數字是獨立程式的 wall time，229 ms 是程式內的階段時間；而且 kseq 是在舊 driver 和開機狀態下量的。所以 §8.4 的 0.62 s 不應再當作 host 準備時間的估計。

### 6.4 瓶頸移到 GPU（實測）

在 V0 中，host 準備（664 ms）比 GPU 端（518 ms）大。在 S-BULK 中正好相反：host 準備 229 ms，GPU 端 518 ms。count kernel 本身（410 ms）是 S-BULK 最大的單一階段。

### 6.5 平行化還剩多少空間（推估，尚未實作）

以 S-BULK 為基準：

| 做法 | 能處理的部分 | 推估 wall | 相對 S-BULK |
|---|---|---|---|
| CPU–GPU pipeline（S-PIPE） | 最多把 229 ms 的 host 準備藏在 GPU 工作後面 | 約 0.73 s（理想情況） | 約 1.3× |
| 多執行緒解析（P-BULK，4 執行緒） | 縮短 229 ms | 約 0.80～0.85 s | 約 1.1～1.2× |
| 兩者合併（P-PIPE） | pipeline 後 host 已被藏住，GPU 端是下限 | 不會比 S-PIPE 快多少 | 約 1.3× |
| count kernel 調整（block size 等） | 410 ms 的 kernel | 未知，需要實測 | — |

這些推估忽略了分批的額外成本（填滿與排空 pipeline、多次 kernel launch、pinned memory 配置），實際數字可能更差。

## 7. 對專題的影響（建議，尚待組內決定）

1. **平行化 speedup 以 S-BULK 為分母。** 以 V0 為分母，會把拿掉 linked list 的 1.52 倍也算成平行化的成果。V0 → S-BULK 在報告中定位為「建立合理的 baseline」，不是專題的平行化成果。V0 保留為原始實作的參考點。
2. **把 kernel 調整從延伸目標提升為主要項目。** host 端平行化的上限約 1.3 倍。count kernel 是新的最大瓶頸，而 `REPORT.md` §8.3 顯示它受記憶體延遲限制、occupancy 上限只有 66.7%。block size sweep 成本很低，可以先做。
3. **專題主軸改為「瓶頸的轉移」**：移除 host 端的序列開銷後，瓶頸移到 GPU；pipeline 把剩下的 host 時間藏起來；kernel 調整處理新的瓶頸。
4. **CPU 比較變公平了。** S-BULK 和 kc-c4 讀同一份未壓縮 FASTA，不再有格式轉換的問題。不過 kc-c4 的數字（2.434 s，`-t 12`）是在舊 driver 與舊開機狀態下量的，引用比值前應該在相同條件下重測。
5. **proposal 中的 0.8～0.9 s 目標已經被單執行緒的 S-BULK 超過**，不應再當作平行化的目標。

## 8. 限制與注意事項

- **與 `REPORT.md` 的數字不能直接混用。** V0 在完整資料上的 wall time 從 1.519 s（10 月，580.178.04，3 次）變成 1.459 s（本次，580.196.07，5 次），host_read 從 712 ms 變成 664 ms。原因可能是 driver、重開機後的系統狀態或量測次數不同，沒有進一步分析。本報告所有版本都在同一次執行中量測，彼此可以比較。
- **輸入限制：** 固定長度 100 bp、只含 ACGT、排除會產生 canonical key 0 的 reads（key 0 是 hash table 的空位標記）、只支援未壓縮 FASTA。parser 會檢查 read 長度，不符時報錯結束。
- **page cache：** 所有量測都在輸入檔已在 page cache 的狀態下進行，不包含從磁碟冷讀取的時間。
- **記憶體用量尚未量測。** S-BULK 的 host buffer 配置成檔案大小（708 MB），實際使用約 496 MB。
- GPU 同時驅動桌面，不是獨佔使用。

## 9. 重現方式

```bash
cd ~/kmer-bench
/usr/local/cuda-12.3/bin/nvcc -O3 --ptxas-options=-O3 -arch=sm_89 -o bin/kc-gpu src/kc-gpu.cu
gcc -O2 -Wall -o bin/dumpsum tools/dumpsum.c
python3 scripts/versions.py verify       # 正確性檢查
python3 scripts/versions.py bench full   # 效能量測
```

相關檔案：

- `src/kc-gpu.cu`：R-STD-LL 與 S-BULK 共用的程式
- `tools/dumpsum.c`：整張 hash table 的指紋，透過 pipe 讀取，不寫入磁碟
- `scripts/versions.py`：正確性檢查與效能量測
- `logs/versions/verify/`、`logs/versions/full/`：原始輸出
- `results/versions_runs.csv`：每次執行的 wall time 與階段時間
- Git：`~/kmer-bench` 的 tag `v0-baseline` 是凍結的 V0

## 10. 下一步

1. ~~在 S-BULK 上做 block size sweep（128／256／512／1024），確認 count kernel 有沒有容易取得的加速空間。~~ 已完成，見第 11 節：沒有加速空間。
5. ~~測試 key 與 count 放在同一個 16-byte slot 的 table layout（AoS）。~~ 已完成，見第 12 節：count kernel 從 410 ms 降到 217 ms。
6. ~~P-BULK：Pthreads 多執行緒解析（Phase 2）。~~ 已完成，見第 13 節：host 準備 223 → 37 ms；與 AoS 合併後 wall time 574 ms。
7. ~~CUDA 初始化與解析重疊。~~ 已完成，見第 14 節：最佳 wall time 539 ms。
8. ~~S-BATCH／S-PIPE／P-PIPE 與 Nsight Systems 重疊驗證（Phase 3、4）。~~ 已完成，見第 15 節：最佳 wall time 468 ms（相對 V0 3.1×）。
9. ~~最終評估（Phase 6）：消融、CPU 參考、輸入大小、記憶體。~~ 已完成，見第 16 節。
2. 實作 S-BATCH（分批，每批之後同步）和 S-PIPE（pinned 雙 buffer、兩個 streams、真正重疊），並用 Nsight Systems 確認確實有重疊。
3. 在相同條件下重測 kc-c1 和 kc-c4，作為 CPU 參考。
4. 視 S-PIPE 的結果決定 P-BULK／P-PIPE 是否值得投入。

## 11. 實驗 1：count kernel 的 block size sweep（2026-12-05）

在 S-BULK 上只改變 count kernel 每個 block 的 threads 數（`kc-gpu -B`），其他全部固定：完整資料、p=27、k=31、histogram kernel 維持 1024。count kernel 使用 26 個 registers，不會限制 occupancy。

### 11.1 正確性

四種 block size 都通過 `versions.py verify blocks`：sub10240 與 Python oracle 完全一致，完整資料的整張表指紋與 V0 相同。

### 11.2 時間（暖機 1 輪 + 5 輪，四個設定交錯執行，中位數，ms）

| Block size | wall | count kernel | host_read | h2d | hist kernel |
|---|---|---|---|---|---|
| 1024（V0 設定） | 956.7 | 409.8 | 226.3 | 74.4 | 33.7 |
| 512 | 959.7 | 412.3 | 227.1 | 74.4 | 33.7 |
| 256 | 959.9 | 411.9 | 227.1 | 74.4 | 33.7 |
| 128 | 956.5 | 411.4 | 225.8 | 74.4 | 33.7 |

**block size 對 count kernel 沒有影響**，差異在量測誤差內（< 1%）。

### 11.3 Nsight Compute（完整資料，p=27，負載約 55%）

報告檔：`logs/ncu/full_S-BULK-B{1024,128}.ncu-rep`；指標匯出在同目錄的 `*.details.csv` 與 `*.atomics.csv`。ncu 量到的 kernel 時間（約 435 ms）比一般執行略長，是 profiler 的額外成本。

| 指標 | B1024 | B128 |
|---|---|---|
| 理論／實際 occupancy | 66.7% / 63.4% | 100% / 94.5% |
| 每個 SM 的 active warps | 30.4 | 45.4 |
| 每次 issue 的 warp 週期 | 707 | 1061 |
| 有 eligible warp 的週期比例 | 1.09% | 1.07% |
| stall 中 long scoreboard 的比例 | 97.3% | 86.7% |
| DRAM 頻寬使用率 | 21.1% | 21.1% |
| L2 atomic 單元忙碌比例 | 4.2% | 4.1% |
| L2 atomic requests | 748.3M | 748.2M |
| 其中 L2 miss | 682.4M（91%） | 684.8M（92%） |
| DRAM 讀／寫 sectors | 713M / 695M | 714M / 698M |
| SM 運算使用率 | 1.07% | 1.07% |

### 11.4 分析

**提高 occupancy 被等比例的延遲增加抵消（實測）。** block 改成 128 後，每個 SM 同時有 1.5 倍的 warps，但每個 warp 每條指令等待的時間也變成 1.5 倍（707 → 1061 週期），所以吞吐量不變。依 Little's law（吞吐量 = 同時在途的請求數 ÷ 延遲），這代表 kernel 受某個**固定吞吐量的資源**限制，而不是單純的延遲問題；增加 warps 只是讓更多請求排隊。

**每個 k-mer 的記憶體成本（由上表計算）：**

- 347,432,960 個 k-mers 產生 748.3M 次 L2 atomic，平均每個 k-mer **2.15 次**：key 的 `atomicCAS`、value 的 `atomicAdd`，以及約 0.15 次因碰撞多做的 `atomicCAS`。
- 91% 的 atomic 在 L2 miss，必須到 DRAM 讀取一個 32-byte sector，之後再寫回。DRAM 讀寫合計 1.41G sectors，**每個 k-mer 約 4.05 個 sectors**。
- keys 與 values 是兩個分開的陣列，所以每個 k-mer 會碰到**兩個不同的 sector**，各自讀一次、寫回一次，正好約 4 個。
- 讀取 reads 本身的流量大多在 L2 命中，DRAM 讀取量（713M sectors）幾乎全來自 atomic。輸入資料只有約 15.5M 個 sectors。

**瓶頸是什麼（推論，尚未直接證明）。** L2 atomic 單元只有 4% 忙碌，不是瓶頸。DRAM 的頻寬使用率只有 21%，但這是以連續傳輸為基準的比例；這裡的存取是完全隨機的 32-byte sector，每次都可能需要開新的 DRAM row。目前的數據與「受 DRAM 隨機存取的交易速率限制」一致：DRAM 交易數固定為每個 k-mer 約 4 個，不論 occupancy 多高，kernel 時間都不變。這是推論，ncu 沒有直接顯示 row activation 的飽和程度。

### 11.5 對後續計畫的影響

1. **block size 不需要再調整**，後續版本維持 1024，與 V0 一致。
2. **kernel 最佳化的首選應改成「減少每個 k-mer 的 DRAM 交易數」**，而不是提高 occupancy 或 latency hiding。最直接的候選是把 key 與 value 放進同一個 16-byte slot（array of structs），讓兩次 atomic 落在同一個 sector：第二次 atomic 會在 L2 命中，DRAM 交易數可能從約 4 個降到約 2 個。預期效果是推估，需要實作驗證。
3. **transposed read layout 優先度降低**：讀取 reads 的流量大多在 L2 命中，不是 DRAM 的主要來源。
4. **cooperative probing 的效益可能有限**：平均每個 k-mer 只多 0.15 次探測，而且相鄰 slot 本來就常在同一個 sector。它能改善的是 warp 分歧（每個 warp 平均只有 19.8 個 active threads），但在記憶體交易數成為瓶頸時，這可能不是主要因素。

## 12. 實驗 2：hash table layout，SoA vs AoS（2026-12-05）

第 11 節推論 count kernel 受「DRAM 隨機 sector 交易速率」限制，而 keys／values 分成兩個陣列，讓每個 k-mer 碰到兩個不同的 sector。這個實驗只改 table layout 來檢驗這個推論。

### 12.1 改了什麼

`kc-gpu -L aos`：每個 entry 是一個 16-byte、16-byte 對齊的 slot `{ u64 key; u32 count; u32 pad; }`，所以一個 slot 不會跨兩個 32-byte sector。hash function、linear probing、`atomicCAS`／`atomicAdd`、block size、table 大小（2^27 slots）全部不變。`-L soa`（預設）就是 V0 的兩個陣列。

- 為了讓兩種 layout 共用程式碼，kernel 改成以 table 型別為 template 參數。SoA 版本的 count kernel 編出來的 SASS 與修改前的 binary **逐條指令完全相同**，所以 S-BULK 沒有被這次修改影響。
- AoS 版本的 SASS 只差在位址計算：slot 間距 16 bytes，`atomicAdd` 落在同一個 slot 的 `+0x8`。兩者都用 26 個 registers。
- 代價：GPU 上的 table 從 1.5 GiB 變成 2 GiB（RTX 4070 SUPER 有 12 GiB）。

### 12.2 正確性

`versions.py verify layout` 全部通過：sub10240 與 Python oracle 完全一致（658,356 keys），完整資料的整張表指紋與 V0 相同（`slots=73601803 total=347432960 sum=786456e993410e81 xor=9f54ebf63f6e89cb`），histogram 與 kc-c1 相同。

### 12.3 時間（暖機 1 輪 + 5 輪，交錯執行，中位數，ms）

| 版本 | wall | host_read | cuda_init | alloc | h2d | count kernel | hist kernel | cleanup |
|---|---|---|---|---|---|---|---|---|
| S-BULK（SoA） | 953.1 | 224.3 | 118.5 | 3.7 | 74.5 | 409.9 | 33.6 | 39.8 |
| S-BULK-AOS | **754.5** | 222.3 | 113.9 | 4.8 | 74.5 | **216.7** | 33.8 | 38.0 |

五次 count kernel 時間：SoA 409.8–410.1 ms，AoS 216.6–216.8 ms，變異小於 0.1%。**count kernel 快 1.89 倍，整體 wall time 快 1.26 倍。**

### 12.4 Nsight Compute（完整資料，與第 11 節相同的 sections 與 metrics）

報告檔：`logs/ncu/full_S-BULK-AOS.{ncu-rep,details.csv,atomics.csv}`；SoA 的數字取自第 11 節的 `full_S-BULK-B1024`。

| 指標 | SoA | AoS |
|---|---|---|
| kernel 時間（ncu） | 434.4 ms | 228.3 ms |
| L2 atomic requests | 748.3M | 748.3M |
| 其中 L2 miss | 682.4M（91.2%） | 352.8M（47.2%） |
| L2 hit rate | 33.0% | 64.9% |
| DRAM 讀／寫 sectors | 713M / 695M | 375M / 364M |
| **每個 k-mer 的 DRAM sectors** | **4.05** | **2.13** |
| **DRAM sector 速率** | **3.24 G/s** | **3.23 G/s** |
| DRAM 使用率（以連續傳輸為基準） | 21.1% | 21.1% |
| L2 atomic 單元忙碌比例 | 4.2% | 7.9% |
| 每次 issue 的 warp 週期 | 707 | 371 |
| 實際 occupancy | 63.4% | 63.3% |
| stall 中 long scoreboard 的比例 | 97.3% | 97.3% |

### 12.5 分析

**預測完全成立（實測）。**

- atomic 次數沒變（748.3M），但 L2 miss 少了一半：`atomicCAS` 把 sector 帶進 L2 後，緊接著的 `atomicAdd` 在 L2 命中。
- 每個 k-mer 的 DRAM sectors 從 4.05 降到 2.13，與預測的「約 4 → 約 2」一致。
- kernel 時間的比例（1.89×）與 DRAM sectors 的比例（1.91×）幾乎相同。

**第 11 節的推論得到強力支持（實測數據，解釋仍屬推論）。** 兩種 layout 的 DRAM sector 速率都是每秒約 3.24G 個，DRAM 使用率也都停在 21.1%。也就是說，這張 GPU 在這種完全隨機的 32-byte 存取下，每秒只能完成固定數量的 sector 交易，kernel 時間幾乎等於「DRAM sectors 數 ÷ 3.24G/s」。occupancy 與 stall 型態都沒有變，變的只有每個 k-mer 需要的交易數。

**hist kernel 沒有變慢（實測，原因未查）。** AoS 版本的 hist kernel 要讀 4 倍的位元組（每個 slot 16 bytes，而不是 4 bytes），時間卻相同（33.8 vs 33.6 ms）。可能 hist kernel 的瓶頸是約 73.6M 次對 256 個計數器的 `atomicAdd` 競爭，而不是讀取；這點沒有用 profiler 確認。

### 12.6 新的 CPU／GPU 平衡

| 部分 | S-BULK（SoA） | S-BULK-AOS |
|---|---|---|
| host 準備（host_read） | 224 ms | 222 ms |
| GPU 端（h2d + count + hist） | 518 ms | 325 ms |
| CUDA 初始化（cuda_init） | 119 ms | 114 ms |

GPU 端從 host 的 2.3 倍降到 1.5 倍。host 準備現在佔 wall time 的 29%（之前 24%），CPU 端平行化（P-BULK）與 pipeline 重疊的相對價值都提高了。另外，cuda_init 約 115 ms 與 host 解析互相獨立，可以放到另一個 thread 與解析同時進行。這是尚未測試的想法。

### 12.7 對後續計畫的影響（建議，尚待組內決定）

1. AoS 是 Phase 5「kernel 最佳化」的結果，提前完成。S-BULK（SoA，V0 的 GPU 端）仍是主要 baseline，AoS 列為一個獨立的 kernel 最佳化，供 ablation 使用。
2. 建議 Phase 2–4（P-BULK、S-PIPE、P-PIPE）同時在 SoA 與 AoS 上量測，或至少以 AoS 為主。GPU 端越快，CPU 端與重疊的效果越明顯，比較符合「瓶頸轉移」的主題。
3. 在 AoS 下，DRAM 交易數仍是限制。進一步的 kernel 最佳化方向應是再減少交易數，例如讓 key 與 count 擠進 8 bytes 或提高 L2 命中率；這些需要另外評估，目前不列入計畫。

## 13. 實驗 3：P-BULK，多執行緒解析（Phase 2，2026-12-05）

### 13.1 設計

`kc-gpu -t N`：把 mmap 的檔案切成 N 段等長的 byte range，每段由一個 Pthread 呼叫原本的 `parse_range`，寫進自己的 PackSink。range 的邊界規則（第 3 節）保證每筆 record 只屬於一段，而且各段依檔案順序串起來，與 S-BULK 的 buffer 逐 byte 相同。

- **預設不在 host 合併**：每段各自用一次 `cudaMemcpy` 複製到 device buffer 的對應位置，所以 GPU 上仍是一塊連續的 reads，GPU 端與 S-BULK 完全相同。
- `-g`：計畫原本的設計，先把各段平行複製進一塊 host buffer（計入 host_read），再用一次 `cudaMemcpy`。留作比較。
- `-H`：對 host 的 read buffer 呼叫 `madvise(MADV_HUGEPAGE)`（本機 THP 設定為 `madvise`），讓核心用 2 MiB 的 page。這不是平行化，而是另一個獨立變因，S-BULK 也可以用。
- stderr 多一行 `PARSE workers= parse= gather=`，把 host_read 拆開；TIMING 行的格式不變。

### 13.2 正確性

- `-w` 輸出的 reads 與 `full.txt` 逐 byte 相同：測過 1、2、3、4、5、6、7、12、64 個 workers，各種 `-g`／`-H` 組合。
- 小型邊界測試：多行 record、CRLF、沒有結尾換行、workers 多於 records（40 個 workers、3 筆 records）。長度不一致時會正確報錯。
- `versions.py verify workers` 與 `verify combo`：全部 OK（sub10240 與 oracle 完全一致；完整資料的表指紋與 V0 相同）。

### 13.3 時間（暖機 1 輪 + 5 輪，14 個版本交錯執行，中位數，ms；GPU 端都是 SoA）

| 版本 | host_read（最小–最大） | 相對 S-BULK | cleanup | wall |
|---|---|---|---|---|
| S-BULK | 223.3（221.5–224.3） | 1.00× | 40.4 | 950.7 |
| P-BULK-1 | 227.1（224.1–230.0） | 0.98× | 41.2 | 957.0 |
| P-BULK-2 | 120.5（118.2–127.6） | 1.85× | 40.3 | 848.1 |
| P-BULK-4 | 76.0（75.7–78.0） | 2.94× | 41.1 | 807.7 |
| P-BULK-6 | 53.4（52.2–54.4） | 4.18× | 41.3 | 782.7 |
| **P-BULK-12** | **37.0**（35.9–46.0） | **6.04×** | 41.4 | 771.9 |
| S-BULK-H | 106.7（106.6–111.3） | 2.09× | 21.0 | 825.9 |
| P-BULK-1-H | 109.2 | 2.04× | 21.0 | 825.2 |
| P-BULK-2-H | 62.0 | 3.60× | 21.0 | 778.9 |
| P-BULK-4-H | 45.9 | 4.87× | 21.2 | 765.8 |
| **P-BULK-6-H** | **42.2** | 5.29× | 21.3 | **761.3** |
| P-BULK-12-H | 52.9 | 4.22× | 21.6 | 769.4 |
| P-BULK-6-G | 106.4（parse 52.7 + gather 52.8） | 2.10× | 62.2 | 852.7 |
| P-BULK-12-G | 89.5（parse 36.8 + gather 52.7） | 2.49× | 61.6 | 838.0 |

其他欄位（cuda_init、h2d 74.4–75.2、count kernel 410、hist 33.6）在各版本間沒有差異。

### 13.4 分析

**有一半的單執行緒解析時間其實是 page fault（實測）。** S-BULK 的 host_read 有約 13 萬次 minor page fault，大部分來自第一次寫入新配置的 496 MB buffer。改用 huge pages 後 page fault 降到約 1.2 萬次，單執行緒 host_read 從 223 降到 107 ms，cleanup 也從 40 降到 21 ms（釋放的 page 少了）。也就是說，真正的「解析」只佔原本 host_read 的一半左右。

**不用 huge pages 時，擴展性接近線性（實測）。** 2／4／6 個 workers 分別是 1.85×／2.94×／4.18×。12 個 workers（6 個實體核心 × SMT）達到 6.04×，SMT 仍有幫助。合理的解釋是工作中有大量 page fault 與記憶體延遲，第二個硬體執行緒可以填補等待的時間；這點沒有另外驗證。P-BULK-1 只比 S-BULK 慢約 4 ms，表示建立執行緒與切段的成本很小。

**用 huge pages 時，6 個 workers 後就不再變快（實測，原因未查）。** 6-H 是 42 ms，12-H 反而變慢到 53 ms。可能是核心配置與清零 2 MiB page 時的競爭，或記憶體頻寬；沒有用 profiler 確認。兩種設定的最佳值很接近（12 workers 無 THP 37 ms，6 workers 有 THP 42 ms），但有 THP 時 cleanup 少約 20 ms，所以 wall time 最好的是 P-BULK-6-H（761 ms）。

**在 host 合併成一塊 buffer 很昂貴（實測）。** `-g` 的 gather 階段不論 6 或 12 個 workers 都約 53 ms，cleanup 也多約 20 ms，因為新配置的 496 MB buffer 同樣要經過 page fault，而且多複製一次。直接把各段分別複製到 GPU 可以完全省掉這一步，h2d 只多不到 1 ms。所以 P-BULK 預設不合併。

**Amdahl's law：host 再快，wall time 也降不多（實測）。** host_read 從 223 降到 37 ms（省 186 ms），wall time 只從 951 降到 772 ms（1.23×），因為 GPU 端（h2d 75 + count 410 + hist 34 = 518 ms）和 cuda_init（約 117 ms）都沒有變。

### 13.5 與 AoS 合併（`versions.py bench combo full`）

| 版本 | host_read | cuda_init | h2d | count kernel | hist | cleanup | wall |
|---|---|---|---|---|---|---|---|
| S-BULK | 224.9 | 119.4 | 74.4 | 409.8 | 33.7 | 40.4 | 954.6 |
| S-BULK-AOS | 223.6 | 118.1 | 74.6 | 216.7 | 33.8 | 38.8 | 759.2 |
| P-BULK-6-H | 42.0 | 117.3 | 74.9 | 409.7 | 33.7 | 21.6 | 760.0 |
| P-BULK-12 | 37.2 | 118.3 | 75.3 | 409.8 | 33.7 | 41.5 | 769.8 |
| P-BULK-6-H-AOS | 42.2 | 121.8 | 74.7 | 216.6 | 33.8 | 21.4 | 580.4 |
| **P-BULK-12-AOS** | 37.2 | 118.0 | 75.3 | 216.6 | 33.8 | 39.5 | **574.4** |

兩項改進互相獨立、效果可以相加：S-BULK 954.6 → 574.4 ms（1.66×），相對 V0（1458.6 ms）為 **2.54×**。

### 13.6 瓶頸又移動了

P-BULK-12-AOS 的 574 ms 中，最大的幾塊依序是：count kernel 217、**cuda_init 118**、h2d 75、cleanup 40、host_read 37、hist 34，另外約 49 ms 是程式啟動與結束（wall 與 total_in_prog 的差）。

- **host 解析已經不是瓶頸**（37 ms），所以 pipeline 用來隱藏解析時間的價值變小了。
- **cuda_init（約 118 ms）現在是第二大的單一階段**，它與解析完全獨立，可以在另一個執行緒中與解析同時進行。這是最便宜的下一步，尚未實作。
- **pipeline（S-PIPE／P-PIPE）剩下能隱藏的主要是 h2d（75 ms）**，讓它與 count kernel 重疊。

**PCIe 的限制（實測）。** `nvidia-smi` 顯示 GPU 的 PCIe 連線是 **4.0 x4**（最大 x16，但 Ryzen 5 8500G 只給 4 條 lane），理論頻寬約 7.9 GB/s。目前 pageable 的 h2d 已達 6.7 GB/s（496 MB／74.5 ms），所以換成 pinned memory 預期只能小幅加快傳輸本身，pipeline 的效益主要來自重疊。

### 13.7 對後續計畫的影響（建議，尚待組內決定）

1. P-BULK 的報告重點：擴展性曲線（13.3）、page fault 的發現，以及 Amdahl's law 讓 host 加速無法完全反映在 wall time。
2. 下一步建議先做 cuda_init 與解析的重疊（改動小，預期省約 40–80 ms，取決於解析時間），再做 S-PIPE／P-PIPE。
3. S-PIPE 在 S-BULK 上仍有意義：可以把 223 ms 的單執行緒解析和 75 ms 的 h2d 藏在 count kernel 後面，這正是計畫中要比較的「pipeline vs 多執行緒」兩條路線。

## 14. 實驗 4：CUDA 初始化與解析重疊（2026-12-05）

`kc-gpu -I`：程式一開始就開一個 Pthread 執行 `cudaFree(0)`（建立 CUDA context），主執行緒同時解析。解析完後 join 這個執行緒；TIMING 的 cuda_init 此時只記錄「解析完後還要等多久」，另外在 stderr 印出 `INIT thread=`（初始化本身花的時間）。CUDA runtime 的 primary context 由所有 host 執行緒共用，所以在另一個執行緒建立的 context 可以直接在主執行緒使用。`versions.py verify init`：全部 OK。

| 版本 | host_read | cuda_init（等待） | 初始化本身 | h2d | count | cleanup | total_in_prog | wall |
|---|---|---|---|---|---|---|---|---|
| S-BULK | 224.5 | 118.3 | — | 74.5 | 410.0 | 40.5 | 905.3 | 954.8 |
| S-BULK-I | 230.7 | 0.0 | 123.8 | 74.5 | 409.8 | 40.7 | 793.2 | 843.1 |
| S-BULK-AOS-I | 228.9 | 0.0 | 121.7 | 74.4 | 216.7 | 38.8 | 598.0 | 648.0 |
| P-BULK-12-AOS | 37.3 | 118.0 | — | 75.1 | 216.7 | 40.3 | 526.8 | 577.7 |
| P-BULK-12-AOS-I | 44.4 | 82.9 | 127.3 | 75.1 | 216.7 | 39.9 | 498.3 | 546.4 |
| P-BULK-6-H-AOS-I | 46.0 | 78.7 | 124.6 | 74.8 | 216.7 | 19.8 | 474.9 | 539.8 |
| **P-BULK-4-H-AOS-I** | 47.3 | 75.8 | 123.5 | 74.7 | 216.7 | 19.7 | **474.2** | **539.0** |

（中位數，ms，暖機 1 輪 + 5 輪交錯執行。）

**分析（實測）：**

- 單執行緒解析（約 225 ms）比初始化（約 124 ms）久，所以初始化被完全隱藏，S-BULK 省下約 112 ms。
- 多執行緒解析只要約 45 ms，初始化變成關鍵路徑，還要再等約 76–83 ms。此時解析用 4、6 或 12 個 workers 結果都一樣，因為解析已經不在關鍵路徑上。
- 初始化與解析同時進行時，解析慢了約 6–9 ms（224.5 → 230.7；37.3 → 44.4），應該是兩者搶 CPU 或記憶體頻寬。
- wall time 比 total_in_prog 多約 50–65 ms，這是程式啟動（載入 CUDA 函式庫）與結束（銷毀 context）的時間，不在程式內的計時範圍。

**目前最佳：P-BULK-4-H-AOS-I，539 ms**，相對 S-BULK（955 ms）1.77×，相對 V0（1459 ms）2.71×。關鍵路徑是：初始化 124 → 配置 5 → h2d 75 → count 217 → hist 34 → cleanup 20 ms。下一步的 pipeline 主要能把 h2d 藏到 count kernel 後面。

## 15. 實驗 5：S-BATCH、S-PIPE、P-PIPE（Phase 3、4，2026-12-05）

### 15.1 設計（`kc-gpu -b`）

- **parser 執行緒**從程式一開始就解析，把 reads 依序填進一個小的 host buffer pool（每個 buffer 剛好 B 筆 reads；read 長度在開始前先從第一筆 record 讀出）。滿的 buffer 經由有上限的佇列（mutex + condition variable）交給 GPU 端。
- **主執行緒**先等 CUDA 初始化（一律在另一個執行緒進行，與 `-I` 相同），配置 table 和每個 stream 一塊 device read buffer，然後依序取出 batch：`cudaMemcpyAsync` → count kernel，batch i 交給 stream i mod S。
- **buffer 回收**：複製完成後由 stream callback（`cudaLaunchHostFunc`）把 buffer 還給 pool，parser 才能再寫。同一個 stream 內的順序保證 device buffer 不會在前一個 kernel 用完前被覆寫。
- **pinned memory**：每個 host buffer 第一次被 GPU 端拿到時才 `cudaHostRegister`，所以 parser 不必等 CUDA context 就能開始。
- 所有 batch 結束後才執行一次 histogram kernel。
- `-S` streams 數（預設 2）、`-N` buffer 數（預設 2×S）、`-t` parser 執行緒數（P-PIPE，各自負責一段 byte range，共用同一個佇列）。
- **S-BATCH（`-z`，對照組）**：同一套程式，但只有 1 個 stream、1 個 buffer，而且 buffer 要等該 batch 的 kernel 結束才還回去，所以解析、複製、計數完全不重疊。
- TIMING 的欄位意義不同：`pipeline` 是從開始餵 GPU 到所有 batch 的 kernel 結束（包含所有複製與 count kernel），取代 h2d 與 count_kernel；`host_read` 是 parser 從程式開始到結束的時間，與其他階段重疊，而且包含等待 buffer 的時間。stderr 另有一行 `PIPE`，記錄 parser 等 buffer 的時間（parser_wait）和 GPU 端等 batch 的時間（feeder_wait）。

### 15.2 正確性

- `versions.py verify pipe`、`verify ppipe`：全部 OK（sub10240 與 oracle 完全一致；完整資料的表指紋與 V0 相同）。
- 邊界設定，與 oracle 逐筆比對全部一致：每批 1 筆 read（10,240 個 batch）、每批 7 筆 + 3 streams + 3 buffers、只有 1 個 buffer 但不序列化、40 個 parser 執行緒、3 個 parser + AoS、多行 FASTA + 5 個 parser。

### 15.3 S-BATCH vs S-PIPE：batch 大小 × streams（中位數，ms，18 個版本交錯執行）

| 版本 | 16K reads | 64K | 256K | 1M |
|---|---|---|---|---|
| S-BATCH（不重疊） | 847.8 | 848.5 | 817.3 | 793.0 |
| S-PIPE，1 stream | 807.1 | 746.2 | 726.8 | 734.5 |
| S-PIPE，2 streams | 737.3 | **646.3** | 659.3 | 692.5 |
| S-PIPE，4 streams | 654.0 | 657.8 | 668.9 | 697.9 |

（數字為 wall time。參考：S-BULK 959.1，S-BULK-I 839.9。GPU 端都是 SoA。）

**S-PIPE-64K-S2 的分解**：初始化 120.7、配置 3.9、pipeline 414.0（count kernel 單獨是 410）、hist 33.7、cleanup 26.0，total_in_prog 598.8 ms。

### 15.4 Nsight Systems 驗證（`logs/nsys/`，分析程式 `scripts/nsys_overlap.py`）

時間窗從第一次複製 reads 到最後一個 count kernel 結束：

| 版本 | 時間窗 | 複製總時間 | 複製期間有 kernel 在跑 | GPU 閒置 | 兩個以上 kernel 同時執行 |
|---|---|---|---|---|---|
| S-BATCH-64K | 619.9 | 74.4（6.7 GB/s） | 0% | 132.5 | 0 |
| S-PIPE-64K-S1 | 520.7 | 74.5（6.7 GB/s） | 0% | 33.0 | 0 |
| S-PIPE-64K-S2 | **415.8** | 74.5（6.7 GB/s） | **96%** | **0.2** | 259.2 |

（ms；76 次複製、76 個 kernel，kernel 忙碌時間三者都是約 413 ms。）

### 15.5 分析

**重疊確實發生，而且 GPU 已經沒有空檔（實測，nsys）。** S-PIPE-64K-S2 的 96% 複製時間藏在 kernel 執行期間，GPU 只閒置 0.2 ms，時間窗等於 kernel 的忙碌時間。pipeline 的速度就是 count kernel 的速度。

**三種重疊各自的貢獻（實測）：**

- **分批本身幾乎沒有成本**：S-BATCH-64K（848.5）只比 S-BULK-I（839.9）慢約 9 ms。
- **解析與 GPU 重疊**（S-BATCH → S-PIPE 1 stream）：省約 100 ms。nsys 顯示 GPU 閒置從 132.5 降到 33.0 ms。
- **複製與計算重疊**（1 → 2 streams）：再省約 100 ms，等於複製的 74.5 ms 加上剩下的 GPU 閒置。

**pinned memory 沒有讓傳輸變快（實測）。** pinned 的複製速度是 6.7 GB/s，與 pageable 完全相同，證實瓶頸是 PCIe 4.0 x4 連線（第 13.6 節）。pipeline 的效益全部來自重疊。

**batch 大小的取捨（實測，解釋為推論）：**

- **太小（16K）**：每個 kernel 只有 16 個 blocks，填不滿 GPU，需要 4 個 streams 讓多個 kernel 同時執行才補得回來（S4 654 ms）。
- **太大（1M）**：第一批要先解析完才能開始、最後一批無法與任何東西重疊，而且 pin 與 unpin 大 buffer 很貴（cleanup 52–60 ms）。
- **64K、2 streams 最好**。4 個 streams 沒有更快，因為 GPU 已經沒有空檔。
- 兩個 kernel 同時執行 259 ms，但 kernel 總忙碌時間不變（約 413 ms）：它們分享的是同一個已經飽和的 DRAM 交易速率（第 12 節）。

### 15.6 P-PIPE：多個 parser 執行緒（`PIPE_B=65536 PIPE_S=2`，中位數，ms）

| parsers | SoA wall | SoA pipeline | AoS wall | AoS pipeline |
|---|---|---|---|---|
| 1 | 645.7 | 413.6 | 471.5 | 231.3 |
| 2 | 646.7 | 413.8 | 468.8 | 230.3 |
| 4 | 653.2 | 414.8 | 472.4 | 231.6 |
| 6 | 651.9 | 414.0 | **468.4** | 229.9 |
| 12 | 651.5 | 416.9 | 473.8 | 234.9 |

參考：P-BULK-4-H-AOS-I（不分批的最佳版本）541.2 ms。

**多個 parser 沒有幫助（實測）。** 不論 SoA 或 AoS，1 到 12 個 parser 的差異都在量測誤差內，parser 大部分時間都在等 buffer（parser_wait 隨 parser 數增加）。原因是 pipeline 已經受 GPU 限制：

- **buffer 重複使用時，單執行緒解析只要約 130 ms。** S-BATCH 的 nsys 顯示 GPU 等待解析的時間總共 132.5 ms，而一般 S-BULK 解析要約 225 ms。差別在於 pool 裡的 buffer 一直重複使用，沒有第一次寫入的 page fault（與第 13.4 節 huge pages 的發現一致）。
- 130 ms 比 AoS 的 count kernel（217 ms）短，所以一個 parser 就跟得上 GPU。
- AoS 的 pipeline 只比 count kernel 多約 13 ms（填滿與清空 pipeline 的時間）。

### 15.7 目前結果與剩下的關鍵路徑

**最佳：P-PIPE-6-AOS 468.4 ms**；只用 1 個 parser 的 S-PIPE + AoS（P-PIPE-1-AOS）471.5 ms，差異在誤差內。相對 V0（1458.6 ms）**3.1×**，相對 S-BULK（959.1 ms）2.0×。計畫中的 0.50 s 里程碑已達成。

P-PIPE-1-AOS 的 total_in_prog（415.8 ms）分解：初始化 121 → 配置 5 → pipeline 231（count kernel 217 + 填滿與清空）→ hist 34 → cleanup 24。另外約 55 ms 是程式啟動與結束（wall 減 total_in_prog）。

- 解析和複製都已經完全藏起來，剩下的幾乎都是**無法再重疊的 GPU 工作與 CUDA 固定成本**。
- 再往下只能：讓 count kernel 更快（減少 DRAM 交易）、縮短初始化（例如 persistence mode，需要改系統設定，不在本專題範圍），或把 hist 與 cleanup 的成本降低。

### 15.8 對研究問題的意義（建議，尚待組內決定）

- **瓶頸轉移的完整路徑（實測）**：V0 受 host 限制（linked list 與 getline）→ S-BULK 受 GPU kernel 限制 → AoS 後 GPU 與 host 接近平衡 → P-BULK／init 重疊後受「初始化 + GPU」串行的限制 → pipeline 後只剩 GPU kernel 與固定成本。
- **「多執行緒解析」與「pipeline」兩條路線的比較**：單獨使用時，P-BULK-4-H-AOS-I（541 ms）與 S-PIPE-AOS（472 ms）都有效，但 pipeline 更好，因為它同時藏住解析、複製和初始化等待。兩者合併（P-PIPE）沒有額外好處，因為 pipeline 之後 host 已經不在關鍵路徑上。

## 16. 最終評估（Phase 6，2026-12-05）

### 16.1 補充：pipeline 的實際解析時間與 buffer pool 大小

第 15 節 pipeline 版本的 `host_read` 是 parser 從程式開始到結束的總時間，大部分是在等空的 buffer（背壓），不是解析本身。現在 TIMING 多了 `parse_busy`：最忙的 parser 扣掉等待後的時間。

`versions.py bench pool full`（S-PIPE-64K-S2，只改 host buffer 數，中位數，ms）：

| buffers | host_read | parse_busy | pipeline | cleanup | wall |
|---|---|---|---|---|---|
| 4（預設） | 512.6 | **132.1** | 413.3 | 26.0 | **645.9** |
| 8 | 484.6 | 135.4 | 413.5 | 34.4 | 652.3 |
| 16 | 443.9 | 148.1 | 412.9 | 44.3 | 664.7 |
| 80（可裝下全部資料） | 232.7 | 232.7 | 413.2 | 71.2 | 694.2 |

- **背壓沒有成本（實測）**：pool 越大，parser 等得越少，但 pipeline 時間完全不變（約 413 ms），因為瓶頸是 GPU。
- **pool 越大反而越慢（實測）**：buffer 多了，第一次寫入的 page fault 又回來（parse_busy 132 → 233 ms），pin／unpin 大量記憶體也讓 cleanup 從 26 增加到 71 ms。
- 實際解析 132 ms，比 S-BULK 的 225 ms 短，原因是 buffer 重複使用，沒有 page fault（第 13.4 節）。

### 16.2 方法

`versions.py verify final`（GPU 版本：sub10240 與 oracle 完全一致，完整資料的表指紋與 V0 相同，全部 OK），然後 `versions.py bench final full 1024000 102400 10240`：每個資料集暖機 1 輪 + 5 輪，12 個程式交錯執行，全部 216 次執行都成功，直方圖都與 kc-c1 相同。CPU 參考程式（kc-c1、kc-c4）讀同一個 `.fa`，V0 讀 `.txt`。console 輸出在 `logs/versions/final_console.log`。

本輪 V0 是 1499 ms，比第 5 節（1459 ms）慢約 3%，cuda_init 較長（152 vs 約 118 ms）。以下的倍數都用同一輪的數字計算。

### 16.3 消融：從 V0 一步一步到最終版本（完整資料，wall 中位數，ms）

| # | 版本 | 這一步改了什麼 | wall | 相對 V0 | 這一步省下 |
|---|---|---|---|---|---|
| 0 | V0 | 原始（patched）cuda-fast，`.txt` + getline + linked list | 1499.1 | 1.00× | — |
| 1 | R-STD-LL | FASTA + mmap parser，仍用 linked list | 1336.1 | 1.12× | 163 |
| 2 | S-BULK | 直接打包進連續 buffer，不用 linked list | 957.4 | 1.57× | 379 |
| 3 | S-BULK-AOS | hash table 改成 16-byte AoS slot | 763.3 | 1.96× | 194 |
| 4 | P-BULK-12-AOS | 12 個 Pthreads 平行解析 | 578.4 | 2.59× | 185 |
| 5 | P-BULK-4-H-AOS-I | huge pages + CUDA 初始化與解析重疊 | 537.9 | 2.79× | 41 |
| 6 | S-PIPE-AOS | 改用 pipeline（1 個 parser、64K reads、2 streams） | 469.8 | 3.19× | 68 |
| 7 | **P-PIPE-2-AOS** | pipeline + 2 個 parser | **468.4** | **3.20×** | 1（誤差內） |

每個版本的五次執行範圍都在中位數 ±1% 以內（第 5、6、7 步的最小～最大：535.9–539.8、468.5–473.3、465.9–472.9）。

**2×2 交叉（實測）**：兩項主要改進（AoS 與 pipeline）效果大致可相加。

| | SoA | AoS | AoS 省下 |
|---|---|---|---|
| 不分批（S-BULK） | 957.4 | 763.3 | 194 |
| pipeline（S-PIPE） | 647.8 | 469.8 | 178 |
| pipeline 省下 | 310 | 294 | |

### 16.4 與 CPU 程式比較，以及輸入大小（wall 中位數，ms）

| reads | V0 | S-BULK | P-BULK-4-H-AOS-I | **P-PIPE-2-AOS** | kc-c1 | kc-c4 -t 4 | kc-c4 -t 12 |
|---|---|---|---|---|---|---|---|
| 10,240 | 197.8 | 193.6 | 200.6 | 208.9 | 30.1 | 21.1 | **13.7** |
| 102,400 | 219.3 | 210.3 | 210.3 | 208.6 | 433.2 | 135.8 | **104.4** |
| 1,024,000 | 509.4 | 349.7 | 265.5 | **259.5** | 3770.2 | 656.7 | 565.1 |
| 4,963,328（完整） | 1499.1 | 957.4 | 537.9 | **468.4** | 18233.2 | 2957.0 | 2471.8 |

完整資料上，P-PIPE-2-AOS 比 kc-c4 `-t 12`（CPU 最快）快 **5.3×**，比 kc-c1 快 39×。

**小輸入時 GPU 版本反而比 CPU 慢（實測）。** 所有 GPU 版本在小輸入時都約 200 ms，這是固定成本：CUDA 初始化約 120 ms、程式啟動與結束約 65 ms（載入 CUDA 函式庫、銷毀 context）、table 配置與清零約 5 ms，而且 table 不論輸入大小都是 2^27 slots。10,240 reads 時 kc-c4 只要 14 ms；102,400 reads 時 kc-c4 仍快 2 倍；1,024,000 reads 時 GPU 快 2.2 倍。

**交叉點（推估）**：用 1M 與完整資料兩點做線性近似，P-PIPE-2-AOS 約為 206 ms + 53 ms／百萬 reads，kc-c4 `-t 12` 約為 81 ms + 484 ms／百萬 reads，交叉點約在 **30 萬 reads**（約 30 MB 的 FASTA）。這只是兩點的線性外推，沒有實測。

**hist kernel 的補充（實測，解釋為推論）**：小輸入時 AoS 的 hist kernel（4.6 ms）比 SoA（1.3 ms）慢 3.5 倍，接近讀取量的比例（2 GiB vs 0.5 GiB），表示空的 table 時它受記憶體頻寬限制。完整資料時兩者都約 34 ms，推測那時受 7,360 萬次對 256 個計數器的 atomic 競爭限制。這也回答了第 12.5 節留下的問題。

### 16.5 記憶體峰值（完整資料，`scripts/memory.py`，`results/memory.csv`）

| 版本 | host RSS 峰值 | GPU 峰值 |
|---|---|---|
| V0 | 1249 MiB | 2196 MiB |
| R-STD-LL | 1926 MiB | 2196 MiB |
| S-BULK | 1245 MiB | 2196 MiB |
| S-BULK-AOS／P-BULK-12-AOS／P-BULK-4-H-AOS-I | 1244–1250 MiB | 2708 MiB |
| S-PIPE | **795 MiB** | **1738 MiB** |
| S-PIPE-AOS／P-PIPE-2-AOS | **795 MiB** | 2250 MiB |
| kc-c1 | 1562 MiB | — |
| kc-c4 -t 4／-t 12 | 1327／1360 MiB | — |

- host RSS 包含 mmap 的輸入檔中被讀到的 page（約 676 MiB，與 page cache 共用），所以不全是程式私有的記憶體。V0 用 getline 讀檔，不計入這部分，但它有 linked list 和一份連續 buffer。
- GPU：SoA table 1.5 GiB、AoS table 2 GiB、整份 reads 473 MiB，另有約 190 MiB 是 CUDA context。pipeline 只需要 2 塊各 6 MiB 的 device buffer，所以 GPU 與 host 都少了約 450 MiB。**pipeline 讓可處理的資料量不再受 GPU 記憶體限制**，剩下的限制只有 table 本身。
- GPU 峰值是用 nvidia-smi 每 20–50 ms 取樣一次，短暫的峰值可能沒量到，但這些配置都持續整個執行過程。

### 16.6 研究問題的回答（實測數據；解釋的部分已在各節標註）

- **RQ：原始程式的瓶頸在哪？** 在 host：linked list 與 getline 讓 host 準備佔 V0 的 44%（664／1499 ms）。換掉之後（S-BULK），瓶頸移到 GPU 的 count kernel（410 ms）。
- **RQ：GPU kernel 受什麼限制？** 隨機 DRAM sector 交易的速率（約 3.24G 個／秒）。block size 與 occupancy 都沒有影響；把 key 與 count 放進同一個 sector 後，交易數減半，kernel 快 1.89 倍（第 11、12 節）。
- **RQ：多執行緒解析能帶來多少？** 解析本身 6.0×（12 執行緒，223 → 37 ms）。但依 Amdahl's law，wall time 只快 1.23×；而且有一半的單執行緒解析時間其實是 page fault（第 13 節）。
- **RQ：pipeline 能帶來多少？哪個重疊最重要？** 解析與 GPU 重疊、複製與 kernel 重疊各省約 100 ms，nsys 證實 96% 的複製被隱藏、GPU 幾乎沒有空檔。pinned memory 沒有讓傳輸變快（PCIe 4.0 x4 已飽和）。pipeline 之後，多執行緒解析不再有幫助，因為 host 已經不在關鍵路徑上（第 15 節）。
- **瓶頸轉移的路徑**：host（V0）→ GPU kernel（S-BULK）→ GPU 與 host 接近（AoS）→ 初始化 + GPU 串行（P-BULK + init 重疊）→ 只剩 GPU kernel 與固定成本（pipeline）。

### 16.7 限制

- 只在一台機器上測（Ryzen 5 8500G、RTX 4070 SUPER、PCIe 4.0 x4）。在 x16 的機器上，h2d 會快很多，pipeline 隱藏複製的效益會變小。
- 輸入都從 page cache 讀取，沒有測冷啟動的磁碟讀取。
- 只測固定長度 100 bp 的 reads、k=31、p=27。
- 小輸入時固定成本主導，table 大小沒有依輸入調整，對 GPU 版本較不利。
- 交叉點與 hist kernel 的解釋是推估或推論，沒有直接驗證。
