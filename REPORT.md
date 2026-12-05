# K-mer 小型效能實驗報告

日期：2026-10-26。所有數字都來自本機實測，原始 logs 在 `logs/`，彙整結果在 `results/`。重跑方式：`./run_all.sh`。

## 1. 環境與設定

| 項目 | 內容 |
|---|---|
| CPU / RAM | AMD Ryzen 5 8500G（6C/12T），30 GiB |
| GPU | NVIDIA GeForce RTX 4070 SUPER（sm_89，56 SMs，12 GB）。此 GPU 同時驅動桌面（Xorg），非獨佔 |
| Driver / CUDA | 580.178.04 / nvcc 12.3（`/usr/local/cuda-12.3`；系統預設 nvcc 11.5 不支援 sm_89） |
| 編譯器 | gcc 9.5.0；Linux 6.8.0 |
| CPU 編譯參數 | `gcc -g -Wall -O2`（kmer-cnt 上游 Makefile）；c3/c4 加 `kthread.c -lpthread` |
| GPU 編譯參數 | `nvcc -O3 --ptxas-options=-O3 -arch=sm_89`（同上游 slurm 腳本，另加 arch） |
| Repo SHA | lh3/kmer-cnt `e2574719cfb784915d80eb5828e78dfae4cfdd7b`；im-mou/gpu-kmer-counter `b1c7d21e8ae9b64cbdf1232f649e494a619ffe99` |
| 資料 | 官方 `M_abscessus_HiSeq_10M.fa.gz`（sha256 `dd2ef49a…e736`）。依檔案順序取前 N 條「剛好 100 bp、只含 ACGT、沒有 31 個連續 A 或 T」的 reads（後者用來排除 canonical key 0），共檢查 1,028,039 條、保留 1,024,000 條。N = 10,240 / 102,400 / 1,024,000，較小規模是較大規模的前綴 |
| 輸入格式 | CPU 讀未壓縮 FASTA（`subN.fa`），GPU 讀純文字、每行一條 read（`subN.txt`）；兩者內容相同已驗證。上游 `parse-data` 對同一份 FASTA 轉出的檔案與 `subN.txt` 完全一致 |
| 參數 | k=31。GPU p=27（單表 2^27 slots；1,024,000 reads 時佔用 17,487,480 個 slots，約 13%，表不會滿）。CPU c2～c4 用預設 p=10（partition bits）。c3/c4 用預設 block 10M bases；c4 用預設 `-t 4`。GPU 一個 thread 處理一條 read，每個 block 1024 threads |
| 量測方式 | 每個設定先暖機 1 次，再跑 5 次，每次都是新 process，依序執行、不互相重疊。報告中位數與最小～最大值。stdout 一律導向檔案。每次執行都檢查退出碼，並比對直方圖是否與 c1 相同 |

`kc-c1-fast.c` 是選做項目，本輪沒有測。

## 2. 速度：完整程式 wall time

Speedup = 基準程式的 wall time 中位數 ÷ cuda-fast 的 wall time 中位數（兩者計時範圍相同：整個 process 從啟動到結束）。

| reads | 程式 | wall 中位數 (s) | 最小～最大 (s) | 直方圖與 c1 相同 | fast 相對此程式的 speedup |
|---|---|---|---|---|---|
| 10,240 | kc-c1 | 0.0304 | 0.0301–0.0321 | 5/5 | 0.15× |
| 10,240 | kc-c2 | 0.0336 | 0.0316–0.0382 | 5/5 | 0.17× |
| 10,240 | kc-c3 | 0.0378 | 0.0371–0.0386 | 5/5 | 0.19× |
| 10,240 | kc-c4 | 0.0210 | 0.0195–0.0216 | 5/5 | 0.11× |
| 10,240 | cuda-fast | 0.1977 | 0.1947–0.2001 | 5/5 | — |
| 10,240 | cuda-slow | 0.2595 | 0.2529–0.2600 | 5/5 | 1.31× |
| 10,240 | cuda-dumb ⚠ | 0.1982 | 0.1978–0.2028 | **0/5** | 結果錯誤，不列 |
| 102,400 | kc-c1 | 0.4402 | 0.4399–0.4666 | 5/5 | 1.94× |
| 102,400 | kc-c2 | 0.3842 | 0.3802–0.3897 | 5/5 | 1.69× |
| 102,400 | kc-c3 | 0.3969 | 0.3958–0.4029 | 5/5 | 1.75× |
| 102,400 | kc-c4 | 0.1361 | 0.1350–0.1380 | 5/5 | 0.60× |
| 102,400 | cuda-fast | 0.2271 | 0.2229–0.2322 | 5/5 | — |
| 102,400 | cuda-slow | 0.8523 | 0.8468–0.8589 | 5/5 | 3.75× |
| 102,400 | cuda-dumb ⚠ | 0.2229 | 0.2200–0.2363 | **0/5** | 結果錯誤，不列 |
| 1,024,000 | kc-c1 | 3.8229 | 3.7971–3.8618 | 5/5 | **8.11×** |
| 1,024,000 | kc-c2 | 3.6874 | 3.6741–3.6961 | 5/5 | **7.82×** |
| 1,024,000 | kc-c3 | 3.6458 | 3.6430–3.7240 | 5/5 | **7.74×** |
| 1,024,000 | kc-c4 (4 threads) | 0.6748 | 0.6682–0.6816 | 5/5 | **1.43×** |
| 1,024,000 | cuda-fast | 0.4713 | 0.4706–0.4875 | 5/5 | — |
| 1,024,000 | cuda-slow | 7.1152 | 7.1090–7.1613 | 5/5 | 15.10× |
| 1,024,000 | cuda-dumb ⚠ | 0.4577 | 0.4531–0.4673 | **0/5** | 結果錯誤，不列 |

一次性 `parse-data` 轉檔（FASTA → 純文字，另外列出，**沒有**算進上表 GPU 的時間）：10,240 reads 0.0027 s；102,400 reads 0.0206 s；1,024,000 reads 0.2021 s。

重點：

- **GPU 不是在每個規模都比較快。** 10,240 reads 時 fast 比所有 CPU 版本慢 5～9 倍，因為固定成本約 0.2 s：建立 CUDA context 約 120 ms，再加上 process 啟動、載入 driver 與結束時的 teardown 約 60 ms（wall 0.198 s，對照程式內部量到的 0.132 s）。到 1,024,000 reads 時，fast 比單執行緒的 c1～c3 快約 8 倍，但只比 4 執行緒的 c4 快 1.43 倍。
- 如果把 `parse-data` 轉檔算進 GPU 流程，1,024,000 reads 時 fast + parse-data ≈ 0.471 + 0.202 = 0.673 s，和 c4 的 0.675 s 幾乎一樣。這是兩種不同的計時範圍，只作補充參考，上表沒有混用。
- 在這個規模下，c2/c3 和 c1 的時間相近。c3 在 10,240 reads 時只有一個 block（1M bases，小於預設 10M），pipeline 沒有東西可以重疊。

## 3. slow 與 fast 的階段時間

所有階段都在程式內量測：host 端用 `clock_gettime`，兩個 kernel 用 CUDA events。表中是 5 次的中位數，單位 ms。各階段說明：

- `host_read`：getline、建 linked list、整理成陣列
- `cuda_init`：用 `cudaFree(0)` 觸發建立 CUDA context
- `alloc`：`cudaMalloc` 加 `cudaMemset`（之後有同步）；slow 另外包含逐條 read 的 `cudaMalloc`
- `h2d`：host 到 device 的傳輸；slow 是逐條 `cudaMemcpy`

| reads | 程式 | host_read | cuda_init | alloc | h2d | count kernel | hist kernel | d2h | cleanup | 程式內合計 | wall |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10,240 | fast | 1.6 | 121.3 | 3.6 | 0.07 | 0.93 | 1.40 | 0.03 | 2.9 | 132.2 | 197.7 |
| 10,240 | slow | 2.1 | 124.6 | 18.0 | 40.6 | 1.05 | 1.41 | 0.03 | 3.0 | 191.4 | 259.5 |
| 102,400 | fast | 15.5 | 123.0 | 3.7 | 1.4 | 8.48 | 2.33 | 0.03 | 4.6 | 159.9 | 227.1 |
| 102,400 | slow | 18.3 | 124.7 | 210.5 | 406.2 | 8.69 | 2.35 | 0.05 | 4.3 | 775.8 | 852.3 |
| 1,024,000 | fast | 155.7 | 121.8 | 3.7 | 15.2 | 84.70 | 9.23 | 0.04 | 20.5 | 408.3 | 471.3 |
| 1,024,000 | slow | 160.8 | 123.6 | 2518.3 | 4055.2 | 84.97 | 9.25 | 0.06 | 19.1 | 6972.9 | 7115.2 |

slow ÷ fast 的比值：

| reads | wall time | count kernel | 兩個 kernel 合計 | 配置 + H2D（slow 對 fast） |
|---|---|---|---|---|
| 10,240 | 1.31× | 1.13× | 1.06× | 58.7 ms 對 3.7 ms |
| 102,400 | 3.75× | 1.02× | 1.02× | 616.7 ms 對 5.0 ms |
| 1,024,000 | 15.10× | 1.00× | 1.00× | 6,573 ms 對 18.9 ms |

**實測結論：** slow 和 fast 的差距幾乎全部來自 slow 逐條 read 的配置和傳輸。以 1,024,000 reads 計算，平均每條 read 的 `cudaMalloc` 約 2.5 µs、`cudaMemcpy` 約 4.0 µs。兩者的 kernel 時間在 1,024,000 reads 時幾乎相同（比值 1.00）。

**推測，尚未 profiling：** slow 的 `char**` 多了一層間接存取，但 kernel 卻沒有變慢。我推測原因是兩種寫法都是每個 thread 依序讀取自己那條 100 bytes 的 read，記憶體存取模式差不多。這點需要 Nsight Compute 才能確認。

另外，在 1,024,000 reads 時，fast 的 wall time 裡 kernel 只佔約 94 ms（20%）。其餘大部分是 host 端讀檔與建 linked list（156 ms）、建立 CUDA context（122 ms），以及 `main` 以外的 process 與 driver 開銷（約 63 ms）。在 10,240 reads 時，掃描 2^27 個 slots 的 hist kernel 比 count kernel 還慢，因為 p 固定為 27。

## 4. cuda-dumb 的 race 驗證

實驗設計：

- 用固定 seed 產生一條 100 bp 的 ACGT read（不是全 A/T），複製數千條；每條 read 有 70 個不同的 canonical 31-mer，而且都不是 0。GPU 表大小用 p=20（約 1M slots），只放約 70 個 keys，所以不會有表滿的問題。
- 期望值由 `scripts/race.py` 裡獨立的字串 oracle 計算：每個 31-mer 視窗取 min(視窗, reverse complement) 後精確計數。
- GPU 端用不計時的 `KC_DUMP` 模式，把整張 keys/values 表正確複製回 host，再與 oracle 逐一比對 key→count。如果同一個 key 出現在多個 slots，就把那些 slots 的 count 加總後再比對。

| seed | 複製數（blocks） | 程式 | 執行次數 | 出錯次數 | 期望總數 | 實得總數（最小～最大） | 不同結果數 |
|---|---|---|---|---|---|---|---|
| 1 | 8,192（8） | cuda-fast | 20 | **0** | 573,440 | 573,440 | 1 |
| 1 | 8,192（8） | cuda-dumb | 20 | **20** | 573,440 | 877–1,166 | 20 |
| 2 | 65,536（64） | cuda-fast | 5 | **0** | 4,587,520 | 4,587,520 | 1 |
| 2 | 65,536（64） | cuda-dumb | 20 | **20** | 4,587,520 | 2,053–2,776 | 20 |
| 3 | 8,192（8） | cuda-fast | 5 | **0** | 573,440 | 573,440 | 1 |
| 3 | 8,192（8） | cuda-dumb | 20 | **20** | 573,440 | 997–1,236 | 20 |

精確 count 差異範例（seed 1，8,192 份複製）：key `648321480374934653` 的期望值是 8,192，dumb 第 1 次執行只得到 **5**；同一個 key 在第 10 次得到 4、第 14 次得到 7。每次 dumb 執行時，70 個 keys **全部**算錯，而且 20 次的總數彼此都不同。seed 2 第 15 次執行時，還出現同一個 key 被寫進兩個 slots 的情況（`dup_key_slots=1`）：dumb 的「檢查空位再寫入」本身也有 race。

**結論：** 輸入相同、執行都完成、表沒有滿，而且使用 atomic 的 fast 在 30/30 次執行都和 oracle 完全一致。在這些條件下，dumb 在 60/60 次執行都產生錯誤計數，所以錯誤可以歸因到非原子的 `values[i]++` 與 key 寫入的 data race。在高競爭資料下，幾乎所有遞增都會遺失（只留下約 0.2%）。

dumb 的程式碼除了 `hash_insert` 之外，資料布局和 fast 相同，所以本身就是配對對照組，不需要另外建立配對版本。

真實資料上也觀察到同樣的問題：dumb 在 3 個規模共 15 次執行中，直方圖沒有一次和 c1 相同。以 1,024,000 reads 第 1 次為例，count=1 的 k-mer 數從 12,039,716 變成 12,040,596，而且 5 次執行產生 5 種不同的直方圖。因此上表 dumb 的時間只能當參考，不能算成有效的加速成果。

## 5. 必要修補

完整 diff 在 `patches/cuda-*.diff`；`patched/bench.h` 是新增的檔案。原有的 hash 架構、平行化方式、slow 逐條配置、fast/dumb 連續配置都保留不變，**dumb 沒有改成 atomic**。

修正的問題：

1. `malloc(strlen(line))` 之後 `strcpy`，會溢位 1 byte（fast、slow、dumb 都有）；slow 的 `reads[i]` 配合 `sprintf` 也一樣。改成多配置 1 byte。
2. 釋放 linked list 時，`free(current)` 之後又讀 `current->next`（use-after-free）。改成先保存下一個節點。
3. 兩個 D2H copy 的 destination 是 `ht->keys/values`，但那其實是 device pointer。實測在 UVA 下 CUDA 不會回報錯誤，而是把約 1.5 GB 的資料以 device-to-device 方式複製到自己身上，而且結果從沒被使用，所以移除。原版和修補版 fast 在 1,024,000 reads 的 wall time 中位數是 0.4839 s 對 0.4760 s，直方圖相同（`logs/orig_vs_patched/`）。

只為量測而加的部分：

- CUDA 錯誤檢查：每個 CUDA 呼叫與 kernel launch 都檢查，失敗時以 exit 2 結束。
- 用 `cudaFree(0)` 把建立 context 的時間獨立出來；在 memset 之後加一次同步，讓非同步 memset 的時間算進 `alloc`。
- 階段計時寫到 stderr。
- 新增 `KC_DUMP` 驗證模式。它只在 race 實驗中使用，而且在計時範圍之外。

已知但**沒有修改**的問題：

- slow 的逐條 device 緩衝區沒有 `cudaFree`，等 process 結束才釋放。
- slow 的 grid 用整數除法，read 長度也寫死為 100。這兩點透過讓 read 數為 1024 的倍數、read 長度固定 100 bp 來避開。
- dumb 的 `ht->count` 也有 race，但它不影響直方圖。

## 6. 後續加速方向（初步）

1. **端到端 I/O 與啟動開銷（已有實測證據）。** 1,024,000 reads 時，fast 的 kernel 只佔 wall time 約 20%；host 讀檔與 linked list（156 ms）加上建立 CUDA context（122 ms）比 kernel 還大。可以考慮的方向是用雙 buffer 加 CUDA streams，讓「讀取／解析一批 reads」和「H2D + kernel」重疊，同時省掉 linked list，直接讀進連續的 pinned buffer。這個方向是根據階段時間表提出的；實際能加速多少尚未驗證，而且需要用更大的資料（例如完整的 10M reads）確認比例是否維持。
2. **count kernel 的記憶體存取（待驗證假設）。** 間接證據是：在真實資料上，dumb 拿掉 atomic 後 count kernel 只快約 23%（64.8 ms 對 84.7 ms），代表 atomic 本身可能不是最主要的成本。不過 dumb 的探測邏輯也不同，所以這只能當上限參考。
   - 候選做法一：把 reads 轉置成 column-major，改善 coalescing，因為目前相鄰 threads 讀取位置相隔 100 bytes。
   - 候選做法二：用 shared memory／warp 層級先合併重複的 k-mer。race 實驗顯示，同一個 key 的更新可能高度集中，這在高重複資料上可能有效。
   - 需要先用 Nsight Compute 確認 kernel 的瓶頸是記憶體存取還是 atomic 競爭。

本輪沒有實作任何加速方法，以上都還不是已證實的加速結果。

## 7. 檔案

- `run_all.sh`：建置、產生資料、測速、race 實驗、彙整，一次重跑全部
- `scripts/`：`make_subsets.py`、`bench.py`、`race.py`（含 oracle）、`summarize.py`、`patch_cuda.py`
- `patches/`、`patched/`：修補 diff 與修補後的原始碼；`sources/` 是唯讀的上游 clone
- `results/`：`results.csv`（彙整）、`runs.csv`（每次執行）、`race_runs.csv`、`summary_tables.md`、`env.txt`
- `logs/`：每次執行的 stdout/stderr、race 實驗的 dump 與 oracle

## 8. 補充量測（2026-10-26 晚）

### 8.1 c4 執行緒數（1,024,000 reads；暖機 1 次 + 3 次取中位數，直方圖皆與 c1 相同）

c4 是 C + Pthreads（作者自寫的 `kthread.c`：`kt_for` 平行 for 加 work stealing，`kt_pipeline` 用 mutex/condvar 串三步 pipeline）。`-t` 只控制第三步插入的 worker 數，沒有上限；README 的「2+4 threads」是作者測試時的設定。

| `-t` | 1 | 2 | 4 | 6 | 12 |
|---|---|---|---|---|---|
| wall (s) | 1.509 | 0.918 | 0.678 | 0.598 | 0.565 |
| fast 相對 c4 的 speedup | 3.20× | 1.95× | 1.44× | 1.27× | 1.20× |

6 → 12 執行緒幾乎沒有再加速。推測是單執行緒的讀檔與抽取 k-mer 成為瓶頸，尚未驗證。`-t 12` 時是 12 個 worker 加 pipeline 執行緒跑在 12 個硬體執行緒上，有輕微的超額配置。原始 logs 在 `logs/c4_threads/`。

### 8.2 完整資料集（`scripts/make_full.py`）

官方檔案共 5,000,000 條 reads。用同樣的條件過濾並截成 1024 的倍數後，剩 4,963,328 條，共 73,601,803 個不同的 canonical 31-mer。GPU 表用 p=27，佔用率約 55%。每個設定暖機 1 次、跑 3 次，結果和 c1 的直方圖完全相同。原始 logs 在 `logs/full/`。

| 程式 | wall 中位數 (s) | 最小～最大 | fast 相對此程式的 speedup |
|---|---|---|---|
| kc-c1 | 18.763 | 18.692–18.782 | 12.35× |
| kc-c4 `-t 4` | 3.018 | 2.962–3.033 | 1.99× |
| kc-c4 `-t 12` | 2.434 | 2.432–2.437 | 1.60× |
| cuda-fast | 1.519 | 1.517–1.521 | — |

fast 各階段時間（ms，中位數）：

| host_read | cuda_init | alloc | h2d | count kernel | hist kernel | cleanup | 程式內合計 | wall |
|---|---|---|---|---|---|---|---|---|
| 712.4 | 121.4 | 3.7 | 74.4 | 411.3 | 33.6 | 75.1 | 1432.3 | 1519 |

- host 端讀檔與建 linked list 佔 wall time 的 47%，兩個 kernel 合計佔 29%。
- 依 Amdahl 定律，就算 kernel 變得無限快，wall time 也只能降到約 1.07 s，最多 1.42 倍。
- count kernel 的處理速度約 0.84 G k-mers/s，和 1,024,000 reads 時差不多。

### 8.3 Nsight Compute：count kernel（1,024,000 reads，p=27，`--set full`）

報告檔在 `logs/ncu/count_{fast,dumb}.ncu-rep`。

| 指標 | fast | dumb（非 atomic，結果錯誤） |
|---|---|---|
| Duration（ncu 量測） | 88.2 ms | 66.8 ms |
| DRAM 頻寬使用率（%／GB/s） | 20.95% / 103 GB/s | 20.79% / 102 GB/s |
| SM 運算使用率 | 0.88% | 1.07% |
| stall：long scoreboard（每次 issue 的週期） | 899 / 925（97%） | 676 / 705（96%） |
| L2 hit rate | 32% | 56% |
| L1 hit rate | 19.5% | 15.2% |
| 理論／實際 occupancy | 66.7% / 64.5% | 66.7% / 63.9% |
| global load sectors / requests | 117.2M / 19.5M（6.0） | 251.1M / 28.2M（8.9） |
| global atomic sectors / requests | 146.1M / 7.6M | 0 |

實測結論：

- count kernel 是**記憶體延遲瓶頸**。warps 大多在等 global memory 的資料，DRAM 頻寬和運算單元都還有很多空間。
- hash table 有 1.5 GB，遠大於 L2 的 48 MB，所以 L2 hit rate 只有 32%。
- 每個 block 有 1024 個 threads，一個 SM 只能放 1 個 block，所以理論 occupancy 上限是 66.7%。
- fast 每個 k-mer 做一次 `atomicCAS` 和一次 `atomicAdd`，合計約 1.4 億次 global atomic（ncu 計為 7.6M 個 warp 層級 requests、1.46 億個 sectors）；dumb 沒有 atomic，DRAM 讀寫量也少了一些，kernel 快了約 24%。

以下是待驗證的推論：

1. 改用較小的 block（256 或 512 threads），可以把 occupancy 提高到 100%，讓更多 warps 同時在等記憶體，以藏住延遲。
2. 把 hash table 切成 partition，讓每個子表都能放進 L2，或用 shared memory 計數，可能提高 cache 命中率，降低延遲。
3. 把 reads 轉置，讓相鄰 threads 讀相鄰位址，可以減少 load sectors。

### 8.4 單執行緒解析時間（完整資料 4,963,328 reads；暖機 1 次 + 5 次取中位數）

測試程式 `tools/parse_only.c` 使用 kmer-cnt 的 `kseq.h`，只解析、不計數。`full.fa.gz` 是用 `gzip -6` 壓縮 `full.fa` 得到的，內容與 `full.fa` 相同。原始 logs 在 `logs/parse/`。

| 量測項目 | wall 中位數 (s) | 範圍 (s) |
|---|---|---|
| `cat full.fa > /dev/null`（從 page cache 讀取原始檔） | 0.075 | 0.074–0.076 |
| kseq 解析 `full.fa` | 0.432 | 0.426–0.437 |
| kseq 解析 `full.fa`，並複製到連續 buffer | 0.619 | 0.614–0.631 |
| kseq 解析 `full.fa.gz` | 1.879 | 1.874–1.881 |
| kseq 解析 `full.fa.gz`，並複製到連續 buffer | 2.072 | 2.070–2.092 |
| kc-c4 `-t 12` 讀 `full.fa.gz`（完整計數，供參考） | 2.808 | 2.741–2.868 |

實測重點：

- 讀未壓縮的 FASTA 時，單執行緒「解析＋複製」需要 0.62 s，GPU 端的 H2D 加上兩個 kernel 約 0.52 s，兩者相當。
- 讀 gzip 時，單執行緒解壓加解析就要 1.88 s，是 GPU 端計算時間的 3.6 倍。
- 同一份 gzip 資料，c4 `-t 12` 要 2.81 s，比讀未壓縮 FASTA 的 2.43 s 慢 0.37 s。

以下是待驗證的推論：

- 單一 gzip stream 只能依序解壓，無法任意切段平行處理（BGZF 例外）。所以如果輸入是一般的 `.gz`，任何 pipeline 的總時間下限大約是 1.9 s。
- c4 的第二步「抽取 k-mer 並分桶」在每個 batch 上是單執行緒。這可能是它在讀未壓縮 FASTA 時，6 執行緒之後就很難再加速的原因。
