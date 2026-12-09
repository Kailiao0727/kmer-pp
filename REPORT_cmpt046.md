# 最終測試機 cmpt046 的實驗結果

最終評估改在cmpt046 上進行。這份報告整理在這台機器上重跑的結果，並和開發機（`REPORT_versions.md`）對照。

- 程式碼：和開發機完全相同。上傳的 27 個程式／腳本檔案逐 byte 比對一致，只有編譯目標不同（`sm_120`，CUDA 12.8）。
- 資料：同一份資料，md5 與開發機相同（`out-cmpt046/build.log`）。
- 原始輸出：`out-cmpt046/`。
- 標註：**實測**是量到的數字；**推論**是從數字得出的解釋，沒有直接驗證；**推估**是外推或換算。

## 1. 摘要

- **最終版本 P-PIPE-2-AOS 完整資料 569 ms**：相對 V0 快 3.35×，相對最快的 CPU 程式（kc-c4 `-t 4`）快 5.7×。開發機上分別是 468 ms、3.20×、5.3×。
- **兩台機器的結論相同（實測）**：
  - 瓶頸的移動路徑一樣。
  - AoS 和 pipeline 都是最大的改進，而且效果可以相加。
  - pipeline 之後只剩 GPU count kernel 和固定成本，多個 parser 沒有幫助。
- **主要差異：count kernel 慢約 1.6 倍（實測）**。SoA 是 661 ms 對 410 ms，AoS 是 363 ms 對 217 ms。所以 GPU 在總時間裡的比重更大，AoS 的收益也更大，省下 293 ms（開發機 194 ms）。
- **CPU 端差異（實測）**：
  - 單執行緒解析比較快：S-BULK host_read 151 ms 對 229 ms。推論原因是 cmpt046 的 THP 設成 `always`，不需要 `-H` 就有 huge pages。
  - 多執行緒解析在 3 個 threads 就到頂（約 70 ms）。
- **限制**：
  - 沒有 Nsight（ncu、nsys），這台機器只做計時。
  - 機器是 KVM 虛擬機，看不到真實的 CPU 拓撲。
  - 部分實驗進行時，節點上還有其他使用者的 job（第 9 節）。

## 2. 環境

| 項目 | cmpt046 | 開發機（對照） |
|---|---|---|
| CPU | Intel i5-10500（6C/12T 的實體 CPU），KVM 虛擬機。Slurm 配給 6 個 vCPU（0–5），VM 裡看到的是 12 cores × 1 thread | AMD Ryzen 5 8500G（6C/12T） |
| RAM | 11.9 GB，Slurm 沒有另外限制記憶體（cgroup `memory.max` = max） | — |
| GPU | NVIDIA GeForce RTX 5050，8 GB（8151 MiB），sm_120，persistence mode 開啟 | RTX 4070 SUPER，12 GB，sm_89，同時驅動桌面 |
| PCIe | Gen3 x8（理論 7.9 GB/s） | Gen4 x4（理論 7.9 GB/s） |
| Driver／CUDA | 590.48.01；nvcc 12.8.93 | 580.196.07；nvcc 12.3 |
| 編譯 | `nvcc -O3 --ptxas-options=-O3 -arch=sm_120`；CPU 程式 `gcc 12.2 -O2` | 相同旗標，`-arch=sm_89` |
| OS | Debian 12，Linux 6.1.0-54 | Ubuntu，Linux 6.8 |
| THP | **`[always]`** | `[madvise]` |
| 工具 | 沒有 ncu、nsys、`/usr/bin/time` | 都有 |

兩邊的 count kernel 都用 26 個 registers，沒有 spill（`out-cmpt046/build.log`）。

**資料位置**：home 目錄在 NFS 上（`/net/gcs`）。從 job 866823 開始，資料先複製到節點本機的 `/tmp`（ext4）再執行。每個版本都先暖機一輪，所以量測時輸入檔已經在 page cache 裡，兩台機器的條件一樣。

**量測方式**：和開發機相同。每個版本先暖機 1 次，再跑 5 次，多個版本交錯執行，每次都是新的 process。表格中的數字是 5 次的中位數，單位 ms。執行緒數改成 1、2、3、6，以配合 6 個 CPU。

## 3. 執行紀錄

| Slurm job | 時間 | 內容 | 結果 |
|---|---|---|---|
| 864868 | 12/08 16:38 | probe、build、verify（19 分鐘） | 全部通過 |
| 864892 | 12/09 02:42 | probe（補完整的環境資訊） | `env.txt` |
| 866823 | 12/09 13:12 | base、layout、workers、init、pipe | 第 4–7 節 |
| 867139 | 12/09 13:47 | ppipe、final、memory | 第 7–8 節 |

沒有在這台機器上跑的實驗：
- `blocks`、`combo`、`pool`：開發機上已經有結論，時間又有限，所以省略。
- `nsys`、`ncu`：機器上沒有這兩個工具。

`final` 用的參數（`PIPE_B=65536 PIPE_S=2 FINAL_BULK_T=4 FINAL_PIPE_T=2`）是依第 6、7 節的結果選的，和開發機相同。

## 4. 正確性（實測）

`versions.py verify` 共 7 組，全部 `ALL OK`，見 `out-cmpt046/console/verify.log`：

- **62 項小資料比對**：sub10240 和 Python oracle 逐 key 完全一致，658,356 個 keys，沒有錯誤也沒有重複。包含多行 FASTA 的版本。
- **65 項完整資料比對**：整張 hash table 的指紋都是 `slots=73601803 total=347432960 sum=786456e993410e81 xor=9f54ebf63f6e89cb`，**和開發機完全相同**（`REPORT_versions.md:229`），直方圖也和 kc-c1 相同。
- **kc-c1 參考直方圖**：4 個資料集都和開發機相同（`out-cmpt046/build.log`）。
- **效能量測的執行**：全部 rc=0，直方圖都和 kc-c1 相同。

## 5. 基準與 hash table layout（job 866823）

### 5.1 V0 → R-STD-LL → S-BULK（`base`，完整資料）

| 版本 | wall | host_read | cuda_init | alloc | h2d | count kernel | hist | cleanup |
|---|---|---|---|---|---|---|---|---|
| V0 | 1839.5 | 623.3 | 103.3 | 5.5 | 75.3 | 660.7 | 26.7 | 125.4 |
| R-STD-LL | 1698.3 | 475.9 | 102.6 | 5.5 | 75.0 | 660.7 | 26.7 | 135.3 |
| S-BULK | **1090.9** | **150.9** | 102.6 | 5.5 | 75.2 | 660.5 | 26.7 | 17.8 |
| 開發機 S-BULK | 958.9 | 228.8 | 114.0 | 3.7 | 74.5 | 410.0 | 33.6 | 41.4 |

- **拿掉 linked list 仍然是 host 端最大的改進（實測）**。R-STD-LL → S-BULK：host_read 少 325 ms，cleanup 少 118 ms，wall 快 1.56×（開發機 1.39×）。
- **h2d 兩台都是 75 ms（實測）**，496 MB 約 6.6 GB/s。兩邊 PCIe 的理論頻寬相同（Gen3 x8 = Gen4 x4）。
- **count kernel 變成 661 ms（實測）**，佔 S-BULK wall 的 61%（開發機 43%）。
- **S-BULK 的 host_read 比開發機少 78 ms，cleanup 少 24 ms（實測）**。推論原因是 THP 設成 `always`：開發機上加 `-H`（huge pages）也有同樣的效果，S-BULK host_read 223 → 107 ms，cleanup 40 → 21 ms（`REPORT_versions.md` §13.3）。

### 5.2 SoA vs AoS（`layout`，完整資料）

| 版本 | wall | count kernel | hist | alloc |
|---|---|---|---|---|
| S-BULK（SoA） | 1087.4 | 660.6 | 26.8 | 5.5 |
| S-BULK-AOS | **791.6** | **363.3** | 27.6 | 7.2 |

- **AoS 讓 count kernel 快 1.82×（實測）**，開發機是 1.89×。在 `final` 那個 job 是 645.8 → 351.9，也就是 1.84×。
- 開發機用 Nsight Compute 量到的結論是：kernel 受隨機 DRAM sector 交易的速率限制，而 AoS 讓每個 k-mer 的交易數減半。cmpt046 沒有 ncu，無法直接確認，但同一個改動帶來接近的倍數，和這個解釋一致（推論）。
- **為什麼 count kernel 比開發機慢約 1.6 倍（推論）**：SoA 661 / 410 = 1.61×，AoS 363 / 217 = 1.68×。依公開規格，RTX 5050 是 128-bit GDDR6，記憶體 clock 10001 MHz（nvidia-smi），約 320 GB/s；RTX 4070 SUPER 約 504 GB/s，比例 1.58×。兩者相近。這只是用規格換算，沒有量測 DRAM 交易數。

## 6. 多執行緒解析與 CUDA 初始化重疊（job 866823）

### 6.1 P-BULK（`workers`，完整資料，GPU 端都是 SoA）

| 版本 | host_read | 相對 S-BULK | wall |
|---|---|---|---|
| S-BULK | 149.1 | 1.00× | 1090.4 |
| S-BULK-H | 149.0 | 1.00× | 1090.0 |
| P-BULK-1 | 149.5 | 1.00× | 1089.2 |
| P-BULK-2 | 84.4 | 1.77× | 1023.8 |
| **P-BULK-3** | **70.1** | **2.13×** | 1009.2 |
| P-BULK-3-H | 68.7 | 2.17× | 1008.6 |
| P-BULK-6 | 72.9 | 2.05× | 1021.6 |
| P-BULK-6-H | 73.2 | 2.04× | 1012.3 |
| P-BULK-3-G | 128.7 | 1.16× | 1073.4 |
| P-BULK-6-G | 131.1 | 1.14× | 1072.5 |

- **`-H` 沒有作用（實測）**：THP 已經是 `always`，所以有沒有加 `-H`，結果都在誤差內。
- **3 個 threads 就到頂，約 70 ms（實測）**。開發機在 6 個 threads 時是 42–53 ms，12 個 threads 是 37 ms。
- **到頂的原因是 page fault，不是 CPU 不夠（推論）**。第 7.2 節的 P-PIPE 會重複使用 buffer，沒有第一次寫入的 page fault。在那裡，最忙的 parser 的實際解析時間從 1 → 6 個 parser 是 136 → 26 ms，接近線性。P-BULK 每次都要寫入一塊新的 496 MB buffer，第一次寫入的 page fault 在 VM 裡比較貴：要經過兩層位址轉換，而且 THP `always` 時每次要清零 2 MB。這部分沒有用工具驗證。
- **gather（`-G`）多花約 58 ms（實測）**，比 6 個 workers 省下的時間還多，和開發機的結論相同：不要 gather。

### 6.2 CUDA 初始化與解析重疊（`init`，完整資料）

| 版本 | host_read | cuda_init（等待） | 初始化本身 | count | wall |
|---|---|---|---|---|---|
| S-BULK | 153.1 | 104.1 | — | 660.8 | 1097.1 |
| S-BULK-I | 162.2 | 0.0 | 115.3 | 660.7 | **996.8** |
| S-BULK-AOS-I | 158.1 | 0.0 | 114.9 | 363.5 | 697.3 |
| P-BULK-6-AOS | 70.9 | 103.8 | — | 363.3 | 716.3 |
| P-BULK-6-AOS-I | 79.6 | 48.0 | 127.3 | 363.3 | 669.1 |
| **P-BULK-3-H-AOS-I** | 78.4 | 38.7 | 116.0 | 363.4 | **654.5** |
| P-BULK-4-H-AOS-I | 76.6 | 43.2 | 116.8 | 363.4 | 658.0 |

「初始化本身」是 stderr `INIT thread=` 的中位數。

- **單執行緒解析（約 155 ms）比初始化（約 115 ms）久，所以初始化被完全隱藏（實測）**。S-BULK-I 省下 100 ms。
- **多執行緒解析只要約 77 ms，初始化變成關鍵路徑（實測）**，還要再等 39–48 ms。
- **P-BULK-3 和 P-BULK-4 的差距在誤差內**。654.5 對 658.0，五次的範圍是 652–658 和 654–665。`final` 沿用開發機的 P-BULK-4-H-AOS-I，兩台的版本名稱才會一致。

## 7. Pipeline（job 866823、867139）

### 7.1 S-BATCH vs S-PIPE（`pipe`，完整資料，GPU 端都是 SoA，wall）

| 版本 | 16K reads | 64K | 256K | 1M |
|---|---|---|---|---|
| S-BATCH（不重疊） | 1141.4 | 1099.7 | 1068.8 | 1043.8 |
| S-PIPE，1 stream | 1091.6 | 992.3 | 952.5 | 950.7 |
| S-PIPE，2 streams | 893.6 | **871.1** | 873.4 | 900.5 |
| S-PIPE，4 streams | **868.2** | 869.5 | 881.5 | 902.4 |

同一組的參考值：S-BULK 1090.6，S-BULK-I 991.5。

- **只分批、不重疊沒有幫助（實測）**：S-BATCH-64K 1099.7，和 S-BULK 的 1090.6 差不多。
- **2 個以上 streams 時，16K–256K 的結果都在 868–882 之間（實測）**。差距不到 1.6%，和開發機一樣是平的。`final` 選 64K、2 streams，和開發機相同。
- **pipeline 只受 GPU 限制（實測）**：S-PIPE-64K-S2 的 pipeline 時間 662.8 ms，count kernel 單獨 660.6 ms，只多 2 ms。開發機上多 4 ms。
- 1M 的 batch 太大，pipeline 頭尾無法重疊的部分變長，慢了約 30 ms。

### 7.2 P-PIPE：多個 parser（`ppipe`，64K reads、2 streams，完整資料）

| parsers | parse_busy | SoA wall | SoA pipeline | AoS wall | AoS pipeline |
|---|---|---|---|---|---|
| 1 | 136 | 854.4 | 647.4 | **565.7** | 353.5 |
| 2 | 71 | 852.0 | 647.1 | 570.5 | 353.8 |
| 3 | 48–50 | 856.0 | 647.5 | 569.1 | 353.9 |
| 6 | 26 | 858.4 | 646.8 | 568.5 | 354.1 |

parse_busy 是最忙的 parser 扣掉等待後的時間，SoA 和 AoS 的數字相近，表中合併列出。同一組的參考值：P-BULK-4-H-AOS-I 644.2，count kernel（AoS）351.4。

- **多個 parser 沒有幫助（實測）**。1–6 個 parser 的 wall 差距在 1% 以內，五次的範圍是 562–574 ms。和開發機的結論相同。
- **原因（實測）**：單一 parser 只要 136 ms，比 AoS 的 count kernel（351 ms）短得多，GPU 不會等 parser。AoS 的 pipeline 只比 count kernel 多 2 ms。
- 實際解析時間隨 parser 數接近線性下降（136 → 26 ms，5.2×），表示解析本身可以平行。但它不在關鍵路徑上，所以 wall 不變。

## 8. 最終評估（`final`，job 867139）

### 8.1 消融：從 V0 一步一步到最終版本（完整資料，wall 中位數，ms）

| # | 版本 | 這一步改了什麼 | wall（最小–最大） | 相對 V0 | 這一步省下 | 開發機 |
|---|---|---|---|---|---|---|
| 0 | V0 | 原始（patched）cuda-fast | 1908.1（1884–1918） | 1.00× | — | 1499.1 |
| 1 | R-STD-LL | FASTA + mmap parser，仍用 linked list | 1677.8（1674–1682） | 1.14× | 230 | 1336.1（1.12×） |
| 2 | S-BULK | 直接寫進連續 buffer | 1068.5（1067–1070） | 1.79× | 609 | 957.4（1.57×） |
| 3 | S-BULK-AOS | 16-byte AoS slot | 776.0（774–778） | 2.46× | 293 | 763.3（1.96×） |
| 4 | P-BULK-6-AOS | 6 個 Pthreads 解析 | 704.7（703–708） | 2.71× | 71 | P-BULK-12-AOS 578.4（2.59×） |
| 5 | P-BULK-4-H-AOS-I | huge pages + 初始化重疊 | 647.0（643–649） | 2.95× | 58 | 537.9（2.79×） |
| 6 | S-PIPE-AOS | pipeline（1 個 parser、64K、2 streams） | 569.1（564–576） | 3.35× | 78 | 469.8（3.19×） |
| 7 | **P-PIPE-2-AOS** | pipeline + 2 個 parser | **569.3**（567–584） | **3.35×** | 0（誤差內） | 468.4（3.20×） |

**V0 的 cuda_init 偏高（實測，原因是推論）**。這一輪 V0 的 cuda_init 是 206 ms，其他版本都約 104 ms。在 `base` 那組，V0 的 cuda_init 是 103 ms。

`final` 的每一輪中，V0 都接在 CPU 程式（kc-c1、kc-c4）之後執行，此時 GPU 已經閒置了十幾秒。而且閒置越久，V0 的 cuda_init 越高：

| 資料集 | 前面 CPU 程式的時間 | V0 的 cuda_init |
|---|---|---|
| 10,240 | 約 0.1 秒 | 109 ms |
| 1,024,000 | 約 5 秒 | 157 ms |
| 完整 | 約 24 秒 | 206 ms |

推論是 GPU 閒置後進入低功耗狀態（`env.txt` 顯示閒置時 PCIe 降到 Gen1），喚醒需要時間。開發機的 `final` 也有同樣的現象：V0 的 cuda_init 是 152 ms，平常約 118 ms。

如果把 V0 的 cuda_init 換成同一輪 R-STD-LL 的 103 ms，V0 約 1805 ms，P-PIPE-2-AOS 相對 V0 約 **3.17×**（推估）。報告引用時建議兩個數字都列出。

**2×2 交叉（實測）**：AoS 和 pipeline 的效果大致可以相加，和開發機相同。

| | SoA | AoS | AoS 省下（開發機） |
|---|---|---|---|
| 不分批（S-BULK） | 1068.5 | 776.0 | 293（194） |
| pipeline（S-PIPE） | 854.3 | 569.1 | 285（178） |
| pipeline 省下（開發機） | 214（310） | 207（294） | |

兩台機器的差異是可以解釋的（推論）：
- **AoS 在 cmpt046 省得更多**：這台的 count kernel 慢，交易數減半，省下的絕對時間就更多。
- **pipeline 在 cmpt046 省得較少**：pipeline 隱藏的是 解析 + h2d，約等於 host_read + h2d − 2 ms。cmpt046 的解析比較快，可以隱藏的時間就比較少：146 + 74 ≈ 220 ms，開發機約 225 + 75 ≈ 300 ms。

**P-PIPE-2-AOS 和 S-PIPE-AOS 在兩台機器上都打平（實測）**：569.3 對 569.1，開發機 468.4 對 469.8。

### 8.2 與 CPU 程式比較，以及輸入大小（wall 中位數，ms）

| reads | V0 | S-BULK | P-BULK-4-H-AOS-I | **P-PIPE-2-AOS** | kc-c1 | kc-c4 -t 4 | kc-c4 -t 6 |
|---|---|---|---|---|---|---|---|
| 10,240 | 176.1 | 173.0 | 180.7 | 182.5 | 42.0 | 25.0 | **24.4** |
| 102,400 | 205.7 | 191.3 | 191.2 | 190.2 | 445.7 | **163.4** | 164.5 |
| 1,024,000 | 558.4 | 347.7 | 265.5 | **252.0** | 3573.3 | 701.9 | 739.7 |
| 4,963,328（完整） | 1908.1 | 1068.5 | 647.0 | **569.3** | 17909.8 | 3260.5 | 3296.6 |

- **完整資料上，P-PIPE-2-AOS 比 kc-c4 `-t 4` 快 5.7×，比 kc-c1 快 31×（實測）**。開發機上是比 kc-c4 `-t 12` 快 5.3×，比 kc-c1 快 39×。
- **kc-c4 的 `-t 6` 沒有比 `-t 4` 快（實測）**。小資料時的波動也比較大：五次的範圍在 1,024,000 reads 是 722–809 ms，在 102,400 reads 是 141–169 ms。推論是 kc-c4 除了 worker 之外還有讀檔和主執行緒，6 個 worker 會和它們搶 6 個 vCPU。
- **kc-c1 和開發機幾乎一樣（實測）**：17.9 秒對 18.2 秒。
- **小輸入時 GPU 版本比較慢（實測）**。GPU 版本最少約 173–183 ms，都是固定成本：
  - CUDA 初始化約 108 ms；
  - 程式啟動與結束約 50 ms（wall − total_in_prog）；
  - 2^27 個 slot 的 table 配置和清零約 5–7 ms。
- **交叉點（推估）**：實測上，102,400 reads 時 CPU 仍然比較快，1,024,000 reads 時 GPU 快 2.8×。估計交叉點約在 **15–23 萬 reads**：
  - 在這兩點之間做線性內插，得到約 15 萬；
  - 用 1M 和完整資料兩點做線性外推（開發機用的方法），得到約 23 萬。

  開發機的交叉點約 30 萬 reads。cmpt046 的交叉點比較低，推論原因是 CPU 程式比較慢（只有 6 個 vCPU），而 GPU 的固定成本差不多。

### 8.3 記憶體峰值（完整資料，`out-cmpt046/results/memory.csv`）

| 版本 | host RSS 峰值 | GPU 峰值 | 開發機（host／GPU） |
|---|---|---|---|
| V0 | 1260 MiB | 2098 MiB | 1249／2196 |
| R-STD-LL | 1939 MiB | 2098 MiB | 1926／2196 |
| S-BULK | 1257 MiB | 2098 MiB | 1245／2196 |
| S-BULK-AOS／P-BULK-6-AOS／P-BULK-4-H-AOS-I | 1258–1264 MiB | 2610 MiB | 1244–1250／2708 |
| S-PIPE | **810 MiB** | **1642 MiB** | 795／1738 |
| S-PIPE-AOS／P-PIPE-2-AOS | **810 MiB** | 2154 MiB | 795／2250 |
| kc-c1 | 1562 MiB | — | 1562 |
| kc-c4 -t 4／-t 6 | 1332／1343 MiB | — | 1327（-t 4） |

- host RSS 比開發機多約 5–20 MiB（實測）。
- GPU 峰值每個版本都比開發機少 96–98 MiB（實測），差別只在固定的部分。推論是 CUDA context 的大小不同（不同 driver 和 GPU）。
- 8 GB 的 VRAM 對最終版本綽綽有餘：table 2 GiB + 2 塊 batch buffer + context，共 2.1 GiB。
- 這台的 host RSS 是用 `wait4()` 的 `ru_maxrss` 量的，因為機器上沒有 `/usr/bin/time`。在開發機上確認過，兩種方法的數字相同。

## 9. 量測可信度與限制

- **同一個 job 內的結果很穩定（實測）**。完整資料的 GPU 版本，五次的範圍大多在中位數 ±1.5% 以內。最大的是 P-PIPE-2-AOS 的 3.1%，因為有一次跑到 584 ms。
- **不同 job 之間，count kernel 差約 2–3%（實測）**：
  - job 866823：SoA 660.7、AoS 363.3；
  - job 867139：SoA 645.8、AoS 351.4–351.9。

  原因不明，可能是 GPU clock 或溫度。所有比較都在同一個 job、同一組內進行，倍數不受影響。
- **其他使用者的 job（實測）**：job 866823 跑 `base`、`layout`、`workers` 時，節點上同時有另一位使用者的 job（2、4、6 CPUs，Slurm 另外分配 CPU 與 GPU）。這些組的結果和之後沒有其他 job 時的 `init`、`pipe` 一致，例如 S-BULK 分別是 1090.9、1087.4、1090.4 和 1097.1、1090.6 ms。所以沒有觀察到明顯影響，但無法排除共用記憶體頻寬的影響。`final` 進行時節點上只有我們的 job。
- **沒有 profiler**：kernel 是記憶體交易受限、pipeline 有重疊，這兩點的直接證據都來自開發機的 Nsight。cmpt046 上只能用計時間接確認，例如 pipeline 時間約等於 count kernel 時間。
- **KVM**：VM 裡看不到 hyperthread 的配對方式，「3 個 threads 到頂」不能完全排除是 vCPU 對應到同一個實體核心的兩個 hyperthread。
- 和開發機相同的限制：只測固定 100 bp 的 reads，k=31，p=27；輸入都從 page cache 讀；table 大小不隨輸入大小調整，對小輸入的 GPU 版本較不利。

## 10. 重現方式

在 cmpt046 的登入節點上，詳細說明見 `cluster/README.md`：

```bash
cd ~/kmer-bench
sbatch cluster/suite.sh probe build verify                                   # 約 20 分鐘
sbatch cluster/suite.sh base layout workers init pipe                        # 約 5 分鐘
PIPE_B=65536 PIPE_S=2 FINAL_BULK_T=4 FINAL_PIPE_T=2 \
  sbatch cluster/suite.sh ppipe final memory                                 # 約 6 分鐘
```

輸出在 `out-cmpt046/`：
- `console/<stage>.log`：各組的中位數表格與每次執行的結果；
- `results/versions_runs.csv`：每次執行的 wall 和各階段時間；
- `results/memory.csv`：記憶體峰值；
- 每次執行的 stdout／stderr（`logs/versions/`）、kc-c1 參考直方圖（`ref/`）只留在本機，沒有放進 git：所有數字都已經在 `console/` 和 `results/` 裡，而且同名版本的 log 會被後面的組覆蓋，不是完整紀錄；
- `env.txt`、`build.log`：環境資訊與編譯輸出。
- Slurm 的 log（`kmer-bench-<jobid>.log`）內容和 `console/` 相同，只多了列出節點上其他使用者 job 的行，所以沒有放進 git。
