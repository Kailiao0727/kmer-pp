# CPU–GPU 混合 k-mer 計數（NYCU PP-f26 期末專題）

以 [im-mou/gpu-kmer-counter](https://github.com/im-mou/gpu-kmer-counter) 的 `cuda-fast` 為起點（V0），計算 canonical 31-mer 的出現次數直方圖。我們逐步改進 host 端的資料準備、GPU hash table 的記憶體配置，以及 CPU 與 GPU 之間的重疊方式，並和 [lh3/kmer-cnt](https://github.com/lh3/kmer-cnt) 的 CPU 程式比較。

## 正式結果：以 cmpt046 為準

最終測試機是課程指定的 **cmpt046**：Intel i5-10500（Slurm 配給 6 CPUs）、RTX 5050 8 GB、CUDA 12.8、`sm_120`。完整報告見 **[`REPORT_cmpt046.md`](REPORT_cmpt046.md)**，原始數據在 [`out-cmpt046/`](out-cmpt046/)。

完整資料共 4,963,328 條 reads（100 bp），k=31。下表是 wall time 的中位數（ms），每個版本暖機 1 次後跑 5 次：

| 版本 | 改了什麼 | wall | 相對 V0 |
|---|---|---|---|
| V0 | 原始 cuda-fast（只加正確性修補與計時） | 1908 | 1.00× |
| S-BULK | 解析後直接寫進連續 buffer，不用 linked list | 1069 | 1.79× |
| S-BULK-AOS | hash table 改成 16-byte AoS slot | 776 | 2.46× |
| P-BULK-4-H-AOS-I | 多執行緒解析 + CUDA 初始化與解析重疊 | 647 | 2.95× |
| **P-PIPE-2-AOS**（最終版） | 分批 pipeline：解析、傳輸、計數重疊 | **569** | **3.35×** |
| kc-c4 `-t 4`（CPU 最快） | lh3/kmer-cnt 多執行緒版 | 3261 | — |

最終版比最快的 CPU 程式快 5.7×。輸入小於約 15–23 萬條 reads 時，CPU 程式反而比較快，原因是 GPU 有約 160 ms 的固定成本。V0 的 1.00× 需要特別說明，見 `REPORT_cmpt046.md` 第 8.1 節：V0 在這一輪的 CUDA 初始化偏高，修正後最終版相對 V0 約 3.17×。

所有版本的結果都和 Python oracle 及 kc-c1 比對過，完整資料的整張 hash table 指紋在兩台機器上完全相同。

## 文件導覽

| 檔案 | 內容 | 用在什麼地方 |
|---|---|---|
| [`REPORT_cmpt046.md`](REPORT_cmpt046.md) | cmpt046 上的完整結果，附開發機的對照 | **期末報告的效能數字** |
| [`EXPERIMENTS_SUMMARY.md`](EXPERIMENTS_SUMMARY.md) | 每個實驗的動機、結果、結論，一張表 | 快速了解做了什麼 |
| [`REPORT_versions.md`](REPORT_versions.md) | 開發機（RTX 4070 SUPER）上的完整實驗過程，包括 Nsight Compute／Systems 分析 | **「為什麼」的證據**：kernel 受 DRAM 隨機交易限制、pipeline 確實有重疊。cmpt046 沒有 profiler |
| [`REPORT.md`](REPORT.md) | 第一階段：原始程式的 baseline 和 race condition 分析 | 背景 |
| [`cluster/README.md`](cluster/README.md) | 怎麼在 cmpt046 上用 Slurm 跑實驗 | 重現 |

開發機和 cmpt046 的結論相同：瓶頸的轉移路徑一樣，AoS 和 pipeline 是最大的兩項改進，而且效果可以相加。兩台機器的絕對數字不同，差異的原因寫在 `REPORT_cmpt046.md`。

## 版本命名

| 名稱 | 意思 |
|---|---|
| V0 | patched `cuda-fast`（`patched/cuda-fast.cu`），讀 `.txt` |
| R-STD-LL | 新的 FASTA parser，但保留 V0 的 linked list（`kc-gpu -s ll`） |
| S-BULK | 單執行緒解析，直接寫進一塊連續 buffer（`kc-gpu`） |
| P-BULK-N | N 個 Pthreads 平行解析（`-t N`） |
| S-BATCH／S-PIPE | 分批執行；S-BATCH 不重疊，S-PIPE 讓解析、傳輸、計數重疊（`-b`） |
| P-PIPE-N | pipeline 加 N 個 parser 執行緒 |
| 後綴 | `-AOS`：AoS hash table（`-L aos`）。`-H`：huge pages。`-I`：CUDA 初始化與解析重疊。`-G`：把各執行緒的結果合成一塊 buffer |

## 目錄

| 路徑 | 內容 |
|---|---|
| `src/kc-gpu.cu` | **所有新版本的實作**：解析、SoA／AoS hash table、kernel、pipeline |
| `patched/`、`patches/` | V0：上游 `cuda-fast.cu` 加上修補（`patches/*.diff`）與計時（`bench.h`） |
| `scripts/versions.py` | 正確性驗證（`verify`）與效能量測（`bench`），定義每個實驗組有哪些版本 |
| `scripts/` 其他 | 資料準備（`make_full.py`、`make_subsets.py`）、記憶體量測、Nsight 結果整理、第一階段的腳本 |
| `tools/` | `dumpsum.c`：整張 hash table 的指紋；`parse_only.c`：只量解析時間 |
| `cluster/` | cmpt046 上的 Slurm 腳本（`suite.sh`）、編譯、環境記錄 |
| `out-cmpt046/` | **cmpt046 的結果**：`console/`（各組中位數表）、`results/*.csv`（每次執行的時間、記憶體）、`env.txt`、`build.log` |
| `logs/`、`results/` | 開發機的原始輸出，包括 `logs/ncu/`、`logs/nsys/` |

不在 git 裡的目錄：`data/`（資料）、`bin/`（編譯產物）、`sources/`（上游程式）。取得方式見下一節。

## 重現

### 1. 準備上游程式與資料

```bash
git clone https://github.com/lh3/kmer-cnt sources/kmer-cnt
git -C sources/kmer-cnt checkout e2574719cfb784915d80eb5828e78dfae4cfdd7b
git clone https://github.com/im-mou/gpu-kmer-counter sources/gpu-kmer-counter
git -C sources/gpu-kmer-counter checkout b1c7d21e8ae9b64cbdf1232f649e494a619ffe99

mkdir -p data
wget -P data https://github.com/lh3/kmer-cnt/releases/download/v0.1/M_abscessus_HiSeq_10M.fa.gz
python3 scripts/make_full.py      # data/full.fa、data/full.txt
python3 scripts/make_subsets.py   # data/sub10240、sub102400、sub1024000
```

### 2a. 在 cmpt046 上（正式結果）

在登入節點的 `kmer-bench/` 目錄裡執行。要用 `sbatch`，不要用 `srun`，細節見 `cluster/README.md`：

```bash
sbatch cluster/suite.sh probe build verify
sbatch cluster/suite.sh base layout workers init pipe
PIPE_B=65536 PIPE_S=2 FINAL_BULK_T=4 FINAL_PIPE_T=2 sbatch cluster/suite.sh ppipe final memory
```

結果寫到 `out-cmpt046/`。

### 2b. 在其他機器上

```bash
nvcc -O3 --ptxas-options=-O3 -arch=sm_XX -o bin/kc-gpu src/kc-gpu.cu
nvcc -O3 --ptxas-options=-O3 -arch=sm_XX -o bin/cuda-fast patched/cuda-fast.cu -lz
gcc -O2 -Wall -o bin/dumpsum tools/dumpsum.c
gcc -g -Wall -O2 -o bin/kc-c1 sources/kmer-cnt/kc-c1.c -lz
gcc -g -Wall -O2 -o bin/kc-c4 sources/kmer-cnt/kc-c4.c sources/kmer-cnt/kthread.c -lz -lpthread
python3 scripts/versions.py verify final
python3 scripts/versions.py bench final full
```

`sm_XX` 換成你的 GPU 架構，例如 `sm_89`、`sm_120`。如果機器的 CPU 數不是 12，`bench` 前先設定 `KC_THREADS`，例如 `KC_THREADS=1,2,4,8`（見 `scripts/versions.py` 開頭）。

也可以用 cluster 的腳本，不經過 Slurm 直接在本機執行：

```bash
ARCH=sm_XX KC_THREADS=1,2,4,8 SETS_VERIFY=final cluster/suite.sh build verify final
```

這會完成上面全部的編譯，產生資料和 kc-c1 參考直方圖，結果寫到 `out-<主機名>/`。

## 上游程式

- `patched/cuda-fast.cu` 和 `src/kc-gpu.cu` 的 GPU 部分，來自 im-mou/gpu-kmer-counter（commit `b1c7d21`）。這個 repo 沒有附授權條款。
- CPU 參考程式 kc-c1～kc-c4 來自 lh3/kmer-cnt（commit `e2574719`，MIT License），只在編譯時從 `sources/` 使用，沒有放進這個 repo。
