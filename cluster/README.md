# 在 cmpt046 上重跑實驗

目標機器：cmpt046（i5-10500、Slurm `-c 6`、RTX 5050 8 GB、CUDA 12.8、`sm_120`）。
所有結果寫到 `out-<主機名>/`，不會覆蓋開發機器（RTX 4070 SUPER）的 `logs/`、`results/`。

## 1. 搬過去

```bash
# 開發機器上
cluster/pack.sh                      # 產生 ../kmer-bench-cluster.tar.gz（約 200 MB）
scp ../kmer-bench-cluster.tar.gz <叢集登入節點>:
# 叢集上
mkdir kmer-bench && tar xzf kmer-bench-cluster.tar.gz -C kmer-bench && cd kmer-bench
```

## 2. 設定（`cluster/env.sh`，可用環境變數覆蓋）

| 變數 | 預設 | 說明 |
|---|---|---|
| `NVCC` | PATH 上的 `nvcc` | 指到 CUDA 12.8 |
| `ARCH` | `sm_120` | |
| `KC_THREADS` | `1,2,3,6` | 執行緒數 sweep；最大值取代原本的 12 |
| `KC_DATA` | `data/` | 如果 `data/` 在 NFS 上，改成節點本機磁碟 |
| `KC_OUT` | `out-<主機名>/` | 所有輸出 |
| `PIPE_B`, `PIPE_S` | 65536, 2 | pipeline 的 batch reads 數與 streams 數（ppipe、final、nsys 用） |
| `FINAL_BULK_T`, `FINAL_PIPE_T` | 4, 2 | final 裡不分批最佳版的 workers 數、pipeline 版的 parser 數 |

## 3. 執行順序

`cluster/suite.sh STAGE ...` 依序執行各 stage，全部在同一次資源配置裡完成。
在 `kmer-bench/` 目錄裡用 `sbatch cluster/suite.sh ...` 送出，輸出寫到 `kmer-bench-<jobid>.log`。
開頭的 `#SBATCH` 已設定為 `-p class_nodes -w cmpt046 -c 6 --gres=gpu:1`，用測試 job 確認過可以執行。
不要用 `srun`：從登入節點執行時會出現 `Communication connection failure`。也不要在登入節點上直接跑。
用 `squeue -u $USER` 看 job 狀態，`PD` 代表排隊中，`R` 代表執行中。

1. `probe build verify`：記錄環境（`env.txt`）、編譯、正確性驗證。先看 `env.txt`：
   - 6 個 CPU 是 6 個實體核心，還是 3 核 × 2 超執行緒
   - THP 是否為 `madvise` 或 `always`（不是的話，`-H` 沒有作用）
   - PCIe 的 `Host Max` gen 與 `Current` width
   - ncu 能否讀取計數器（最後一段有沒有 `dram__sectors_read.sum` 的數字）
   - GPU 上有沒有別人的程式
   - `build.log` 裡 `ref ...: same histogram as dev machine` 應該全部出現
2. `base layout workers init pipe`：看 `pipe` 的結果，選出最快的 batch 大小與 streams 數。
3. `PIPE_B=… PIPE_S=… cluster/suite.sh ppipe`：看 parser 數的影響。在新機器上，解析可能比 GPU 慢，這是最可能改變結論的實驗。
4. `PIPE_B=… PIPE_S=… FINAL_BULK_T=… FINAL_PIPE_T=… cluster/suite.sh final memory nsys ncu`：最終比較、記憶體、overlap、kernel 指標。
5. 把整個 `out-cmpt046/` 帶回來。各 stage 的完整輸出在 `out-cmpt046/console/`。

在開發機器上量到的 stage 時間（cmpt046 上預期較長）：build 25 s、verify（只有 final set）106 s、layout 10 s、nsys 13 s、ncu 17 s。
其他 stage 沒有在這個腳本下計時。新機器的 GPU 和 CPU 都比較慢，時間會更長。

註：`sources/` 解壓後是唯讀的（刻意保持上游程式不被修改）。要刪除整個目錄時，先執行 `chmod -R u+w kmer-bench`。
