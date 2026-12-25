#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
# 使い方: qsub -q all.q@NODE -pe def_slot 8 run_worker.sh QUEUE RESULTS [同時実行数] [版の名前]
#   版の名前 (既定 fep2): プログラムは ~/primer_tm/sim/<名前>、作業場所は各ノードの $W/<名前>
W=/data/$(id -un)/work/primer_tm     # 各ノードの作業用フォルダー
export CUDA_MPS_PIPE_DIRECTORY=$W/mps_pipe CUDA_MPS_LOG_DIRECTORY=$W/mps_log
mkdir -p "$CUDA_MPS_PIPE_DIRECTORY" "$CUDA_MPS_LOG_DIRECTORY"
# GPU を複数プロセスで共有する (自分のプロセスだけに効く)
nvidia-cuda-mps-control -d 2>/dev/null
export OMP_NUM_THREADS=1 OPENMM_CPU_THREADS=1
V=${4:-fep2}
exec $W/envs/md/bin/python ~/primer_tm/sim/$V/worker.py "$1" "$2" $W/$V --procs "${3:-3}"
