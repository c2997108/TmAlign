#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -q all.q
# 使い方: qsub -pe def_slot 8 -l hostname=... run_ox.sh WINDOWS HOURS 系1 系2 ...
# 同時に動かす系の数 = スロット数 / WINDOWS。結果は ~/primer_tm/sim/ox_results/<系>/result.json
# 系の名前の前に + を付けると、同じノードにある前の計算の続きを計算する (例: +OL_1x2)
# @ を付けると、前の計算の結果に重みを合わせ直して、本計算をやり直す (例: @OL_110)
K=$1; hours=$2; shift 2
W=/data/$(id -un)/work/primer_tm     # 各ノードの作業用フォルダー
PY=$W/envs/md/bin/python
H=$HOME/primer_tm/sim
OX=${OX:-$H/oxdna}
export OMP_NUM_THREADS=1 PY W H K hours OX
mkdir -p $W/ox $H/ox_results
one() {
  s=${1#[+@]}; d=$W/ox/${s:?系の名前がありません}
  if [ "$s" = "$1" ]; then
    rm -rf $d $H/ox_results/$s; mkdir -p $d
    nice -n 10 $PY $OX/melt.py run $H/ox_specs/$s.json $d --windows $K --hours $hours > $d/driver.log 2>&1
  else
    c=extend; [ "${1:0:1}" = "@" ] && c=reweight
    nice -n 10 $PY $OX/melt.py $c $d --hours $hours >> $d/driver.log 2>&1
  fi
  mkdir -p $H/ox_results/$s
  cp $d/driver.log $d/spec.json $d/weights.json $d/result.json $H/ox_results/$s/ 2>/dev/null
}
export -f one
printf "%s\n" "$@" | xargs -P $((NSLOTS / K)) -I{} bash -c 'one {}'
