#!/bin/sh
## Submit the grid comparison on all.q (restartable; tasks claimed by lock
## directories, so jobs never duplicate work).  Run from an Argon login node.
set -eu
ROOT=/old_Users/zchen190/sulnet/zt_grid_compare
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8
cd "$ROOT"
mkdir -p results/reps stdout stderr

i=1
while test "$i" -le "${N_LIGHT:-6}"; do
  qsub -N "gc_l$i" -q all.q -ckpt user -r y -pe smp 20 -l mf=32G \
    argon/runjob_gc.txt conflict_p300,conflict_p300_snr1e5,control_snr10 \
    1:40 results 24
  i=$((i + 1))
done
i=1
while test "$i" -le "${N_HEAVY:-2}"; do
  qsub -N "gc_h$i" -q all.q -ckpt user -r y -pe smp 15 -l mf=48G \
    argon/runjob_gc.txt conflict_p1000 1:30 results 24
  i=$((i + 1))
done
qstat -u zchen190
