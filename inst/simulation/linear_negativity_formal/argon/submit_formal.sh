#!/bin/sh
## Submit the formal 100-replicate sweep (27 settings, 2,700 tasks).
## Run from the study root on an Argon login node.
##
## Heavy settings (n * p >= 6e5) run 10 workers per job with more memory per
## worker; the remaining settings run 20 workers per job.  Every job claims
## tasks through lock directories, so jobs never duplicate work, and all.q
## jobs are restartable after eviction.  A UI repair job runs after every
## shard has left the queue and finishes anything left behind (stale_hours = 0
## is safe then because no predecessor job can still own a lock).
set -eu

STUDY_ROOT=/old_Users/zchen190/sulnet/linear_negativity_formal
N_HEAVY=${N_HEAVY:-20}
N_LIGHT=${N_LIGHT:-25}
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8
cd "$STUDY_ROOT"
mkdir -p results/formal/reps stdout stderr

submit_job() {
  output=$("$@")
  printf '%s\n' "$output" >&2
  submitted_id=$(printf '%s\n' "$output" |
    sed -n 's/^Your job \([0-9][0-9]*\).*/\1/p')
  if test -z "$submitted_id"; then
    printf 'Could not parse the submitted job ID.\n' >&2
    exit 1
  fi
  printf '%s\n' "$submitted_id"
}

job_ids=
append_job_id() {
  if test -z "$job_ids"; then job_ids=$1; else job_ids="$job_ids,$1"; fi
}

i=1
while test "$i" -le "$N_HEAVY"; do
  id=$(submit_job qsub -N "nf_h$i" -q all.q -ckpt user -r y -pe smp 10 \
    -l mf=60G argon/runjob_negativity.txt \
    formal heavy 1:100 results/formal 6 TRUE)
  append_job_id "$id"
  i=$((i + 1))
done

i=1
while test "$i" -le "$N_LIGHT"; do
  id=$(submit_job qsub -N "nf_l$i" -q all.q -ckpt user -r y -pe smp 20 \
    -l mf=48G argon/runjob_negativity.txt \
    formal light 1:100 results/formal 6 TRUE)
  append_job_id "$id"
  i=$((i + 1))
done

submit_job qsub -N nf_repair -hold_jid "$job_ids" -q UI -pe smp 20 \
  -l mf=60G argon/runjob_negativity.txt \
  formal all 1:100 results/formal 0 TRUE >/dev/null

qstat -u zchen190
