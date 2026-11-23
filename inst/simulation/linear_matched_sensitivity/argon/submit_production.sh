#!/bin/sh
## Submit the 500-replicate production run after a successful pilot.
## Run from the study root on an Argon login node.
set -eu

STUDY_ROOT=/old_Users/zchen190/sulnet/linear_matched_sensitivity
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8
cd "$STUDY_ROOT"
mkdir -p results/main/reps stdout stderr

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

append_job_id() {
  if test -z "$job_ids"; then
    job_ids=$1
  else
    job_ids="$job_ids,$1"
  fi
}

## Replicate 1 was already validated in the all-setting pilot.  Copy it without
## replacing any file that might already have been produced in results/main.
if test -d results/pilot/reps; then
  cp -n results/pilot/reps/*_b001.rds results/main/reps/
fi

job_ids=
job=1
for reps in 1:50 51:100 101:150 151:200 201:250
do
  submitted=$(submit_job qsub -N "match_u0${job}" \
    argon/runjob_matched_sensitivity.txt \
    all "$reps" results/main snr,n,p,factorial 2)
  append_job_id "$submitted"
  job=$((job + 1))
done

job=1
for reps in 251:300 301:350 351:400 401:450 451:500
do
  submitted=$(submit_job qsub -N "match_a0${job}" -q all.q -ckpt user -r y \
    argon/runjob_matched_sensitivity.txt \
    all "$reps" results/main snr,n,p,factorial 2)
  append_job_id "$submitted"
  job=$((job + 1))
done

## A true process exit is different from an all.q eviction and is not always
## requeued by SGE.  Once every shard leaves the queue, sweep the full task
## grid on UI.  Existing atomic result files make this a no-op in the normal
## case; stale_hours = 0 safely takes over locks left by exited jobs because
## all predecessor jobs have already ended.
repair_id=$(submit_job qsub -N match_repair -hold_jid "$job_ids" \
  argon/runjob_matched_sensitivity.txt \
  all 1:500 results/main snr,n,p,factorial 0)

## Summaries are built only after repair, and the finalizer independently
## refuses to proceed unless exactly 120,000 result files are present.
submit_job qsub -hold_jid "$repair_id" argon/finalize_production.txt >/dev/null

qstat -u zchen190

