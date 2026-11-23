#!/bin/sh
## Submit the production run. Run from ~/sulnet/true_data on an Argon login
## node:  sh argon/submit_real_data.sh [n_ui] [n_allq] [hold_ids]
##   n_ui      UI shards (default 4; UI allows 5 running jobs per user)
##   n_allq    all.q shards (default 10), submitted with -ckpt user -r y so an
##             evicted shard is rescheduled under the same JOB_ID
##   hold_ids  comma-separated ids of already running jobs (for example the
##             pilot) that the repair pass must also wait for
## Plus one UI-HM shard (80 slots). Every shard works through the whole task
## list; claims make each task run once. A repair pass on UI, held until all
## shards have left the queue, reruns whatever is still missing with
## stale_hours = 0 (it takes over claims left by jobs that died without being
## rescheduled). The finalizer, held on the repair pass, assembles the
## results and draws the boxplots only if every task result exists.
set -eu
n_ui=${1:-4}
n_allq=${2:-10}
hold=${3:-}
cd /old_Users/zchen190/sulnet/true_data
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8
mkdir -p results/reps stdout stderr

submit_job() {
  output=$("$@")
  printf '%s\n' "$output" >&2
  id=$(printf '%s\n' "$output" | sed -n 's/^Your job \([0-9][0-9]*\).*/\1/p')
  test -n "$id" || { printf 'could not parse the job id\n' >&2; exit 1; }
  printf '%s\n' "$id"
}
job_ids=$hold
add_id() { if test -z "$job_ids"; then job_ids=$1; else job_ids="$job_ids,$1"; fi; }

i=1
while test "$i" -le "$n_ui"; do
  add_id "$(submit_job qsub -N "rd_ui$i" argon/runjob_real_data.txt)"
  i=$((i + 1))
done
add_id "$(submit_job qsub -N rd_hm -q UI-HM -pe smp 80 argon/runjob_real_data.txt)"
i=1
while test "$i" -le "$n_allq"; do
  add_id "$(submit_job qsub -N "rd_all$i" -q all.q -ckpt user -r y \
    argon/runjob_real_data.txt)"
  i=$((i + 1))
done

repair=$(submit_job qsub -N rd_repair -hold_jid "$job_ids" \
  argon/runjob_real_data.txt gaussian,binomial 1:100 results/reps 0)
submit_job qsub -hold_jid "$repair" argon/finalize_real_data.txt >/dev/null
qstat -u zchen190
