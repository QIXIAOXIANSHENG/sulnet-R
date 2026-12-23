#!/bin/bash
## Submit the production jobs of the linear paper simulations on Argon.
## Run from /old_Users/zchen190/sulnet/paper_sims (where this folder was
## unpacked as simulations_needed_for_paper/):
##   bash simulations_needed_for_paper/argon/submit_linear.sh [n_allq] [studies] [slots]
## n_allq   number of all.q jobs (default 40)
## studies  studies to run (default 1,2,3,4,5)
## slots    slots (hyperthreads) per job (default 64)
## The jobs share one task list (common/linear/run_linear.R): each replicate is
## claimed through a lock directory, so the jobs never duplicate work, and a
## job that starts after everything is claimed exits at once. all.q is a
## subordinate queue: an evicted job is rescheduled (-ckpt user -r y) and
## releases its own earlier claims when it restarts. The UI queue allows five
## running jobs per user and is not evicted. UI-HM (high memory) and UI-MPI
## (MPI) are left to the jobs they are meant for.
set -eu
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
cd /old_Users/zchen190/sulnet/paper_sims
mkdir -p logs
JOB=simulations_needed_for_paper/argon/runjob_linear.txt
N_ALLQ=${1:-40}
STUDIES=${2:-1,2,3,4,5}
SLOTS=${3:-64}
for i in $(seq 1 5); do
  qsub -N paperUI -q UI -pe smp "$SLOTS" "$JOB" "$STUDIES" 8 Inf
done
for i in $(seq 1 "$N_ALLQ"); do
  qsub -N paperAQ -q all.q -ckpt user -r y -pe smp "$SLOTS" "$JOB" "$STUDIES" 8 Inf
done
qstat -u "$USER" | tail -n +3 | awk '{print $3, $5}' | sort | uniq -c
