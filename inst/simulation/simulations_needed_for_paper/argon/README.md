# Running the linear simulations on Argon

| File | Purpose |
|---|---|
| `install_sulnet.sh` | Installs the sulnet tarball (0.5.2, commit 4a46968) into the private library `~/sulnet/paper_sims/Rlib`. The user library, with its own sulnet, is left untouched. glmnet 5.2, uniLasso 2.11 and Matrix come from the user library. |
| `runjob_linear.txt` | The SGE job. It loads `stack/2022.2` and `r/4.2.2_gcc-9.5.0`, sets one BLAS thread, and runs `common/linear/run_linear.R` with `ncores = $NSLOTS`. Arguments: studies, stale-claim hours, and hours after which no new task is claimed. |
| `submit_linear.sh` | Submits 5 UI jobs and N all.q jobs (`-ckpt user -r y`), each with 64 slots. |
| `runjob_summary.txt` | The summary job: runs `common/linear/summarize_linear.R` on `$NSLOTS` cores after the replicate jobs finish. |

## Steps

1. **Build the package.** Locally, from the package root: `R CMD build .`. Copy the tarball to `~/sulnet/paper_sims/src/` on Argon.
2. **Install it.** `bash -l simulations_needed_for_paper/argon/install_sulnet.sh <tarball>`. The script prints the versions and library paths it finds.
3. **Upload this folder** as `~/sulnet/paper_sims/simulations_needed_for_paper/`, including `common/linear/data/`.
4. **Submit.** From `~/sulnet/paper_sims`, after `export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8`:

   ```sh
   bash simulations_needed_for_paper/argon/submit_linear.sh 40 1,2,3,4,5 64
   ```

   Each job writes its log to `~/sulnet/paper_sims/logs/`. The log ends with `finished in … min: N tasks run here, M not ok`, followed by the replicates that failed.

   A replicate that stops with an error is still saved, with `status = "error"` and the message, so it is not retried. Delete its file to run it again.
5. **Summarize.** On Argon, as a job:

   ```sh
   qsub -N papersum -q all.q -ckpt user -r y -pe smp 32 \
     simulations_needed_for_paper/argon/runjob_summary.txt 1,2,3,4,5
   ```

   Or locally after copying `results/` back: `Rscript common/linear/summarize_linear.R studies=1,2,3,4,5`. Locally the files are read one at a time, because forking is unavailable on Windows.

## How the jobs share the work

- Every job builds the same task list: study × setting × replicate.
- A job claims a replicate by creating `<reps>/<setting>/<file>.lock/`. `mkdir` is atomic, so only one job succeeds.
- The job then writes the result to a temporary file and renames it. A partly written file is never taken for a result.
- Workers choose replicates from one directory listing per setting, not one file check per replicate, which keeps the load on the shared file system low.

**Stopping and restarting.**

- Any job can be stopped at any time.
- When an evicted all.q job is rescheduled, it removes the claims it held in its previous run.
- Claims of jobs that died are removed after the stale-claim time (default 8 h).
- Finished replicates are never redone.

**Queues.**

- The UI queue allows 5 running jobs per user and does not evict.
- all.q uses idle nodes of other groups and can evict at any time.
- UI-HM and UI-MPI were not used; they are meant for high-memory and MPI jobs.
- GPU queues were not used.

## The production run (December 2026)

- **Jobs.** 5 UI jobs and 56 all.q jobs of 64 slots each, 3,904 slots in total. They ran 26,400 replicates:

  | Study | Replicates |
  |---|---:|
  | 1 | 2,400 |
  | 2 | 20,400 |
  | 3 | 1,000 |
  | 4 | 2,000 |
  | 5 | 600 |

- **Software.** R 4.2.2, sulnet 0.5.2 (4a46968), glmnet 5.2, uniLasso 2.11.
- **Speed.** A replicate runs single-threaded. Argon's hyperthreaded slots were about 3.6 times slower per replicate than a desktop PC.
