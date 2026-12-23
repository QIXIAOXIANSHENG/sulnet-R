# Shared code of the binomial simulations (reserved)

This folder is reserved for the binomial versions of Studies 1–5. Each study has a matching `studyN_*/binomial/` folder next to its `linear/` folder.

The linear code can serve as a template:

- **Runner.** `common/linear/run_linear.R` is family-neutral except for the folder name `linear`, which appears in three places:
  - each study's `STUDY_DIR`;
  - the results path;
  - `PAPER_COMMON_DIR`.

  A copy saved as `common/binomial/run_binomial.R`, with `linear` replaced by `binomial` in those places, reads `studyN_*/binomial/tasks.R` and writes to `studyN_*/binomial/results/`. The lock-directory claiming, seeding and resumption work unchanged.
- **Designs.** `common/linear/designs.R` already contains `simulate_binomial()`, a copy of `binomial_simulation_setup.R`, which generated linear_tuned Models 7–10.
- **Methods and metrics.** `paper_lib.R` is Gaussian: the CV loss is MSE, RPE uses σ², and every fit relies on the default Gaussian family. A binomial version needs:
  - deviance or AUC as CV loss;
  - `family = "binomial"` in every fit;
  - a binomial risk, such as excess test deviance, in place of RPE.
- **Argon.** Copy `argon/runjob_linear.txt` and `submit_linear.sh` and point them at the binomial runner.
