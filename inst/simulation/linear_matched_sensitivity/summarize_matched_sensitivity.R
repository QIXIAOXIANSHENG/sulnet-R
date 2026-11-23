## Summarize setting-replicate files from matched_sensitivity_simulation.R.
## Usage: Rscript summarize_matched_sensitivity.R [rep_dir] [out_dir]

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
} else {
  normalizePath(".")
}
source(file.path(script_dir, "matched_sensitivity_lib.R"))
rep_dir <- if (length(args) && nzchar(args[1L])) {
  args[1L]
} else {
  file.path(script_dir, "results", "main", "reps")
}
out_dir <- if (length(args) >= 2L && nzchar(args[2L])) {
  args[2L]
} else {
  dirname(rep_dir)
}
expected_reps <- if (length(args) >= 3L && nzchar(args[3L])) {
  as.integer(args[3L])
} else {
  500L
}
setting_dir <- file.path(out_dir, "settings")
dir.create(setting_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(
  rep_dir, pattern = "_b[0-9]+[.]rds$", full.names = TRUE
)
if (!length(files)) stop("no replicate files found in ", rep_dir)
ids <- sub("_b[0-9]+[.]rds$", "", basename(files))
groups <- split(files, ids)
memberships <- matched_setting_table()
unique_settings <- memberships[!duplicated(memberships$id), ]

mean_se_n <- function(x) {
  ok <- !is.na(x)
  n <- sum(ok)
  c(
    mean = if (n) mean(x[ok]) else NA_real_,
    se = if (n > 1L) sd(x[ok]) / sqrt(n) else NA_real_,
    n = n
  )
}

summary_parts <- list()
tau_parts <- list()
tau_profile_parts <- list()
first_parts <- list()
paired_parts <- list()
audit_parts <- list()
version_parts <- list()

pairs <- list(
  suni_minus_uni = c("suni2D", "uniLasso"),
  suni_minus_uni_loo = c("suni2D", "uniLasso_loo"),
  suni_minus_lasso = c("suni2D", "lasso"),
  suni_minus_adalasso_uni = c("suni2D", "adalasso_uni"),
  suni_minus_adalasso_lasso = c("suni2D", "adalasso_lasso")
)

for (id in names(groups)) {
  meta <- unique_settings[match(id, unique_settings$id), ]
  if (is.na(meta$id)) {
    warning("ignoring unknown setting id ", id)
    next
  }
  z <- lapply(groups[[id]], function(f) {
    tryCatch(readRDS(f), error = function(e) {
      warning("cannot read ", f, ": ", conditionMessage(e))
      NULL
    })
  })
  z <- Filter(Negate(is.null), z)
  if (!length(z)) next
  reps <- vapply(z, `[[`, 0L, "b")
  keep <- !duplicated(reps)
  z <- z[keep]
  reps <- reps[keep]
  ord <- order(reps)
  z <- z[ord]
  reps <- reps[ord]

  raw <- array(
    NA_real_,
    dim = c(length(z), length(matched_method_names),
      length(matched_criteria_names)),
    dimnames = list(reps, matched_method_names, matched_criteria_names)
  )
  method_seconds <- matrix(
    NA_real_, length(z), length(matched_method_names),
    dimnames = list(reps, matched_method_names)
  )
  elapsed <- numeric(length(z))
  for (i in seq_along(z)) {
    raw[i, , ] <- z[[i]]$criteria[matched_method_names, matched_criteria_names]
    method_seconds[i, ] <- z[[i]]$method_seconds[matched_method_names]
    elapsed[i] <- z[[i]]$seconds
  }
  avg <- apply(raw, c(2L, 3L), function(x) mean(x, na.rm = TRUE))
  se <- apply(raw, c(2L, 3L), function(x) mean_se_n(x)["se"])
  n_ok <- apply(raw, c(2L, 3L), function(x) sum(!is.na(x)))
  avg[is.nan(avg)] <- NA_real_

  setting_summary <- do.call(rbind, lapply(matched_method_names, function(m) {
    data.frame(
      method = m,
      criterion = matched_criteria_names,
      mean = avg[m, matched_criteria_names],
      se = se[m, matched_criteria_names],
      n_reps = n_ok[m, matched_criteria_names],
      stringsAsFactors = FALSE
    )
  }))
  timing <- do.call(rbind, lapply(matched_method_names, function(m) {
    q <- mean_se_n(method_seconds[, m])
    data.frame(
      method = m, criterion = "seconds", mean = q["mean"], se = q["se"],
      n_reps = q["n"], stringsAsFactors = FALSE
    )
  }))
  setting_summary <- rbind(setting_summary, timing)
  for (nm in c(
    "scenario", "label", "covariance", "pattern", "n", "p", "snr", "id"
  )) {
    setting_summary[[nm]] <- meta[[nm]]
  }
  summary_parts[[id]] <- setting_summary

  diag_names <- names(z[[1L]]$suni$diagnostics)
  diag_mat <- do.call(rbind, lapply(z, function(x) {
    x$suni$diagnostics[diag_names]
  }))
  tau_row <- as.data.frame(as.list(meta[c(
    "scenario", "label", "covariance", "pattern", "n", "p", "snr", "id"
  )]), stringsAsFactors = FALSE)
  for (nm in diag_names) {
    q <- mean_se_n(diag_mat[, nm])
    tau_row[[paste0(nm, "_mean")]] <- q["mean"]
    tau_row[[paste0(nm, "_se")]] <- q["se"]
    tau_row[[paste0(nm, "_n")]] <- q["n"]
  }
  tau_parts[[id]] <- tau_row

  profile_names <- names(z[[1L]]$suni$tau_profile)
  profile_mat <- do.call(rbind, lapply(z, function(x) {
    x$suni$tau_profile[profile_names]
  }))
  tau_profile_parts[[id]] <- do.call(rbind, lapply(seq_along(profile_names), function(j) {
    q <- mean_se_n(profile_mat[, j])
    data.frame(
      scenario = meta$scenario, label = meta$label,
      covariance = meta$covariance, pattern = meta$pattern,
      n = meta$n, p = meta$p, snr = meta$snr, id = meta$id,
      tau_rank = j,
      tau_strength = if (length(profile_names) > 1L) {
        (length(profile_names) - j) / (length(profile_names) - 1L)
      } else {
        0
      },
      cv_excess_mean = q["mean"], cv_excess_se = q["se"],
      n_reps = q["n"], stringsAsFactors = FALSE
    )
  }))

  first_names <- names(z[[1L]]$first_lasso)
  first_mat <- do.call(rbind, lapply(z, function(x) {
    x$first_lasso[first_names]
  }))
  first_parts[[id]] <- do.call(rbind, lapply(first_names, function(nm) {
    q <- mean_se_n(first_mat[, nm])
    data.frame(
      scenario = meta$scenario, label = meta$label,
      covariance = meta$covariance, pattern = meta$pattern,
      n = meta$n, p = meta$p, snr = meta$snr, id = meta$id,
      diagnostic = nm, mean = q["mean"], se = q["se"], n_reps = q["n"],
      stringsAsFactors = FALSE
    )
  }))

  paired_parts[[id]] <- do.call(rbind, lapply(names(pairs), function(pair_name) {
    pair <- pairs[[pair_name]]
    do.call(rbind, lapply(c(
      "rpe", "rr", "sse", "rel_sse", "tpr", "fp", "fdp",
      "active_sign", "neg", "conflict_recovery"
    ), function(criterion) {
      difference <- raw[, pair[1L], criterion] - raw[, pair[2L], criterion]
      q <- mean_se_n(difference)
      data.frame(
        scenario = meta$scenario, label = meta$label,
        covariance = meta$covariance, pattern = meta$pattern,
        n = meta$n, p = meta$p, snr = meta$snr, id = meta$id,
        comparison = pair_name, first = pair[1L], second = pair[2L],
        criterion = criterion, mean_difference = q["mean"],
        paired_se = q["se"], n_reps = q["n"],
        first_better = if (criterion %in% c(
          "rpe", "rr", "sse", "rel_sse", "fp", "fdp"
        )) {
          mean(difference < 0, na.rm = TRUE)
        } else {
          mean(difference > 0, na.rm = TRUE)
        },
        stringsAsFactors = FALSE
      )
    }))
  }))

  errors <- do.call(rbind, lapply(z, function(x) !is.na(x$errors)))
  warnings_per_rep <- vapply(z, function(x) length(x$warnings), 0L)
  audit_parts[[id]] <- data.frame(
    scenario = meta$scenario, id = id, n_reps = length(z),
    min_rep = min(reps), max_rep = max(reps),
    warning_reps = sum(warnings_per_rep > 0L),
    warning_count = sum(warnings_per_rep),
    failed_method_fits = sum(errors),
    mean_task_seconds = mean(elapsed),
    se_task_seconds = if (length(elapsed) > 1L) sd(elapsed) / sqrt(length(elapsed)) else NA,
    stringsAsFactors = FALSE
  )
  version_parts[[id]] <- unique(do.call(rbind, lapply(z, function(x) {
    as.data.frame(as.list(x$versions), stringsAsFactors = FALSE)
  })))
  version_parts[[id]]$id <- id

  saveRDS(list(
    setting = meta,
    reps = reps,
    raw = raw,
    method_seconds = method_seconds,
    elapsed = elapsed,
    mean = avg,
    se = se,
    n = n_ok,
    suni_diagnostics = diag_mat,
    tau_profile = profile_mat,
    first_lasso = first_mat
  ), file.path(setting_dir, paste0("res_", id, ".rds")))
  message(id, ": ", length(z), " replicates")
}

summary_unique <- do.call(rbind, summary_parts)
summary_membership <- merge(
  memberships, summary_unique,
  by = c("scenario", "label", "covariance", "pattern", "n", "p", "snr", "id"),
  all = FALSE, sort = FALSE
)
tau_unique <- do.call(rbind, tau_parts)
tau_membership <- merge(
  memberships, tau_unique,
  by = c("scenario", "label", "covariance", "pattern", "n", "p", "snr", "id"),
  all = FALSE, sort = FALSE
)
tau_profile_unique <- do.call(rbind, tau_profile_parts)
first_unique <- do.call(rbind, first_parts)
paired_unique <- do.call(rbind, paired_parts)
audit_done <- do.call(rbind, audit_parts)
audit <- merge(
  unique_settings[c("scenario", "id")], audit_done,
  by = c("scenario", "id"), all.x = TRUE, sort = FALSE
)
audit$n_reps[is.na(audit$n_reps)] <- 0L
audit$expected_reps <- expected_reps
audit$missing_reps <- pmax(expected_reps - audit$n_reps, 0L)
versions <- unique(do.call(rbind, version_parts))

write.csv(summary_membership, file.path(out_dir, "matched_summary.csv"),
  row.names = FALSE)
write.csv(tau_membership, file.path(out_dir, "tau_summary.csv"),
  row.names = FALSE)
write.csv(tau_profile_unique, file.path(out_dir, "tau_profile_summary.csv"),
  row.names = FALSE)
write.csv(first_unique, file.path(out_dir, "first_lasso_summary.csv"),
  row.names = FALSE)
write.csv(paired_unique, file.path(out_dir, "paired_summary.csv"),
  row.names = FALSE)
write.csv(audit, file.path(out_dir, "run_audit.csv"), row.names = FALSE)
write.csv(versions, file.path(out_dir, "versions.csv"), row.names = FALSE)
saveRDS(list(
  summary = summary_membership,
  tau = tau_membership,
  tau_profile = tau_profile_unique,
  first_lasso = first_unique,
  paired = paired_unique,
  audit = audit,
  versions = versions
), file.path(out_dir, "matched_summary.rds"))
message("wrote summaries to ", normalizePath(out_dir))

