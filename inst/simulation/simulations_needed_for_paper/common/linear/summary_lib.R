## Helpers of the summaries of the linear paper simulations (sourced by
## summarize_linear.R; the study-specific parts are in <study>/linear/summarize.R).
##
## Conventions
##   * A "selection" is one column of a fit's coefficient matrix, id
##     "<fit>.<rule>" (rules min, 1se, tau0, tau0_1se, tauInf; see paper_lib.R).
##   * Monte Carlo SE = sd / sqrt(n) over the replicates with a finite value.
##     It is the uncertainty of the simulation mean. The within-replicate CV
##     standard errors (cvsd) are a different quantity and are summarized only
##     as their mean.
##   * Paired differences use the replicates that both selections completed
##     (n is reported).

INFO_COLS <- c("method", "rule", "pen1", "pen2", "i1", "n1", "i2", "n2", "cvm", "cvsd",
  "tau_sat", "frac", "tau_cat", "n_twist")
## metrics summarized for every selection (those present)
VALUE_COLS <- c("rpe", "rpe_test", "sse", "rel_sse", "intercept_sq", "support", "tp", "fp",
  "correct", "omitted", "reversed", "exact_signed", "sign_acc", "conflict_correct",
  "viol", "ok_true", "bad_follow", "bad_true", "bad_omitted", "nopr_true", "fp_pr",
  "fp_follow", "fp_in_G", "fp_out_G", "fav_correct", "fav_omitted", "fav_reversed",
  "over_correct", "over_omitted", "over_reversed", "n_twist", "frac", "zeta_first",
  "zeta_last", "tau_inf", "tau_zero", "cvm", "cvsd")
## metrics of the paired comparisons
PAIRED_COLS <- c("rpe", "rpe_test", "sse", "rel_sse", "support", "fp", "correct", "omitted",
  "reversed", "exact_signed", "conflict_correct", "bad_true", "bad_follow", "bad_omitted",
  "fp_in_G", "fp_out_G", "fav_correct", "over_correct")

mc_se <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) > 1L) stats::sd(v) / sqrt(length(v)) else NA_real_
}
fmean <- function(v) {
  v <- v[is.finite(v)]
  if (length(v)) mean(v) else NA_real_
}

## ------------------------------------------------------------ reading
## Replicate files of a study: named list setting -> files
list_reps <- function(reps_dir, prefer_refined = TRUE) {
  if (!dir.exists(reps_dir)) return(list())
  sets <- list.dirs(reps_dir, full.names = FALSE, recursive = FALSE)
  out <- lapply(sets, function(s) {
    raw <- sort(list.files(file.path(reps_dir, s), pattern = "_r[0-9]{4}\\.rds$", full.names = TRUE))
    if (prefer_refined && length(raw)) {
      alt <- file.path(dirname(reps_dir), "refined", s, basename(raw))
      take <- file.exists(alt)
      if (any(take)) {
        ok <- vapply(alt[take], function(path) readRDS(path)$numerics$source, "")
        if (!all(ok == tools::md5sum(raw[take]))) stop("Stale numerical refit in ", s)
        raw[take] <- alt[take]
      }
    }
    raw
  })
  names(out) <- sets
  out[lengths(out) > 0L]
}
## Apply fun(result) to every replicate file (in parallel on Unix)
map_files <- function(files, fun, ncores = 1L) {
  f1 <- function(f) {
    r <- readRDS(f)
    if (is.null(r)) stop("Empty replicate file ", f)
    fun(r)
  }
  if (ncores > 1L && .Platform$OS.type == "unix") {
    res <- parallel::mclapply(files, f1, mc.cores = ncores, mc.preschedule = TRUE)
    if (any(vapply(res, inherits, TRUE, "try-error"))) stop("A parallel reader failed")
    res
  } else {
    lapply(files, f1)
  }
}
## rbind of data frames whose columns may differ (missing columns become NA)
bind <- function(x) {
  x <- x[!vapply(x, is.null, TRUE)]
  if (!length(x)) return(NULL)
  cols <- unique(unlist(lapply(x, names)))
  x <- lapply(x, function(d) {
    for (m in setdiff(cols, names(d))) d[[m]] <- rep(NA, nrow(d))
    d[cols]
  })
  out <- do.call(rbind, x)
  rownames(out) <- NULL
  out
}

## ------------------------------------------------------------ selections
## One row per selection of a part (list(metrics, info)); fit_id maps the
## metrics row names to the info ids (they differ only in Study 4B)
sel_rows <- function(part, setting, rep, fit_id = identity) {
  if (is.null(part) || is.null(part$metrics) || !NROW(part$metrics)) return(NULL)
  m <- part$metrics
  id <- rownames(m)
  fid <- fit_id(id)
  inf <- part$info
  j <- match(fid, inf$id)
  df <- data.frame(setting = setting, rep = rep, id = id, fit_id = fid,
    as.data.frame(m, row.names = NULL), inf[j, INFO_COLS, drop = FALSE],
    stringsAsFactors = FALSE, check.names = FALSE)
  rownames(df) <- NULL
  df$zeta_first <- as.numeric(df$i1 == 1L)
  df$zeta_last <- as.numeric(df$i1 == df$n1)
  df$tau_inf <- ifelse(is.na(df$i2), NA_real_, as.numeric(is.infinite(df$pen2)))
  df$tau_zero <- ifelse(is.na(df$i2), NA_real_, as.numeric(df$pen2 == 0))
  df
}

## Errors and warnings of a recorder (named character vector / named list)
fail_rows <- function(errors, warnings, setting, rep, part) {
  e <- if (length(errors)) {
    data.frame(setting = setting, rep = rep, part = part, fit = names(errors),
      type = "error", message = substr(unname(errors), 1L, 300L), stringsAsFactors = FALSE)
  }
  w <- if (length(warnings)) {
    bind(lapply(names(warnings), function(nm) {
      data.frame(setting = setting, rep = rep, part = part, fit = nm, type = "warning",
        message = substr(warnings[[nm]], 1L, 300L), stringsAsFactors = FALSE)
    }))
  }
  bind(list(e, w))
}

## ------------------------------------------------------------ summaries
## Long table: by-columns, metric, mean, se (Monte Carlo), n
group_stats <- function(df, by, vals = VALUE_COLS) {
  vals <- intersect(vals, names(df))
  vals <- vals[vapply(df[vals], function(v) is.numeric(v) || is.logical(v), TRUE)]
  key <- do.call(paste, c(df[by], sep = "\r"))
  idx <- split(seq_len(nrow(df)), factor(key, levels = unique(key)))
  bind(lapply(idx, function(i) {
    st <- vapply(vals, function(v) {
      x <- as.numeric(df[[v]][i])
      x <- x[is.finite(x)]
      c(if (length(x)) mean(x) else NA_real_,
        if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_, length(x))
    }, numeric(3))
    keep <- st[3, ] > 0
    if (!any(keep)) return(NULL)
    data.frame(df[i[1], by, drop = FALSE], metric = vals[keep], mean = st[1, keep],
      se = st[2, keep], n = st[3, keep], row.names = NULL, stringsAsFactors = FALSE)
  }))
}

## Paired differences a - b within each setting on the common replicates.
## pairs: data frame with columns id, ref (selection ids), optional label.
## Pairs (id, ref) for paired_stats(). pair_df() gives no rows for an empty id
## vector; make_pairs() binds them and drops duplicates, self-pairs and pairs
## whose selections do not occur in ids (always a data frame, possibly empty).
pair_df <- function(id, ref) {
  if (!length(id) || !length(ref)) return(NULL)
  data.frame(id = id, ref = ref, stringsAsFactors = FALSE)
}
make_pairs <- function(parts, ids) {
  p <- bind(parts)
  if (is.null(p)) return(data.frame(id = character(0), ref = character(0),
    stringsAsFactors = FALSE))
  p <- unique(p)
  p <- p[p$id %in% ids & p$ref %in% ids & p$id != p$ref, , drop = FALSE]
  rownames(p) <- NULL
  p
}

paired_stats <- function(df, pairs, vals = PAIRED_COLS, by = "setting") {
  # Matched penalty endpoints and lasso references for each available guide.
  ids <- unique(df$id)
  guides <- sub("[.]tau0$", "", grep("[.]tau0$", ids, value = TRUE))
  pairs <- make_pairs(list(pairs,
    pair_df(paste0(guides, ".min"), paste0(guides, ".tau0")),
    pair_df(paste0(guides, ".min"), paste0(guides, ".tauInf")),
    pair_df(paste0(guides, ".1se"), paste0(guides, ".tau0_1se")),
    pair_df(grep("[.]min$", ids, value = TRUE), "lasso.min"),
    pair_df(grep("[.]1se$", ids, value = TRUE), "lasso.1se")), ids)
  vals <- intersect(vals, names(df))
  bys <- split(df, df[[by]])
  bind(lapply(names(bys), function(s) {
    d <- bys[[s]]
    ids <- split(d, d$id)
    bind(lapply(seq_len(nrow(pairs)), function(k) {
      a <- ids[[pairs$id[k]]]
      b <- ids[[pairs$ref[k]]]
      if (is.null(a) || is.null(b)) return(NULL)
      stopifnot(!anyDuplicated(a$rep), !anyDuplicated(b$rep))
      j <- match(a$rep, b$rep)
      x <- as.matrix(a[vals])
      y <- as.matrix(b[j, vals, drop = FALSE])
      dlt <- x - y
      ok <- is.finite(dlt)
      n <- colSums(ok)
      x[!ok] <- y[!ok] <- dlt[!ok] <- NA_real_
      if (!any(n > 0)) return(NULL)
      z <- data.frame(setting = s, id = pairs$id[k], ref = pairs$ref[k], metric = vals,
        mean_a = colMeans(x, na.rm = TRUE), mean_b = colMeans(y, na.rm = TRUE),
        diff = colMeans(dlt, na.rm = TRUE), se = apply(dlt, 2, mc_se), n = n,
        row.names = NULL, stringsAsFactors = FALSE)
      z[n > 0, ]
    }))
  }))
}

## Shares of the tau-penalty categories and grid-boundary selections of the
## suni2D selections (rows with a tau category)
tau_stats <- function(df, by = c("setting", "id")) {
  d <- df[!is.na(df$tau_cat), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  key <- do.call(paste, c(d[by], sep = "\r"))
  idx <- split(seq_len(nrow(d)), factor(key, levels = unique(key)))
  bind(lapply(idx, function(i) {
    tc <- factor(d$tau_cat[i], levels = c("compatible", "zero", "interior", "saturated"))
    tab <- as.numeric(table(tc)) / length(i)
    data.frame(d[i[1], by, drop = FALSE], n = length(i),
      compatible = tab[1], zero = tab[2], interior = tab[3], saturated = tab[4],
      ## among selections with tau_sat > 0 (not already sign-compatible)
      zero_given_conflict = if (sum(tc != "compatible")) mean(tc[tc != "compatible"] == "zero") else NA,
      mean_frac = fmean(d$frac[i]), mean_n_twist = fmean(d$n_twist[i]),
      tau_inf_col = fmean(d$tau_inf[i]), tau_zero_col = fmean(d$tau_zero[i]),
      zeta_last = fmean(d$zeta_last[i]), zeta_first = fmean(d$zeta_first[i]),
      row.names = NULL, stringsAsFactors = FALSE)
  }))
}

## Grid-boundary shares of every selection (all methods with an index)
edge_stats <- function(df, by = c("setting", "id")) {
  d <- df[!is.na(df$i1), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  key <- do.call(paste, c(d[by], sep = "\r"))
  idx <- split(seq_len(nrow(d)), factor(key, levels = unique(key)))
  bind(lapply(idx, function(i) {
    data.frame(d[i[1], by, drop = FALSE], n = length(i),
      first_penalty = fmean(d$zeta_first[i]), last_penalty = fmean(d$zeta_last[i]),
      tau_inf_col = fmean(d$tau_inf[i]), tau_zero_col = fmean(d$tau_zero[i]),
      row.names = NULL, stringsAsFactors = FALSE)
  }))
}

fail_stats <- function(fails) {
  if (is.null(fails) || !nrow(fails)) {
    return(data.frame(setting = character(0), part = character(0), fit = character(0),
      type = character(0), message = character(0), reps = integer(0)))
  }
  key <- paste(fails$setting, fails$part, fails$fit, fails$type, fails$message, sep = "\r")
  idx <- split(seq_len(nrow(fails)), factor(key, levels = unique(key)))
  out <- bind(lapply(idx, function(i) {
    data.frame(fails[i[1], c("setting", "part", "fit", "type", "message")],
      reps = length(unique(fails$rep[i])), row.names = NULL, stringsAsFactors = FALSE)
  }))
  out[order(out$setting, out$part, out$type, -out$reps), ]
}

## ------------------------------------------------------------ output
write_gz <- function(df, file) {
  con <- gzfile(file, "w")
  on.exit(close(con))
  utils::write.csv(df, con, row.names = FALSE)
  invisible(file)
}
write_csv <- function(df, file) {
  utils::write.csv(df, file, row.names = FALSE)
  invisible(file)
}
f2 <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, digits = d, format = "f"))
mean_se <- function(m, s, d = 3) {
  ifelse(is.na(m), "", ifelse(is.na(s), f2(m, d), paste0(f2(m, d), " (", f2(s, d), ")")))
}
fmax <- function(v) {
  v <- v[is.finite(v)]
  if (length(v)) max(v) else NA_real_
}
md_table <- function(df, align = NULL) {
  if (is.null(df) || !nrow(df)) return("(no rows)\n")
  if (is.null(align)) align <- c("---", rep("---:", ncol(df) - 1L))
  hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("|", paste(align, collapse = "|"), "|")
  body <- apply(df, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  paste(c(hdr, sep, body, ""), collapse = "\n")
}
## mean (SE) of one metric, rows = selections, columns = settings
wide_table <- function(summ, metric, ids, settings, labels = ids, set_labels = settings,
                       d = 3) {
  s <- summ[summ$metric == metric, ]
  cells <- vapply(settings, function(st) {
    vapply(ids, function(id) {
      z <- s[s$setting == st & s$id == id, ]
      if (!nrow(z)) "" else mean_se(z$mean, z$se, d)
    }, "")
  }, character(length(ids)))
  cells <- matrix(cells, nrow = length(ids))
  out <- data.frame(selection = labels, cells, stringsAsFactors = FALSE, check.names = FALSE)
  names(out) <- c("selection", set_labels)
  out
}

## ------------------------------------------------------------ common steps
## Selections, failures and timings of every replicate of the settings of a
## study. part_fun(res) returns a named list of parts (each list(metrics,
## info, errors, warnings)); row_fun(rows, res, part) may add columns to the
## selection rows; extra_fun(res, setting) may return a data frame of other
## per-replicate quantities (collected as $extra).
collect <- function(files_by_setting, part_fun, ncores = 1L, fit_id = identity,
                    row_fun = NULL, extra_fun = NULL) {
  sel <- list()
  fails <- list()
  times <- list()
  extra <- list()
  for (s in names(files_by_setting)) {
    rs <- map_files(files_by_setting[[s]], function(r) {
      parts <- part_fun(r)
      rows <- bind(lapply(names(parts), function(pn) {
        df <- sel_rows(parts[[pn]], s, r$rep, fit_id)
        if (is.null(df)) return(NULL)
        df$part <- pn
        if (!is.null(row_fun)) df <- row_fun(df, r, pn)
        df
      }))
      fl <- bind(c(lapply(names(parts), function(pn) {
        fail_rows(parts[[pn]]$errors, parts[[pn]]$warnings, s, r$rep, pn)
      }), list(if (identical(r$status, "error")) {
        data.frame(setting = s, rep = r$rep, part = "task", fit = "task", type = "error",
          message = substr(r$error, 1L, 300L), stringsAsFactors = FALSE)
      })))
      tm <- data.frame(setting = s, rep = r$rep, seconds_total = r$seconds_total,
        node = if (is.null(r$node)) NA_character_ else r$node,
        status = if (is.null(r$status)) NA_character_ else r$status,
        stringsAsFactors = FALSE)
      ex <- if (!is.null(extra_fun)) extra_fun(r, s)
      list(rows = rows, fails = fl, time = tm, extra = ex)
    }, ncores)
    rs <- rs[!vapply(rs, is.null, TRUE)]
    sel[[s]] <- bind(lapply(rs, `[[`, "rows"))
    fails[[s]] <- bind(lapply(rs, `[[`, "fails"))
    times[[s]] <- bind(lapply(rs, `[[`, "time"))
    extra[[s]] <- bind(lapply(rs, `[[`, "extra"))
    message(sprintf("  %-50s %4d replicates", s, length(rs)))
  }
  list(sel = bind(sel), fails = bind(fails), times = bind(times), extra = bind(extra))
}

time_stats <- function(times) {
  if (is.null(times)) return(NULL)
  bind(lapply(split(times, times$setting), function(t) {
    data.frame(setting = t$setting[1], reps = nrow(t), ok = sum(t$status == "ok", na.rm = TRUE),
      task_errors = sum(t$status == "error", na.rm = TRUE),
      mean_seconds = mean(t$seconds_total), max_seconds = max(t$seconds_total),
      stringsAsFactors = FALSE)
  }))
}

## Standard outputs of a set of selections
write_standard <- function(out_dir, col, pairs = NULL, prefix = "") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f <- function(x) file.path(out_dir, paste0(prefix, x))
  sel <- col$sel
  write_gz(sel, f("replicates.csv.gz"))
  summ <- group_stats(sel, c("setting", "id"))
  write_csv(summ, f("summary.csv"))
  if (!is.null(pairs)) write_csv(paired_stats(sel, pairs), f("paired.csv"))
  tau <- tau_stats(sel)
  if (!is.null(tau)) write_csv(tau, f("tau_categories.csv"))
  write_csv(edge_stats(sel), f("grid_edges.csv"))
  write_csv(fail_stats(col$fails), f("failures.csv"))
  write_csv(time_stats(col$times), f("replicates_per_setting.csv"))
  invisible(summ)
}
