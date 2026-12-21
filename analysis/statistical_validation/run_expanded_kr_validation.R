#!/usr/bin/env Rscript
# Pre-host expanded R/lmerTest/pbkrtest Kenward-Roger validation & calibration.
# Status: pre-host computational calibration, NOT host-approved final layout.
# Does not alter PREREG v1.2 or activate the proposed statistical addendum.

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(pbkrtest)
  library(jsonlite)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else "analysis/statistical_validation"
n_sim <- if (length(args) >= 2) as.integer(args[[2]]) else 400L
n_cores <- max(1L, min(8L, detectCores(logical = TRUE) - 1L))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sim_nested <- function(clones_per_cell, n_batches, n_tech, effect, sd_clone, sd_batch, sd_tech) {
  rows <- list()
  idx <- 1L
  clone_counter <- 0L
  batch_counter <- 0L
  cells <- expand.grid(background = c("B0", "B1"), genotype = c("G0", "G1"), stringsAsFactors = FALSE)
  for (ci in seq_len(nrow(cells))) {
    bg <- cells$background[ci]
    gt <- cells$genotype[ci]
    nc <- clones_per_cell[ci]
    mu <- if (gt == "G1") effect else 0.0
    for (c_i in seq_len(nc)) {
      clone_counter <- clone_counter + 1L
      cid <- paste0("C", clone_counter)
      u_clone <- rnorm(1, 0, sd_clone)
      for (b_i in seq_len(n_batches)) {
        batch_counter <- batch_counter + 1L
        bid <- paste0("B", batch_counter)
        u_batch <- rnorm(1, 0, sd_batch)
        for (t_i in seq_len(n_tech)) {
          y <- mu + u_clone + u_batch + rnorm(1, 0, sd_tech)
          rows[[idx]] <- data.frame(background = bg, genotype = gt, clone_id = cid, batch_id = bid, y = y, stringsAsFactors = FALSE)
          idx <- idx + 1L
        }
      }
    }
  }
  d <- do.call(rbind, rows)
  d$background <- factor(d$background, levels = c("B0", "B1"))
  d$genotype <- factor(d$genotype, levels = c("G0", "G1"))
  d$clone_id <- factor(d$clone_id)
  d$batch_id <- factor(d$batch_id)
  d
}

sim_shared_batch <- function(clones_per_cell, n_batches, n_tech, effect, sd_clone, sd_batch, sd_tech) {
  rows <- list()
  idx <- 1L
  clone_counter <- 0L
  # Shared batch per background (2 batches per background shared across genotypes and clones)
  shared_b <- list()
  for (bg in c("B0", "B1")) {
    for (b_i in seq_len(n_batches)) {
      shared_b[[paste0(bg, "_SB", b_i)]] <- rnorm(1, 0, sd_batch)
    }
  }
  cells <- expand.grid(background = c("B0", "B1"), genotype = c("G0", "G1"), stringsAsFactors = FALSE)
  for (ci in seq_len(nrow(cells))) {
    bg <- cells$background[ci]
    gt <- cells$genotype[ci]
    nc <- clones_per_cell[ci]
    mu <- if (gt == "G1") effect else 0.0
    for (c_i in seq_len(nc)) {
      clone_counter <- clone_counter + 1L
      cid <- paste0("C", clone_counter)
      u_clone <- rnorm(1, 0, sd_clone)
      for (b_i in seq_len(n_batches)) {
        bid <- paste0(bg, "_SB", b_i)
        u_batch <- shared_b[[bid]]
        for (t_i in seq_len(n_tech)) {
          y <- mu + u_clone + u_batch + rnorm(1, 0, sd_tech)
          rows[[idx]] <- data.frame(background = bg, genotype = gt, clone_id = cid, batch_id = bid, y = y, stringsAsFactors = FALSE)
          idx <- idx + 1L
        }
      }
    }
  }
  d <- do.call(rbind, rows)
  d$background <- factor(d$background, levels = c("B0", "B1"))
  d$genotype <- factor(d$genotype, levels = c("G0", "G1"))
  d$clone_id <- factor(d$clone_id)
  d$batch_id <- factor(d$batch_id)
  d
}

sim_paired_h3 <- function(clones_per_cell, n_batches, effect, sd_resp_clone, sd_resp_batch) {
  # Paired 3-Hz minus 1-Hz response per differentiation batch (intercepts cancel)
  rows <- list()
  idx <- 1L
  clone_counter <- 0L
  cells <- expand.grid(background = c("B0", "B1"), genotype = c("G0", "G1"), stringsAsFactors = FALSE)
  for (ci in seq_len(nrow(cells))) {
    bg <- cells$background[ci]
    gt <- cells$genotype[ci]
    nc <- clones_per_cell[ci]
    mu <- if (gt == "G1") effect else 0.0
    for (c_i in seq_len(nc)) {
      clone_counter <- clone_counter + 1L
      cid <- paste0("C", clone_counter)
      u_clone <- rnorm(1, 0, sd_resp_clone)
      for (b_i in seq_len(n_batches)) {
        delta_y <- mu + u_clone + rnorm(1, 0, sd_resp_batch)
        rows[[idx]] <- data.frame(background = bg, genotype = gt, clone_id = cid, batch_id = paste0(cid, "_B", b_i), y = delta_y, stringsAsFactors = FALSE)
        idx <- idx + 1L
      }
    }
  }
  d <- do.call(rbind, rows)
  d$background <- factor(d$background, levels = c("B0", "B1"))
  d$genotype <- factor(d$genotype, levels = c("G0", "G1"))
  d$clone_id <- factor(d$clone_id)
  d$batch_id <- factor(d$batch_id)
  d
}

fit_contrast <- function(d, formula_obj) {
  fit <- suppressMessages(suppressWarnings(lmerTest::lmer(formula_obj, data = d, REML = TRUE)))
  fe <- lme4::fixef(fit)
  L <- matrix(c(0, 1, 0, 0.5), nrow = 1)
  colnames(L) <- names(fe)
  est <- as.numeric(L %*% fe)
  vc <- as.matrix(vcov(fit))
  se_norm <- sqrt(as.numeric(L %*% vc %*% t(L)))
  p_norm <- 2 * pnorm(-abs(est / se_norm))
  satt <- suppressMessages(suppressWarnings(lmerTest::contest(fit, L = L, ddf = "Satterthwaite")))
  kr <- suppressMessages(suppressWarnings(lmerTest::contest(fit, L = L, ddf = "Kenward-Roger")))
  list(
    converged = is.null(fit@optinfo$conv$lme4$code),
    singular = lme4::isSingular(fit),
    estimate = est,
    se_normal = se_norm,
    p_normal = p_norm,
    satt_df = as.numeric(satt$DenDF),
    satt_p = as.numeric(satt[["Pr(>F)"]]),
    kr_df = as.numeric(kr$DenDF),
    kr_f = as.numeric(kr[["F value"]]),
    kr_p = as.numeric(kr[["Pr(>F)"]])
  )
}

# --- PART A: 7 boundary & edge-case fixtures ---
set.seed(281202612)
f_nested <- y ~ genotype * background + (1 | clone_id) + (1 | clone_id:batch_id)
f_crossed <- y ~ genotype * background + (1 | clone_id) + (1 | batch_id)
f_paired <- y ~ genotype * background + (1 | clone_id)

d1 <- sim_nested(c(3,3,3,3), 2, 2, 0.20, 0.10, 0.10, 0.05)
d2 <- sim_nested(c(3,3,3,3), 2, 2, 0.20, 0.10, 0.00, 0.05)
d3 <- sim_nested(c(3,3,3,3), 2, 2, 0.20, 0.00, 0.10, 0.05)
d4 <- sim_nested(c(3,3,3,2), 2, 2, 0.20, 0.10, 0.10, 0.05)
d5 <- sim_nested(c(3,3,3,3), 2, 2, 0.20, 0.10, 0.10, 0.05)
d5 <- d5[-c(2, 14, 28, 42), ]
d6 <- sim_shared_batch(c(3,3,3,3), 2, 2, 0.00, 0.10, 0.15, 0.05)
d7 <- sim_paired_h3(c(3,3,3,3), 2, 0.20, 0.10, 0.10)

fixtures <- list(
  list(name = "F1_balanced_baseline", d = d1, form = f_nested, note = "Balanced 3 clones/cell x 2 batches x 2 tech"),
  list(name = "F2_singular_zero_batch_var", d = d2, form = f_nested, note = "Zero batch variance (singular boundary)"),
  list(name = "F3_singular_zero_clone_var", d = d3, form = f_nested, note = "Zero clone variance (singular boundary)"),
  list(name = "F4_unbalanced_clones_3_3_3_2", d = d4, form = f_nested, note = "Unbalanced clone count (11 clones)"),
  list(name = "F5_missing_technical_wells", d = d5, form = f_nested, note = "4 missing technical wells (44/48 rows)"),
  list(name = "F6a_shared_batch_naive_nested", d = d6, form = f_nested, note = "Shared batch fitted with naive nested model"),
  list(name = "F6b_shared_batch_crossed_model", d = d6, form = f_crossed, note = "Same shared-batch data with crossed batch RE"),
  list(name = "F7_paired_H3_within_batch_diff", d = d7, form = f_paired, note = "Paired 3Hz-1Hz difference per batch, 12 clones")
)

fix_rows <- lapply(fixtures, function(fx) {
  res <- fit_contrast(fx$d, fx$form)
  data.frame(
    fixture = fx$name,
    n_rows = nrow(fx$d),
    n_clones = length(unique(fx$d$clone_id)),
    converged = res$converged,
    singular = res$singular,
    estimate = round(res$estimate, 6),
    se_normal = round(res$se_normal, 6),
    p_normal = signif(res$p_normal, 6),
    satt_df = round(res$satt_df, 6),
    satt_p = signif(res$satt_p, 6),
    kr_df = round(res$kr_df, 6),
    kr_f = round(res$kr_f, 6),
    kr_p = signif(res$kr_p, 6),
    note = fx$note,
    stringsAsFactors = FALSE
  )
})
fix_df <- do.call(rbind, fix_rows)
write.csv(fix_df, file.path(out_dir, "expanded_fixtures_results.csv"), row.names = FALSE, quote = TRUE)

# --- PART B: Pre-host Monte Carlo calibration in R (Kenward-Roger) ---
scenarios <- list(
  list(id = "H1_c3_null_sd010", kind = "nested", clones = c(3,3,3,3), effect = 0.0, sd1 = 0.10, sd2 = 0.10, sd3 = 0.05, form = f_nested),
  list(id = "H1_c3_eff020_sd010", kind = "nested", clones = c(3,3,3,3), effect = 0.20, sd1 = 0.10, sd2 = 0.10, sd3 = 0.05, form = f_nested),
  list(id = "H1_c3_eff020_sd020", kind = "nested", clones = c(3,3,3,3), effect = 0.20, sd1 = 0.20, sd2 = 0.20, sd3 = 0.05, form = f_nested),
  list(id = "H1_c4_null_sd010", kind = "nested", clones = c(4,4,4,4), effect = 0.0, sd1 = 0.10, sd2 = 0.10, sd3 = 0.05, form = f_nested),
  list(id = "H1_c4_eff020_sd010", kind = "nested", clones = c(4,4,4,4), effect = 0.20, sd1 = 0.10, sd2 = 0.10, sd3 = 0.05, form = f_nested),
  list(id = "H1_c3_unbalanced_null", kind = "nested", clones = c(3,3,3,2), effect = 0.0, sd1 = 0.10, sd2 = 0.10, sd3 = 0.05, form = f_nested),
  list(id = "H1_c3_shared_batch_naive_null", kind = "shared", clones = c(3,3,3,3), effect = 0.0, sd1 = 0.10, sd2 = 0.10, sd3 = 0.05, form = f_nested),
  list(id = "H3_paired_c3_null_sd010", kind = "paired", clones = c(3,3,3,3), effect = 0.0, sd1 = 0.10, sd2 = 0.10, sd3 = 0.00, form = f_paired),
  list(id = "H3_paired_c3_eff020_sd010", kind = "paired", clones = c(3,3,3,3), effect = 0.20, sd1 = 0.10, sd2 = 0.10, sd3 = 0.00, form = f_paired),
  list(id = "H3_paired_c4_eff020_sd010", kind = "paired", clones = c(4,4,4,4), effect = 0.20, sd1 = 0.10, sd2 = 0.10, sd3 = 0.00, form = f_paired)
)

run_one_scenario <- function(sc, sc_idx) {
  base_seed <- 281202613L + sc_idx * 10000L
  sims <- mclapply(seq_len(n_sim), function(k) {
    set.seed(base_seed + k)
    d <- if (sc$kind == "nested") {
      sim_nested(sc$clones, 2L, 2L, sc$effect, sc$sd1, sc$sd2, sc$sd3)
    } else if (sc$kind == "shared") {
      sim_shared_batch(sc$clones, 2L, 2L, sc$effect, sc$sd1, sc$sd2, sc$sd3)
    } else {
      sim_paired_h3(sc$clones, 2L, sc$effect, sc$sd1, sc$sd2)
    }
    tryCatch(fit_contrast(d, sc$form), error = function(e) NULL)
  }, mc.cores = n_cores)
  ok <- Filter(Negate(is.null), sims)
  n_ok <- length(ok)
  kr_p <- vapply(ok, function(x) x$kr_p, numeric(1))
  satt_p <- vapply(ok, function(x) x$satt_p, numeric(1))
  norm_p <- vapply(ok, function(x) x$p_normal, numeric(1))
  kr_df <- vapply(ok, function(x) x$kr_df, numeric(1))
  sing <- vapply(ok, function(x) x$singular, logical(1))
  k_rej <- sum(kr_p < 0.05, na.rm = TRUE)
  ci <- prop.test(k_rej, n_ok, correct = FALSE)$conf.int
  data.frame(
    scenario = sc$id,
    kind = sc$kind,
    clones_pattern = paste(sc$clones, collapse = "-"),
    effect = sc$effect,
    sd_clone = sc$sd1,
    sd_batch = sc$sd2,
    n_sim = n_sim,
    n_fitted = n_ok,
    singular_rate = round(mean(sing), 4),
    median_kr_df = round(median(kr_df, na.rm = TRUE), 3),
    min_kr_df = round(min(kr_df, na.rm = TRUE), 3),
    max_kr_df = round(max(kr_df, na.rm = TRUE), 3),
    kr_reject_rate = round(k_rej / n_ok, 4),
    kr_ci_low = round(ci[1], 4),
    kr_ci_high = round(ci[2], 4),
    satt_reject_rate = round(mean(satt_p < 0.05, na.rm = TRUE), 4),
    normal_reject_rate = round(mean(norm_p < 0.05, na.rm = TRUE), 4),
    stringsAsFactors = FALSE
  )
}

cal_list <- lapply(seq_along(scenarios), function(i) run_one_scenario(scenarios[[i]], i))
cal_df <- do.call(rbind, cal_list)
write.csv(cal_df, file.path(out_dir, "expanded_kr_calibration.csv"), row.names = FALSE, quote = TRUE)

summary_obj <- list(
  status = "pre_host_computational_calibration_not_host_approved_final_layout",
  r_version = R.version.string,
  lme4_version = as.character(packageVersion("lme4")),
  lmerTest_version = as.character(packageVersion("lmerTest")),
  pbkrtest_version = as.character(packageVersion("pbkrtest")),
  simulations_per_scenario = n_sim,
  fixtures_count = nrow(fix_df),
  scenarios_count = nrow(cal_df),
  fixtures = fix_df,
  calibration = cal_df,
  still_required = c(
    "actual host clone/batch/plate layout",
    "blinded pilot variance estimates",
    "final-layout simulation under host layout",
    "prospective PI and biostatistician written approval before confirmatory unblinding"
  )
)
write_json(summary_obj, file.path(out_dir, "expanded_validation_summary.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE fixtures:", nrow(fix_df), "scenarios:", nrow(cal_df), "\n")
