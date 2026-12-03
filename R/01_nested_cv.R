# Repeated, grouped, stratified nested cross-validation.
# Outer loop: 10 repeats x 5 folds (performance estimation).
# Inner loop: cv.glmnet folds / random-forest out-of-bag error (tuning only).
# Run from the repository root:  Rscript R/01_nested_cv.R

source("R/00_functions.R")
suppressPackageStartupMessages(library(parallel))

raw <- load_cervical()
d   <- prepare_cervical(raw)
fs  <- feature_sets(d)

n_repeats <- 10
k_outer   <- 5
cores     <- if (.Platform$OS.type == "windows") 1 else max(1, min(n_repeats, detectCores() - 1))

# model x feature-set combinations to evaluate
specs <- rbind(
  data.frame(model = "Elastic-net logistic", set = names(fs), smote = FALSE),
  data.frame(model = "Random forest",        set = names(fs), smote = FALSE),
  data.frame(model = "Elastic-net logistic + SMOTE",
             set = names(fs)[c(1, 3)], smote = TRUE)
)

run_repeat <- function(r) {
  set.seed(1000 + r)
  fold <- grouped_strat_folds(d$Biopsy, d$group_id, k = k_outer, seed = 1000 + r)
  preds <- list(); coefs <- list(); imps <- list()
  for (s in seq_len(nrow(specs))) {
    vars <- fs[[specs$set[s]]]
    p <- rep(NA_real_, nrow(d))
    for (f in seq_len(k_outer)) {
      tr <- d[fold != f, ]; te <- d[fold == f, ]
      if (grepl("Random forest", specs$model[s])) {
        out <- fit_predict_ranger(tr, te, vars)
        imps[[length(imps) + 1]] <- data.frame(
          repeat_id = r, fold = f, set = specs$set[s],
          variable = names(out$importance), importance = unname(out$importance))
      } else {
        out <- fit_predict_glmnet(tr, te, vars, smote = specs$smote[s])
        if (!specs$smote[s]) coefs[[length(coefs) + 1]] <- data.frame(
          repeat_id = r, fold = f, set = specs$set[s],
          variable = names(out$coefs), coef = unname(out$coefs))
      }
      p[fold == f] <- out$p
    }
    preds[[s]] <- data.frame(repeat_id = r, row = seq_len(nrow(d)), fold = fold,
                             model = specs$model[s], set = specs$set[s],
                             y = d$Biopsy, p = p)
  }
  list(preds = bind_rows(preds), coefs = bind_rows(coefs), imps = bind_rows(imps))
}

t0  <- Sys.time()
res <- mclapply(seq_len(n_repeats), run_repeat, mc.cores = cores)
errs <- sapply(res, inherits, "try-error")
if (any(errs)) stop("Repeat(s) failed: ", paste(which(errs), collapse = ", "),
                    "\n", res[[which(errs)[1]]])
cat("Nested CV finished in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

preds <- bind_rows(lapply(res, `[[`, "preds"))
coefs <- bind_rows(lapply(res, `[[`, "coefs"))
imps  <- bind_rows(lapply(res, `[[`, "imps"))

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(preds = preds, coefs = coefs, imps = imps, data = d,
             settings = list(n_repeats = n_repeats, k_outer = k_outer)),
        "output/nested_cv_results.rds")

# Performance: metrics computed on each repeat's full set of out-of-fold
# predictions, then summarised across repeats (mean and min-max range).
per_repeat <- preds |>
  group_by(model, set, repeat_id) |>
  group_modify(~ as.data.frame(t(all_metrics(.x$y, .x$p)))) |>
  ungroup()
write.csv(per_repeat, "output/tables/metrics_per_repeat.csv", row.names = FALSE)

# with 10 repeats, report the full range (min, max) across repeats
summary_tab <- per_repeat |>
  tidyr::pivot_longer(roc_auc:mean_pred, names_to = "metric") |>
  group_by(model, set, metric) |>
  summarise(mean = mean(value), lo = min(value), hi = max(value), .groups = "drop")
write.csv(summary_tab, "output/tables/metrics_summary.csv", row.names = FALSE)

wide <- summary_tab |>
  mutate(txt = sprintf("%.3f [%.3f, %.3f]", mean, lo, hi)) |>
  select(model, set, metric, txt) |>
  tidyr::pivot_wider(names_from = metric, values_from = txt) |>
  select(model, set, roc_auc, pr_auc, scaled_brier, cal_slope, cal_intercept, mean_pred) |>
  arrange(set, model)
write.csv(wide, "output/tables/metrics_table.csv", row.names = FALSE)
print(as.data.frame(wide), right = FALSE)

# Sensitivity, specificity, PPV, NPV at fixed risk thresholds (mean over repeats)
thr_tab <- preds |>
  group_by(model, set, repeat_id) |>
  group_modify(~ bind_rows(lapply(c(0.05, 0.10, 0.20), function(t)
    as.data.frame(t(threshold_metrics(.x$y, .x$p, t)))))) |>
  group_by(model, set, threshold) |>
  summarise(across(referred:npv, ~ mean(.x, na.rm = TRUE)), .groups = "drop")
write.csv(thr_tab, "output/tables/threshold_metrics.csv", row.names = FALSE)
cat("\nObserved prevalence:", round(mean(d$Biopsy), 4), "\n")
