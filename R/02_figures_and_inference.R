# Figures, bootstrap comparisons and interpretation tables.
# Requires output/nested_cv_results.rds from R/01_nested_cv.R

source("R/00_functions.R")
suppressPackageStartupMessages({
  library(ggplot2); library(tidyr); library(patchwork)
})

res   <- readRDS("output/nested_cv_results.rds")
preds <- res$preds; d <- res$data
prev  <- mean(d$Biopsy)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

pal <- c("#257de0", "#f47230", "#00b894", "#f2a600")  # validated categorical order
theme_set(theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = .3),
        legend.position = "top", plot.title.position = "plot",
        plot.title = element_text(face = "bold")))
save_fig <- function(p, file, w = 8, h = 5)
  ggsave(file.path("output/figures", file), p, width = w, height = h, dpi = 200, bg = "white")

# Average each patient's out-of-fold probability over the 10 repeats
avg <- preds |>
  group_by(model, set, row) |>
  summarise(y = first(y), p = mean(p), .groups = "drop")

# ---------------------------------------------------------------------------
# Figure 0: why the screening tests dominate (data, no model)
# ---------------------------------------------------------------------------
tests <- d |>
  select(Biopsy, all_of(screening_tests)) |>
  pivot_longer(-Biopsy, names_to = "test") |>
  group_by(test) |>
  summarise(Sensitivity = sum(value == 1 & Biopsy == 1) / sum(Biopsy == 1),
            Specificity = sum(value == 0 & Biopsy == 0) / sum(Biopsy == 0),
            .groups = "drop")
write.csv(tests, "output/tables/screening_test_accuracy.csv", row.names = FALSE)

miss_tab <- d |>
  mutate(STD_block = ifelse(miss_std == 1, "STD questions unanswered", "STD questions answered")) |>
  group_by(STD_block) |>
  summarise(n = n(), positives = sum(Biopsy), rate = mean(Biopsy), .groups = "drop")
write.csv(miss_tab, "output/tables/missingness_vs_outcome.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# Figure 1: discrimination by feature set and model
# ---------------------------------------------------------------------------
summ <- read.csv("output/tables/metrics_summary.csv") |>
  filter(metric %in% c("roc_auc", "pr_auc")) |>
  mutate(metric = factor(metric, c("roc_auc", "pr_auc"),
                         c("ROC AUC (chance = 0.5)", "PR AUC (chance = prevalence 0.064)")),
         set = factor(set, rev(sort(unique(set)))))
refs <- data.frame(metric = factor(levels(summ$metric), levels(summ$metric)), ref = c(.5, prev))
p1 <- ggplot(summ, aes(mean, set, colour = model, shape = model)) +
  geom_vline(data = refs, aes(xintercept = ref), linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .6,
                 position = position_dodge(.6)) +
  geom_point(size = 2.6, position = position_dodge(.6)) +
  facet_wrap(~metric, scales = "free_x") +
  scale_colour_manual(values = pal[1:3]) + scale_shape_manual(values = c(16, 17, 15)) +
  labs(x = "Mean over 10 repeats of 5-fold nested CV (bars: min to max across repeats)",
       y = NULL, colour = NULL, shape = NULL,
       title = "Questionnaire risk factors barely beat chance; the screening tests carry the signal")
save_fig(p1, "fig1_discrimination.png", 10, 4.6)

# ---------------------------------------------------------------------------
# Figure 2: calibration. Fixed probability bins, pooling the out-of-fold
# predictions of all 10 repeats. Fixed bins (rather than deciles or a smoother)
# because model C/D predictions are bimodal: deciles split tied values and a
# smoother interpolates across empty regions.
# ---------------------------------------------------------------------------
cal_sel <- preds |>
  filter((set == "A: questionnaire risk factors" & grepl("Elastic", model)) |
         (set == "C: B + screening test results" & model != "Random forest")) |>
  mutate(label = paste0(sub(":.*", "", set), " | ", model))
breaks <- c(0, .025, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1)
cal_bins <- cal_sel |>
  mutate(bin = cut(p, breaks, include.lowest = TRUE)) |>
  group_by(label, bin) |>
  summarise(pred = mean(p), obs = mean(y), n = n(), .groups = "drop") |>
  filter(n >= 20) |>   # pooled over 10 repeats: >= 2 patients per repeat
  mutate(lo = qbeta(.025, obs * n + .5, (1 - obs) * n + .5),
         hi = qbeta(.975, obs * n + .5, (1 - obs) * n + .5))
p2 <- ggplot(cal_bins, aes(pred, obs, colour = label, shape = label)) +
  geom_abline(linetype = 2, colour = "grey55") +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = .4, alpha = .6) +
  geom_line(linewidth = .7) + geom_point(aes(size = n)) +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(16, 17, 15, 18)) +
  scale_size_area(max_size = 5, guide = "none") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
  labs(x = "Mean predicted probability (fixed bins; point size = number of predictions)",
       y = "Observed biopsy-positive rate (Jeffreys 95% interval)",
       colour = NULL, shape = NULL,
       title = "SMOTE pushes predicted risks far above observed rates",
       subtitle = "Points on the dashed line are well calibrated")
save_fig(p2, "fig2_calibration.png", 6.5, 7.2)

# ---------------------------------------------------------------------------
# Figure 3: decision curve analysis
# ---------------------------------------------------------------------------
thr <- seq(0.01, 0.50, by = 0.01)
# net benefit computed within each repeat, then averaged over repeats
dca_sets <- preds |>
  filter(grepl("^Elastic-net logistic$", model),
         set %in% c("A: questionnaire risk factors", "C: B + screening test results",
                    "D: screening test results only"))
dca <- dca_sets |>
  group_by(set, repeat_id) |>
  group_modify(~ data.frame(threshold = thr, nb = net_benefit(.x$y, .x$p, thr))) |>
  group_by(set, threshold) |>
  summarise(nb = mean(nb), .groups = "drop") |>
  mutate(strategy = paste("Model", sub(":.*", "", set))) |>
  select(strategy, threshold, nb)
dca <- bind_rows(dca,
  data.frame(strategy = "Biopsy everyone", threshold = thr,
             nb = prev - (1 - prev) * thr / (1 - thr)))
p3 <- ggplot(dca, aes(threshold, nb, colour = strategy, linetype = strategy)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = .4) +
  geom_line(linewidth = .8) +
  scale_colour_manual(values = c("grey45", pal[1:3])) +
  scale_linetype_manual(values = c(2, 1, 1, 1)) +
  coord_cartesian(ylim = c(-0.02, prev + 0.005)) +
  labs(x = "Risk threshold for referring to biopsy", y = "Net benefit",
       colour = NULL, linetype = NULL,
       title = "Screening tests alone (D) give the same net benefit as the full model (C)",
       subtitle = "Elastic-net logistic; net benefit of out-of-fold predictions, averaged over 10 CV repeats")
save_fig(p3, "fig3_decision_curve.png", 8, 5)

# ---------------------------------------------------------------------------
# Patient-level bootstrap of metric differences. On each bootstrap sample the
# metric is computed within every CV repeat and averaged over repeats, so the
# point estimate matches the per-repeat table. (Averaging probabilities across
# repeats first would break ties arbitrarily and distort AUC for models with
# few distinct predictions, such as set D.) The interval reflects sampling
# variability of the patients, not refitting variability.
# ---------------------------------------------------------------------------
get_p <- function(m, s) {
  x <- preds[preds$model == m & preds$set == s, ]
  pm <- tapply(x$p, list(x$row, x$repeat_id), identity)
  list(y = d$Biopsy, P = matrix(as.numeric(pm), nrow(pm)))
}
comparisons <- list(
  c("Elastic-net logistic", "C: B + screening test results",
    "Elastic-net logistic", "D: screening test results only"),
  c("Random forest", "C: B + screening test results",
    "Random forest", "D: screening test results only"),
  c("Random forest", "B: A + Dx variables",
    "Elastic-net logistic", "A: questionnaire risk factors"),
  c("Elastic-net logistic", "A: questionnaire risk factors",
    "Elastic-net logistic + SMOTE", "A: questionnaire risk factors")
)
set.seed(2026)
B <- 2000
boot_rows <- replicate(B, {
  i1 <- sample(which(d$Biopsy == 1), replace = TRUE)
  i0 <- sample(which(d$Biopsy == 0), replace = TRUE)
  c(i1, i0)
}, simplify = FALSE)
boot_tab <- bind_rows(lapply(comparisons, function(cmp) {
  a <- get_p(cmp[1], cmp[2]); b <- get_p(cmp[3], cmp[4]); y <- a$y
  rmean <- function(f, P, i) mean(apply(P[i, , drop = FALSE], 2, function(p) f(y[i], p)))
  brier <- function(y, p) mean((p - y)^2)
  stat <- function(i) c(
    d_roc   = rmean(auc_roc, a$P, i) - rmean(auc_roc, b$P, i),
    d_pr    = rmean(average_precision, a$P, i) - rmean(average_precision, b$P, i),
    d_brier = rmean(brier, a$P, i) - rmean(brier, b$P, i))
  est <- stat(seq_along(y))
  bs  <- t(sapply(boot_rows, stat))
  data.frame(comparison = paste0(cmp[1], " [", sub(":.*", "", cmp[2]), "] minus ",
                                 cmp[3], " [", sub(":.*", "", cmp[4]), "]"),
             metric = names(est), estimate = est,
             lo = apply(bs, 2, quantile, .025), hi = apply(bs, 2, quantile, .975))
}))
write.csv(boot_tab, "output/tables/bootstrap_differences.csv", row.names = FALSE)
print(boot_tab, digits = 3, row.names = FALSE)

# ---------------------------------------------------------------------------
# Figure 4: what the questionnaire model uses (selection stability)
# ---------------------------------------------------------------------------
n_outer_folds <- res$settings$n_repeats * res$settings$k_outer
stab <- res$coefs |>
  filter(set == "A: questionnaire risk factors", variable != "(Intercept)") |>
  group_by(variable) |>
  # denominator is all 50 outer folds: a variable dropped for zero variance
  # in a training fold (e.g. its only carrier is in the test fold) counts as
  # not selected
  summarise(selected = sum(coef != 0) / n_outer_folds,
            median_coef = median(coef),
            mean_coef_when_selected = mean(coef[coef != 0]), .groups = "drop") |>
  arrange(desc(selected))
write.csv(stab, "output/tables/questionnaire_selection_stability.csv", row.names = FALSE)
# how many patients stand behind each binary variable?
support <- function(v) {
  x <- d[[v]]
  if (all(na.omit(x) %in% c(0, 1)))
    sprintf("%d with value 1, %d of them positive", sum(x == 1, na.rm = TRUE),
            sum(x == 1 & d$Biopsy == 1, na.rm = TRUE))
  else "continuous"
}
stab$support <- sapply(stab$variable, support)
top <- stab |> slice_head(n = 12) |>
  mutate(variable = factor(variable, rev(variable)),
         direction = ifelse(mean_coef_when_selected > 0, "Raises predicted risk", "Lowers predicted risk"))
p4 <- ggplot(top, aes(selected, variable, fill = direction)) +
  geom_col(width = .6) +
  geom_text(aes(x = 1.02, label = support), hjust = 0, size = 3, colour = "grey30") +
  scale_fill_manual(values = pal[c(1, 2)]) +
  scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, .25),
                     limits = c(0, 1.75), expand = c(0, 0)) +
  labs(x = "Share of the 50 outer folds in which the elastic net kept the variable",
       y = NULL, fill = "Mean coefficient when kept",
       title = "The questionnaire model's most stable signals rest on a handful of patients",
       subtitle = "Genital herpes: 1 patient. Unanswered contraception block: 108 patients, 0 positives")
save_fig(p4, "fig4_selection_stability.png", 8, 5)

rf_imp <- res$imps |>
  group_by(set, variable) |>
  summarise(mean_importance = mean(importance), .groups = "drop") |>
  arrange(set, desc(mean_importance))
write.csv(rf_imp, "output/tables/random_forest_importance.csv", row.names = FALSE)
cat("\nScreening test accuracy:\n"); print(tests)
cat("\nMissingness vs outcome:\n"); print(miss_tab)
cat("\nTop questionnaire variables:\n"); print(head(stab, 8))
