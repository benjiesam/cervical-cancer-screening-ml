# Helper functions: data preparation, fold construction, model fitting, metrics.
# Everything that touches the outcome is fitted inside the training part of a fold.

suppressPackageStartupMessages({
  library(dplyr)
  library(recipes)
  library(glmnet)
  library(ranger)
})

# ---------------------------------------------------------------------------
# Data preparation (deterministic, row-wise: no information crosses rows)
# ---------------------------------------------------------------------------
load_cervical <- function(path = "data/kag_risk_factors_cervical_cancer.csv") {
  raw <- read.csv(path, na.strings = "?", check.names = FALSE)
  names(raw) <- names(raw) |>
    gsub("[^A-Za-z0-9]+", "_", x = _) |>
    gsub("_+$", "", x = _)
  raw
}

prepare_cervical <- function(raw) {
  d <- raw |>
    # explicit indicators for the four questionnaire blocks that go missing together
    mutate(
      miss_std       = as.integer(is.na(STDs)),
      miss_hormonal  = as.integer(is.na(Hormonal_Contraceptives)),
      miss_iud       = as.integer(is.na(IUD)),
      miss_pregnancy = as.integer(is.na(Num_of_pregnancies)),
      miss_partners  = as.integer(is.na(Number_of_sexual_partners))
    ) |>
    # 92% missing; recorded only for people with an STD diagnosis
    select(-STDs_Time_since_first_diagnosis, -STDs_Time_since_last_diagnosis) |>
    # constant in this sample (no positive cases at all)
    select(-STDs_cervical_condylomatosis, -STDs_AIDS)
  d$group_id <- as.integer(factor(apply(raw, 1, paste, collapse = "|")))
  d
}

screening_tests <- c("Hinselmann", "Schiller", "Citology")
dx_history     <- c("Dx_Cancer", "Dx_CIN", "Dx_HPV", "Dx")

feature_sets <- function(d) {
  all_x <- setdiff(names(d), c("Biopsy", "group_id"))
  risk  <- setdiff(all_x, c(screening_tests, dx_history))
  list(
    `A: questionnaire risk factors`      = risk,
    `B: A + Dx variables`          = c(risk, dx_history),
    `C: B + screening test results`      = c(risk, dx_history, screening_tests),
    `D: screening test results only`     = screening_tests
  )
}

# ---------------------------------------------------------------------------
# Stratified, grouped K-fold: identical rows always land in the same fold
# ---------------------------------------------------------------------------
grouped_strat_folds <- function(y, group, k = 5, seed = 1) {
  set.seed(seed)
  g <- data.frame(group = group, y = y) |>
    group_by(group) |>
    summarise(pos = max(y), .groups = "drop")
  g$fold <- NA_integer_
  for (lev in c(0, 1)) {
    idx <- sample(which(g$pos == lev))
    g$fold[idx] <- rep_len(sample(k), length(idx))
  }
  g$fold[match(group, g$group)]
}

# ---------------------------------------------------------------------------
# Preprocessing recipe, estimated on the training fold only
# ---------------------------------------------------------------------------
make_recipe <- function(train, vars, normalize = TRUE) {
  rec <- recipe(Biopsy ~ ., data = train[, c(vars, "Biopsy")]) |>
    step_impute_median(all_numeric_predictors()) |>
    step_zv(all_predictors())
  if (normalize) rec <- rec |> step_normalize(all_numeric_predictors())
  prep(rec, training = train)
}

# stratified fold ids for the inner (tuning) loop
strat_foldid <- function(y, k) {
  f <- integer(length(y))
  for (lev in unique(y)) {
    idx <- which(y == lev)
    f[idx] <- sample(rep_len(seq_len(k), length(idx)))
  }
  f
}

# SMOTE applied to a design matrix (training data only, never validation data)
smote_xy <- function(x, y, k = 5) {
  df <- as.data.frame(x); df$.y <- factor(y)
  s  <- themis::smote(df, ".y", k = k, over_ratio = 1)
  list(x = as.matrix(s[, colnames(x)]), y = as.integer(as.character(s$.y)))
}

binom_deviance <- function(y, p) {
  p <- pmin(pmax(p, 1e-8), 1 - 1e-8)
  -2 * mean(y * log(p) + (1 - y) * log(1 - p))
}

# ---------------------------------------------------------------------------
# Models. Each returns predicted probabilities for `test`.
# Tuning happens on the outer-training data only (inner CV / out-of-bag).
# ---------------------------------------------------------------------------
fit_predict_glmnet <- function(train, test, vars, smote = FALSE, inner_k = 5) {
  rec <- make_recipe(train, vars, normalize = TRUE)
  tr  <- bake(rec, new_data = NULL)
  te  <- bake(rec, new_data = test)
  x   <- as.matrix(tr[, setdiff(names(tr), "Biopsy")])
  xt  <- as.matrix(te[, colnames(x)])
  y   <- tr$Biopsy
  foldid <- strat_foldid(y, inner_k)
  alphas <- c(0.5, 1)

  if (!smote) {
    # inner CV over alpha (elastic net vs lasso) and lambda, scored by deviance
    fits <- lapply(alphas, function(a)
      cv.glmnet(x, y, family = "binomial", alpha = a, foldid = foldid,
                type.measure = "deviance"))
    best <- fits[[which.min(sapply(fits, function(f) min(f$cvm)))]]
    return(list(
      p = as.numeric(predict(best, xt, s = "lambda.min", type = "response")),
      coefs = as.matrix(coef(best, s = "lambda.min"))[, 1]))
  }

  # SMOTE arm: oversample inside each inner training fold only, so synthetic
  # cases never sit in the data used to score a tuning value
  res <- lapply(alphas, function(a) {
    lam <- glmnet(x, y, family = "binomial", alpha = a)$lambda
    dev <- sapply(seq_len(inner_k), function(f) {
      s <- smote_xy(x[foldid != f, , drop = FALSE], y[foldid != f])
      m <- glmnet(s$x, s$y, family = "binomial", alpha = a, lambda = lam)
      ph <- predict(m, x[foldid == f, , drop = FALSE], type = "response")
      apply(ph, 2, function(p) binom_deviance(y[foldid == f], p))
    })
    dev <- matrix(dev, nrow = length(lam))
    list(alpha = a, lambda = lam, cvm = rowMeans(dev))
  })
  b   <- res[[which.min(sapply(res, function(r) min(r$cvm)))]]
  s   <- smote_xy(x, y)
  fit <- glmnet(s$x, s$y, family = "binomial", alpha = b$alpha, lambda = b$lambda)
  lmin <- b$lambda[which.min(b$cvm)]
  list(p = as.numeric(predict(fit, xt, s = lmin, type = "response")),
       coefs = as.matrix(coef(fit, s = lmin))[, 1])
}

fit_predict_ranger <- function(train, test, vars, num_trees = 500) {
  rec <- make_recipe(train, vars, normalize = FALSE)
  tr  <- bake(rec, new_data = NULL)
  te  <- bake(rec, new_data = test)
  tr$Biopsy <- factor(tr$Biopsy, levels = c(0, 1))
  p_x  <- ncol(tr) - 1
  grid <- expand.grid(mtry = unique(pmax(1, c(2, floor(sqrt(p_x)), floor(p_x / 3)))),
                      min.node.size = c(5, 20))
  # out-of-bag Brier score (ranger's prediction.error for probability forests)
  oob <- sapply(seq_len(nrow(grid)), function(i)
    ranger(Biopsy ~ ., data = tr, probability = TRUE, num.trees = num_trees,
           mtry = min(grid$mtry[i], p_x), min.node.size = grid$min.node.size[i],
           seed = 1)$prediction.error)
  b <- grid[which.min(oob), ]
  fit <- ranger(Biopsy ~ ., data = tr, probability = TRUE, num.trees = num_trees,
                mtry = min(b$mtry, p_x), min.node.size = b$min.node.size,
                importance = "permutation", seed = 1)
  list(p = predict(fit, data = te)$predictions[, "1"],
       importance = fit$variable.importance)
}

# ---------------------------------------------------------------------------
# Metrics (written out so every number is traceable)
# ---------------------------------------------------------------------------
auc_roc <- function(y, p) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

average_precision <- function(y, p) {
  o <- order(p, decreasing = TRUE); y <- y[o]
  tp <- cumsum(y); prec <- tp / seq_along(y)
  sum(prec[y == 1]) / sum(y)
}

calibration_stats <- function(y, p) {
  p  <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  lp <- qlogis(p)
  slope <- unname(coef(glm(y ~ lp, family = binomial))[2])
  citl  <- unname(coef(glm(y ~ offset(lp), family = binomial))[1])
  c(cal_slope = slope, cal_intercept = citl)
}

all_metrics <- function(y, p) {
  brier <- mean((p - y)^2)
  brier_null <- mean((mean(y) - y)^2)
  c(roc_auc = auc_roc(y, p),
    pr_auc = average_precision(y, p),
    brier = brier,
    scaled_brier = 1 - brier / brier_null,
    calibration_stats(y, p),
    mean_pred = mean(p))
}

# Classification at fixed risk thresholds
threshold_metrics <- function(y, p, t) {
  pos <- p >= t
  c(threshold = t,
    referred = mean(pos),
    sensitivity = sum(pos & y == 1) / sum(y == 1),
    specificity = sum(!pos & y == 0) / sum(y == 0),
    ppv = if (any(pos)) sum(pos & y == 1) / sum(pos) else NA,
    npv = if (any(!pos)) sum(!pos & y == 0) / sum(!pos) else NA)
}

# Net benefit for decision curve analysis
net_benefit <- function(y, p, thresholds) {
  n <- length(y)
  sapply(thresholds, function(t) {
    tp <- sum(p >= t & y == 1); fp <- sum(p >= t & y == 0)
    tp / n - fp / n * t / (1 - t)
  })
}
