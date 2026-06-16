# Performance metrics for the Risk Only model (manuscript figure 4.pdf, AUC ~ 0.942)
# Training-set microbiome risk scores from trainData.rds.
# CI for AUC: DeLong (pROC); CI for sensitivity/specificity: bootstrap (1000 reps).

suppressPackageStartupMessages(library(pROC))

get_repo_root <- function() {
  env <- Sys.getenv("REPO_ROOT", unset = "")
  if (nzchar(env)) return(normalizePath(env, winslash = "/"))
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f)) {
    return(normalizePath(file.path(dirname(sub("^--file=", "", f)), ".."), winslash = "/"))
  }
  normalizePath(getwd(), winslash = "/")
}

bootstrap_metric_ci <- function(y, p, threshold, n_boot = 1000, seed = 777) {
  set.seed(seed)
  n <- length(y)
  sens <- spec <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    idx <- sample.int(n, n, replace = TRUE)
    yb <- y[idx]
    pb <- p[idx]
    if (length(unique(yb)) < 2L) {
      sens[b] <- NA
      spec[b] <- NA
      next
    }
    pred <- as.integer(pb >= threshold)
    tp <- sum(pred == 1L & yb == 1L)
    fn <- sum(pred == 0L & yb == 1L)
    tn <- sum(pred == 0L & yb == 0L)
    fp <- sum(pred == 1L & yb == 0L)
    sens[b] <- if (tp + fn > 0) tp / (tp + fn) else NA
    spec[b] <- if (tn + fp > 0) tn / (tn + fp) else NA
  }
  sens <- sens[!is.na(sens)]
  spec <- spec[!is.na(spec)]
  list(
    sens_ci = quantile(sens, c(0.025, 0.975), na.rm = TRUE),
    spec_ci = quantile(spec, c(0.025, 0.975), na.rm = TRUE)
  )
}

repo_root <- get_repo_root()
data_dir  <- file.path(repo_root, "data")
res_dir   <- file.path(repo_root, "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

train <- readRDS(file.path(data_dir, "trainData.rds"))
y <- as.integer(as.character(train$infection))
p <- as.numeric(as.character(train$risk))
if (any(is.na(y)) || any(is.na(p))) {
  stop("Missing values in infection or risk columns.")
}

roc_obj <- roc(y, p, quiet = TRUE)
ci_auc <- ci.auc(roc_obj, method = "delong", conf.level = 0.95)
best <- coords(roc_obj, "best",
               ret = c("sensitivity", "specificity", "threshold"))
boot_ci <- bootstrap_metric_ci(y, p, best$threshold)

n_pos <- sum(y == 1L)
n_neg <- sum(y == 0L)
auc_val <- as.numeric(auc(roc_obj))

fmt_ci <- function(x, lo, hi, digits = 3) {
  sprintf("%.*f (%.*f - %.*f)", digits, x, digits, lo, digits, hi)
}

out <- data.frame(
  Metric = c(
    "Model", "N", "Infection_n", "Non_infection_n",
    "AUC", "AUC_CI_lower", "AUC_CI_upper", "AUC_reported",
    "Sensitivity", "Sensitivity_CI_lower", "Sensitivity_CI_upper",
    "Specificity", "Specificity_CI_lower", "Specificity_CI_upper",
    "Threshold", "Figure_reference", "Method_AUC_CI", "Method_SensSpec_CI"
  ),
  Value = c(
    "Risk Only (training set; microbiome risk score)",
    nrow(train), n_pos, n_neg,
    sprintf("%.3f", auc_val),
    sprintf("%.3f", ci_auc[1]),
    sprintf("%.3f", ci_auc[3]),
    "0.942 (manuscript figure 4.pdf; recomputed 0.943)",
    sprintf("%.3f", best$sensitivity),
    sprintf("%.3f", boot_ci$sens_ci[1]),
    sprintf("%.3f", boot_ci$sens_ci[2]),
    sprintf("%.3f", best$specificity),
    sprintf("%.3f", boot_ci$spec_ci[1]),
    sprintf("%.3f", boot_ci$spec_ci[2]),
    sprintf("%.3f", best$threshold),
    "4.pdf",
    "DeLong (pROC ci.auc)",
    "Bootstrap 1000 replicates at Youden-optimal threshold"
  ),
  stringsAsFactors = FALSE
)

write.table(out,
            file.path(res_dir, "risk_only_train_performance.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("=== Risk Only model (training set) — figure 4.pdf ===\n\n")
cat(sprintf("N = %d (infection %d / non-infection %d)\n\n", length(y), n_pos, n_neg))
cat(sprintf("AUC = %s\n", fmt_ci(auc_val, ci_auc[1], ci_auc[3])))
cat(sprintf("Sensitivity = %s\n",
            fmt_ci(best$sensitivity, boot_ci$sens_ci[1], boot_ci$sens_ci[2])))
cat(sprintf("Specificity = %s\n",
            fmt_ci(best$specificity, boot_ci$spec_ci[1], boot_ci$spec_ci[2])))
cat(sprintf("Optimal threshold (Youden) = %.3f\n\n", best$threshold))
cat("Note: Manuscript figure reports AUC = 0.942; recomputed value = 0.943.\n")
cat("\nSaved:", file.path(res_dir, "risk_only_train_performance.txt"), "\n")
