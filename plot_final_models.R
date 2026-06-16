# Final-model ROC and calibration plots (4.pdf / 5.x series)
#
# Model definitions:
#   Risk Only     - microbiome risk score only (infection ~ risk)
#   Clinical Only - clinical covariates only
#   Full Model    - risk + clinical covariates
#
# Figure 4.pdf (AUC ~ 0.942 in manuscript figure; recomputed ~ 0.943 on training set)
# corresponds to the Risk Only model on the training partition (trainData.rds).

suppressPackageStartupMessages({
  library(pROC)
  library(rms)
})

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

repo_root <- get_repo_root()
data_dir  <- file.path(repo_root, "data")
res_dir   <- file.path(repo_root, "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

train_path <- file.path(data_dir, "trainData.rds")
test_path  <- file.path(data_dir, "testData.rds")
if (!file.exists(train_path) || !file.exists(test_path)) {
  stop(
    "Missing trainData.rds / testData.rds in data/. ",
    "Copy from the analysis bundle or run prepare_train_test.R after placing info.txt."
  )
}

train <- readRDS(train_path)
test  <- readRDS(test_path)

clin_vars <- c("Gender", "Age.group", "AL", "BaseD",
               "Age", "Height", "Weight", "BMI")

fit_lrm <- function(formula, data) {
  dd <<- datadist(data)
  options(datadist = "dd")
  lrm(formula, data = data, x = TRUE, y = TRUE)
}

eval_roc <- function(y, p, label) {
  y <- as.integer(as.character(y))
  p <- as.numeric(as.character(p))
  r <- roc(y, p, quiet = TRUE)
  ci <- ci.auc(r, method = "delong", conf.level = 0.95)
  best <- coords(r, "best", ret = c("sensitivity", "specificity", "threshold"))
  list(
    label = label,
    n = length(y),
    n_pos = sum(y == 1),
    n_neg = sum(y == 0),
    auc = as.numeric(auc(r)),
    ci_lower = as.numeric(ci[1]),
    ci_upper = as.numeric(ci[3]),
    sensitivity = best$sensitivity,
    specificity = best$specificity,
    threshold = best$threshold,
    roc = r
  )
}

plot_roc_pdf <- function(res, file, main, legacy_title = FALSE) {
  pdf(file, width = 5, height = 5)
  if (legacy_title) {
    plot(res$roc,
         main = "Receiver Operating Characteristic (ROC) Curve",
         legacy.axes = TRUE, print.auc = TRUE, print.auc.y = 0.35,
         auc.polygon = TRUE, grid = TRUE)
  } else {
    plot(res$roc, main = main, legacy.axes = TRUE,
         print.auc = TRUE, print.auc.y = 0.35,
         auc.polygon = TRUE, grid = TRUE)
  }
  dev.off()
}

plot_calibration <- function(model, file, main) {
  pdf(file, width = 6, height = 5)
  val.prob(plogis(predict(model, type = "lp")),
           as.integer(model$y), m = 30, cex = 0.8)
  title(main = main)
  dev.off()
}

# ---- models ----
m_risk <- fit_lrm(infection ~ risk, train)
f_clin <- as.formula(paste("infection ~", paste(clin_vars, collapse = " + ")))
m_clin <- fit_lrm(f_clin, train)
f_full <- as.formula(paste("infection ~ risk +", paste(clin_vars, collapse = " + ")))
m_full <- fit_lrm(f_full, train)

p_clin_train <- plogis(predict(m_clin, train, type = "lp"))
p_clin_test  <- plogis(predict(m_clin, test,  type = "lp"))
p_full_train <- plogis(predict(m_full, train, type = "lp"))
p_full_test  <- plogis(predict(m_full, test,  type = "lp"))

# ---- metrics ----
metrics <- list(
  eval_roc(train$infection, train$risk,       "Risk Only (Train)"),
  eval_roc(test$infection,  test$risk,        "Risk Only (Test)"),
  eval_roc(train$infection, p_clin_train,     "Clinical Only (Train)"),
  eval_roc(test$infection,  p_clin_test,      "Clinical Only (Test)"),
  eval_roc(train$infection, p_full_train,     "Full Model (Train)"),
  eval_roc(test$infection,  p_full_test,      "Full Model (Test)")
)

summ <- do.call(rbind, lapply(metrics, function(x) {
  data.frame(
    Model = x$label,
    N = x$n,
    Infection = x$n_pos,
    Non_infection = x$n_neg,
    AUC = round(x$auc, 4),
    CI_lower = round(x$ci_lower, 4),
    CI_upper = round(x$ci_upper, 4),
    Sensitivity = round(x$sensitivity, 3),
    Specificity = round(x$specificity, 3),
    Threshold = round(x$threshold, 3),
    stringsAsFactors = FALSE
  )
}))

write.table(summ,
            file.path(res_dir, "model_performance_all.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

risk_train <- metrics[[1]]
risk_row <- data.frame(
  Metric = c("Model", "N", "Infection", "Non_infection",
             "AUC", "CI_lower", "CI_upper",
             "Sensitivity", "Specificity", "Threshold",
             "Figure_reference"),
  Value = c(
    "Risk Only (training set)",
    risk_train$n, risk_train$n_pos, risk_train$n_neg,
    round(risk_train$auc, 3),
    round(risk_train$ci_lower, 3),
    round(risk_train$ci_upper, 3),
    round(risk_train$sensitivity, 3),
    round(risk_train$specificity, 3),
    round(risk_train$threshold, 3),
    "4.pdf (manuscript AUC 0.942)"
  ),
  stringsAsFactors = FALSE
)
write.table(risk_row,
            file.path(res_dir, "risk_only_train_performance.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- figures ----
plot_roc_pdf(risk_train,
             file.path(res_dir, "ROC_risk_only_train.pdf"),
             "ROC Curve of Risk Only Model (Train Set)",
             legacy_title = TRUE)

plot_roc_pdf(metrics[[2]],
             file.path(res_dir, "ROC_risk_only_test.pdf"),
             "ROC Curve of Risk Only Model (Test Set)")
plot_roc_pdf(metrics[[5]],
             file.path(res_dir, "ROC_full_train.pdf"),
             "ROC Curve of Full Model (Train Set)")
plot_roc_pdf(metrics[[6]],
             file.path(res_dir, "ROC_full_test.pdf"),
             "ROC Curve of Full Model (Test Set)")
plot_roc_pdf(metrics[[3]],
             file.path(res_dir, "ROC_clinical_train.pdf"),
             "ROC Curve of Clinical Only Model (Train Set)")
plot_roc_pdf(metrics[[4]],
             file.path(res_dir, "ROC_clinical_test.pdf"),
             "ROC Curve of Clinical Only Model (Test Set)")

plot_calibration(m_full, file.path(res_dir, "calibration_full.pdf"),
                 "Calibration Curve of Full Model")
plot_calibration(m_risk, file.path(res_dir, "calibration_risk_only.pdf"),
                 "Calibration Curve of Risk Only Model")
plot_calibration(m_clin, file.path(res_dir, "calibration_clinical.pdf"),
                 "Calibration Curve of Clinical Only Model")

cat("\n=== Risk Only (Train) — figure 4.pdf model ===\n")
print(risk_row)
cat("\nAll models:\n")
print(summ)
cat("\nOutputs written to:", res_dir, "\n")
