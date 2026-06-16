# 基于info.txt中的risk列计算最终模型的AUC和95%置信区间
rm(list = ls()); gc()

library(pROC)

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

info_path <- file.path(data_dir, "info.txt")
if (!file.exists(info_path)) {
  stop("Place info.txt in data/ before running calculate_final_model_CI.R")
}

cat("Reading info.txt...\n")
info <- read.table(info_path, header = TRUE, check.names = FALSE)

cat(sprintf("总样本数: %d\n", nrow(info)))
cat("列名:\n")
print(names(info))

# 查看infection和risk列
cat("\ninfection列分布:\n")
print(table(info$infection))

cat("\nrisk列前10个值:\n")
print(head(info$risk, 10))

# 计算AUC和置信区间
cat("\n正在计算AUC及95%置信区间...\n")

# 转换为数值
infection <- as.numeric(as.character(info$infection))
risk <- as.numeric(as.character(info$risk))

# 移除缺失值
valid_idx <- !is.na(risk) & !is.na(infection)
infection_valid <- infection[valid_idx]
risk_valid <- risk[valid_idx]

cat(sprintf("有效样本数: %d (infection=1: %d, infection=0: %d)\n", 
            length(infection_valid), 
            sum(infection_valid == 1), 
            sum(infection_valid == 0)))

# 计算ROC
roc_obj <- roc(infection_valid, risk_valid, quiet = TRUE)

# 计算置信区间
ci_result <- ci.auc(roc_obj, method = "delong", conf.level = 0.95)

cat("\n========================================\n")
cat("最终模型AUC及95%置信区间结果\n")
cat("========================================\n\n")

cat(sprintf("AUC = %.3f (95%% CI: %.3f - %.3f)\n", 
            as.numeric(ci_result[2]), 
            as.numeric(ci_result[1]), 
            as.numeric(ci_result[3])))

# 计算灵敏度和特异度
cat("\n计算灵敏度和特异度...\n")
coords_result <- coords(roc_obj, "best", ret = c("sensitivity", "specificity", "threshold"))
cat(sprintf("最佳阈值: %.3f\n", coords_result$threshold))
cat(sprintf("灵敏度: %.3f\n", coords_result$sensitivity))
cat(sprintf("特异度: %.3f\n", coords_result$specificity))

# 保存结果
results <- data.frame(
  Metric = c("AUC", "CI_lower", "CI_upper", "Sensitivity", "Specificity", "Threshold"),
  Value = c(
    round(as.numeric(ci_result[2]), 3),
    round(as.numeric(ci_result[1]), 3),
    round(as.numeric(ci_result[3]), 3),
    round(coords_result$sensitivity, 3),
    round(coords_result$specificity, 3),
    round(coords_result$threshold, 3)
  )
)

out_file <- file.path(res_dir, "full_cohort_performance.txt")
write.table(results, out_file, sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nSaved:", out_file, "\n")
