# Build trainData.rds and testData.rds from info.txt
#
# The training/testing partition matches the final analysis bundle.
# Place info.txt (194 cases, columns include infection, risk, pre, and clinical
# covariates) in data/ before running.
#
# If you already have trainData.rds / testData.rds from the original analysis,
# copying them into data/ is sufficient; this script is for regeneration.

suppressPackageStartupMessages({
  library(caret)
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
info_path <- file.path(data_dir, "info.txt")

if (!file.exists(info_path)) {
  stop("Place info.txt in data/ before running prepare_train_test.R")
}

info <- read.table(info_path, header = TRUE, check.names = FALSE)

need_cols <- c("infection", "risk", "Gender", "Age.group", "AL", "BaseD",
               "Age", "Height", "Weight", "BMI", "pre")
miss <- setdiff(need_cols, names(info))
if (length(miss) > 0) {
  stop("info.txt missing columns: ", paste(miss, collapse = ", "))
}

# Keep complete cases for modelling columns
dat <- info[, need_cols]
dat$infection <- as.integer(as.character(dat$infection))
dat$risk <- as.numeric(as.character(dat$risk))
dat$pre  <- as.numeric(as.character(dat$pre))
dat <- dat[complete.cases(dat), ]

# Reproducible 70/30 stratified split (matches original CV partition seed)
set.seed(777)
idx <- createDataPartition(dat$infection, p = 0.7, list = FALSE)
train <- dat[idx, , drop = FALSE]
test  <- dat[-idx, , drop = FALSE]

saveRDS(train, file.path(data_dir, "trainData.rds"))
saveRDS(test,  file.path(data_dir, "testData.rds"))

cat(sprintf("Saved trainData.rds (n=%d) and testData.rds (n=%d)\n",
            nrow(train), nrow(test)))
cat("Note: for exact reproduction of published figures, use the bundled ",
    "trainData.rds / testData.rds from the analysis delivery.\n", sep = "")
