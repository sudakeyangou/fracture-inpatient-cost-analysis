# Independently reproduce the scope A documentation counts and two Table S7 models.
# Run with the path supplied to run_analysis.py as --run-dir. Uses base R.
main <- function(run_dir) {
  output <- file.path(run_dir, "results")
  years <- 2020:2025
  read_fields <- function(path, fields) {
    header <- names(read.csv(path, nrows = 0, fileEncoding = "UTF-8-BOM", check.names = FALSE))
    if (!all(fields %in% header)) stop("Unexpected CSV columns in ", basename(path))
    classes <- ifelse(header %in% fields, NA_character_, "NULL")
    classes[header == "记录编号"] <- "character"
    read.csv(path, colClasses = classes, fileEncoding = "UTF-8-BOM",
             check.names = FALSE, stringsAsFactors = FALSE)
  }
  diagnosis_columns <- c(
    "高血压有记录", "糖尿病有记录", "冠脉疾病或治疗史有记录", "脑血管病或病史有记录",
    "明确慢性肾病文字记录", "明确慢性阻塞性肺病记录"
  )
  features <- read_fields(
    file.path(output, "baseline", "病例构成变量明细.csv"),
    c("记录编号", "纳入A", "出院年份", "出院月份", "年龄_岁", "性别原码", "骨折部位",
      "其他诊断填写条数", "全部手术栏空白", "明确同术式比较", "骨松诊断有记录", "受伤机制记录",
      diagnosis_columns)
  )
  bills <- read_fields(
    file.path(output, "screening", "纳入病例明细_两套范围.csv"),
    c("记录编号", "纳入A", "主诊断", "总费用_元")
  )
  features <- features[features[["纳入A"]] == 1, ]
  bills <- bills[bills[["纳入A"]] == 1, ]
  feature_id <- features[["记录编号"]]
  bill_id <- bills[["记录编号"]]
  stopifnot(!anyDuplicated(feature_id), !anyDuplicated(bill_id), setequal(feature_id, bill_id))
  bills <- bills[match(feature_id, bill_id), ]

  # R5 and the clinical-text coverage used in the response to reviewers.
  by_year <- features[["出院年份"]]
  month <- features[["出院月份"]]
  blank <- features[["其他诊断填写条数"]] == 0
  osteoporosis <- features[["骨松诊断有记录"]] == 1
  low_energy <- features[["受伤机制记录"]] == "有低能量文字证据"
  documented <- osteoporosis | low_energy
  stopifnot(identical(sort(unique(as.integer(by_year))), years), all(month %in% 1:12),
            all(month[by_year == 2025] <= 10), all(features[["其他诊断填写条数"]] %in% 0:10))
  annual <- aggregate(
    data.frame(
      scopeA_n = rep.int(1L, length(by_year)),
      principal_text_present = !is.na(bills[["主诊断"]]) & nzchar(trimws(bills[["主诊断"]])),
      secondary_any = !blank,
      procedure_any = features[["全部手术栏空白"]] == 0,
      procedure_classifiable = features[["明确同术式比较"]] == 1,
      osteoporosis_documented = osteoporosis,
      low_energy_documented = low_energy,
      either_documented = documented
    ),
    by = list(year = by_year), FUN = sum
  )
  saved <- read.csv(file.path(output, "revision", "hospital_documentation_by_year.csv"),
                    fileEncoding = "UTF-8-BOM")
  saved <- saved[match(annual$year, saved$year), names(annual)]
  stopifnot(nrow(annual) == 6L, all(as.matrix(annual) == as.matrix(saved)))
  shown <- annual
  for (field in setdiff(names(annual), c("year", "scopeA_n"))) {
    shown[[field]] <- sprintf("%d (%.1f%%)", annual[[field]], 100 * annual[[field]] / annual$scopeA_n)
  }
  message("Table R5 and clinical-text coverage verified. The 2025 period is January–October.")
  print(shown, row.names = FALSE)

  # The original periods are used in the two Table S7 checks.
  age <- features[["年龄_岁"]]
  sex <- features[["性别原码"]]
  data <- data.frame(
    cost = bills[["总费用_元"]] / 10000,
    year = factor(by_year, levels = years),
    site = factor(features[["骨折部位"]], levels = c("胸腰椎", "髋部")),
    female = as.integer(sex == 2),
    age_linear = (age - 70) / 10,
    age_spline = (pmax(age - 60, 0)^3 - 2 * pmax(age - 75, 0)^3 + pmax(age - 90, 0)^3) / 9000,
    blank = as.integer(blank)
  )
  flag_names <- c("hypertension", "diabetes", "coronary", "cerebrovascular", "kidney", "copd")
  data[flag_names] <- features[diagnosis_columns]
  stopifnot(all(is.finite(data$cost) & data$cost > 0), all(sex %in% 1:2))
  original <- cost ~ year * site + female + age_linear + age_spline
  with_flags <- update(original, . ~ . + hypertension + diabetes + coronary +
                         cerebrovascular + kidney + copd + blank)

  endpoint <- function(records, formula) {
    fit <- glm(formula, data = records, family = Gamma(link = "log"), na.action = na.fail,
               control = glm.control(epsilon = 1e-11, maxit = 200))
    design <- model.matrix(fit)
    stopifnot(fit$converged, fit$rank == ncol(design))
    relative <- fit$y / fitted(fit)
    inverse_information <- solve(crossprod(design, design * relative))
    scores <- design * (relative - 1)
    covariance <- inverse_information %*% crossprod(scores) %*% t(inverse_information)
    standardise <- function(year) {
      comparison <- records
      comparison$year <- factor(rep(year, nrow(records)), levels = levels(records$year))
      forced <- model.matrix(delete.response(terms(fit)), comparison, contrasts.arg = fit$contrasts)
      expected <- exp(drop(forced %*% coef(fit)))
      list(mean = mean(expected), gradient = colSums(forced * expected) / sum(expected))
    }
    first <- standardise(2020)
    last <- standardise(2025)
    log_ratio <- log(last$mean / first$mean)
    gradient <- last$gradient - first$gradient
    se <- sqrt(drop(crossprod(gradient, covariance %*% gradient)))
    c(n = nrow(records), decline = 100 * (1 - exp(log_ratio)),
      lower = 100 * (1 - exp(log_ratio + qnorm(.975) * se)),
      upper = 100 * (1 - exp(log_ratio - qnorm(.975) * se)))
  }
  results <- rbind(A_diagnosis = endpoint(data, with_flags),
                   A_documented = endpoint(data[documented, ], original))
  saved <- read.csv(file.path(output, "adjusted", "稳健性检查.csv"), fileEncoding = "UTF-8-BOM")
  saved <- saved[match(rownames(results), saved$model_id), ]
  expected <- cbind(saved$reference_n, 100 * (1 - saved$ratio_vs_2020),
                    100 * (1 - saved$ratio_ci_high), 100 * (1 - saved$ratio_ci_low))
  stopifnot(all(abs(results - expected) < 0.001))
  message("Table S7 verified. Declines and 95% confidence intervals are in percent.")
  print(round(results, 1))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/verify_revision.R <run-dir>")
main(args[1])
