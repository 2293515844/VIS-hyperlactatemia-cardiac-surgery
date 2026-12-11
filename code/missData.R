# =====================================================
# 缺失数据分层处理方案（符合顶刊标准）
# 方法：完整病例（低缺失）+ 多重插补（中等缺失）+ 分类/指示（高缺失）
# LVEF 不插补，转为分类含未知组
# =====================================================

setwd(".")  # Assumes the input CSV files are placed in the working directory

# 1. 加载包 ---------------------------------------------------
library(dplyr)
library(mice)
library(tidyr)

# 2. 读取数据 ---------------------------------------------------
df_raw <- read.csv("sql查询结果.csv", stringsAsFactors = FALSE)
cat("原始样本量:", nrow(df_raw), "\n\n")

# 移除全为空的变量（如有）
remove_vars <- c("nyha_class", "killip_class")  # 已知全为空
existing_remove <- intersect(remove_vars, names(df_raw))
if (length(existing_remove) > 0) {
  df_raw <- df_raw[, !names(df_raw) %in% existing_remove]
  cat("已移除全为空变量:", paste(existing_remove, collapse=", "), "\n\n")
}

# 3. 定义分析变量（排除标识符）--------------------------------
id_vars <- c("subject_id", "hadm_id", "stay_id", "is_cpb")  # is_cpb 恒为1
all_vars <- names(df_raw)
analysis_vars <- setdiff(all_vars, id_vars)
cat("分析变量数:", length(analysis_vars), "\n")

# 4. 定义核心变量（用于剔除条件）-------------------------------
core_vars <- c("hospital_death", "VIS_max", "age", "gender", "surgery_type", "lac_peak_icu_mmol")
core_vars <- intersect(core_vars, analysis_vars)
cat("核心变量:", paste(core_vars, collapse=", "), "\n\n")

# 5. 剔除核心变量缺失 ≥3 个的样本 --------------------------------
df <- df_raw
df$core_missing_count <- rowSums(is.na(df[, core_vars]))
removed_core <- sum(df$core_missing_count >= 3)
df_clean <- df[df$core_missing_count < 3, ]
cat("核心变量缺失≥3个的样本数:", removed_core, "\n")
cat("剔除后样本量:", nrow(df_clean), "\n\n")

# 6. 计算各分析变量缺失率（基于 df_clean）----------------------
missing_rate <- sapply(df_clean[, analysis_vars], function(x) mean(is.na(x)) * 100)
missing_rate <- sort(missing_rate, decreasing = TRUE)
cat("各变量缺失率（%）:\n")
print(round(missing_rate, 2))
cat("\n")

# =====================================================
# 7. 高缺失率变量处理（>20%）：不插补，转为分类或创建缺失指示
# =====================================================
high_miss_vars <- names(missing_rate[missing_rate > 20])
# 对 lvef_percent 特殊处理：转为四分类含未知
if ("lvef_percent" %in% high_miss_vars) {
  df_clean$lvef_group <- factor(
    case_when(
      is.na(df_clean$lvef_percent) ~ "Unknown",
      df_clean$lvef_percent >= 50 ~ "Preserved (>=50%)",
      df_clean$lvef_percent >= 40 & df_clean$lvef_percent < 50 ~ "Mid-range (40-49%)",
      df_clean$lvef_percent < 40 ~ "Reduced (<40%)"
    ),
    levels = c("Preserved (>=50%)", "Mid-range (40-49%)", "Reduced (<40%)", "Unknown")
  )
  cat("LVEF 已转为分类变量 lvef_group，包含 Unknown 组。\n")
  # 从高缺失列表中移除，已处理
  high_miss_vars <- setdiff(high_miss_vars, "lvef_percent")
}

# 对其他高缺失变量（非LVEF）创建缺失指示变量（如果是连续变量）或增加一个缺失类别（如果是分类变量）
for (var in high_miss_vars) {
  if (var %in% names(df_clean) && any(is.na(df_clean[[var]]))) {
    # 如果是分类变量（因子或字符），增加一个"缺失"级别
    if (is.factor(df_clean[[var]]) || is.character(df_clean[[var]])) {
      df_clean[[var]] <- as.character(df_clean[[var]])
      df_clean[[var]][is.na(df_clean[[var]])] <- "Missing"
      df_clean[[var]] <- as.factor(df_clean[[var]])
      cat("变量", var, "为分类变量，缺失值已转为 'Missing' 级别。\n")
    } else {
      # 连续变量：创建缺失指示变量，并保留原始NA（不插补）
      df_clean[[paste0(var, "_miss")]] <- as.integer(is.na(df_clean[[var]]))
      # 注：原始缺失仍为NA，但后续建模时可使用指示变量，或将其作为预测变量
      cat("变量", var, "为连续变量，已创建缺失指示变量", paste0(var, "_miss"), "。\n")
    }
  }
}
cat("\n")

# =====================================================
# 8. 低缺失率变量（<5%）处理：完整病例分析 ---------------------
low_miss_vars <- names(missing_rate[missing_rate < 5 & missing_rate > 0])
# 排除已经处理的高缺失变量（如 lvef_percent 已转为分类，不再参与删除）
low_miss_vars <- setdiff(low_miss_vars, c("lvef_percent", high_miss_vars))
removed_low <- 0
if (length(low_miss_vars) > 0) {
  n_before <- nrow(df_clean)
  df_clean <- df_clean[complete.cases(df_clean[, low_miss_vars]), ]
  removed_low <- n_before - nrow(df_clean)
  cat("低缺失率变量 (", paste(low_miss_vars, collapse=", "), ")\n")
  cat("因这些变量缺失而删除的行数:", removed_low, "\n")
  cat("处理后样本量:", nrow(df_clean), "\n\n")
} else {
  cat("无低缺失率变量需要处理。\n\n")
}

# =====================================================
# 9. 中等缺失率变量（5%-20%）处理：多重插补 -------------------
mid_miss_vars <- names(missing_rate[missing_rate >= 5 & missing_rate <= 20])
# 排除结局变量和已处理的变量
mid_miss_vars <- setdiff(mid_miss_vars, c("hospital_death", high_miss_vars, "lvef_percent"))
# 仅保留确实有缺失的变量
mid_miss_vars <- mid_miss_vars[sapply(df_clean[, mid_miss_vars], function(x) any(is.na(x)))]

if (length(mid_miss_vars) > 0) {
  missing_before <- sapply(df_clean[, mid_miss_vars], function(x) sum(is.na(x)))
  
  set.seed(20240605)
  # 使用 pmm 方法（适用于连续变量），若有分类变量可调整 method
  imp <- mice(df_clean[, c(mid_miss_vars, "hospital_death")], 
              m = 5, method = "pmm", maxit = 20, printFlag = FALSE)
  df_imputed <- complete(imp, action = 1)
  
  for (var in mid_miss_vars) {
    df_clean[[var]] <- df_imputed[[var]]
  }
  
  missing_after <- sapply(df_clean[, mid_miss_vars], function(x) sum(is.na(x)))
  filled_count <- missing_before - missing_after
  cat("多重插补完成，种子=20240605，插补5次，迭代20次。\n")
  cat("填补的变量:", paste(mid_miss_vars, collapse=", "), "\n")
  cat("各变量填补数量:\n")
  print(filled_count)
  cat("\n总计填补缺失值:", sum(filled_count), "\n\n")
} else {
  cat("无中等缺失率变量需要插补。\n\n")
}

# =====================================================
# 10. 最终数据统计与保存 ------------------------------------
final_n <- nrow(df_clean)
cat("最终样本量:", final_n, "\n")
cat("原始样本量:", nrow(df_raw), "\n")
cat("总共删除样本数:", nrow(df_raw) - final_n, "\n")
cat("其中包括:\n")
cat("  - 核心变量缺失≥3个:", removed_core, "\n")
cat("  - 低缺失率变量缺失:", removed_low, "\n")

# 保存处理后的数据
write.csv(df_clean, "最终result.csv", row.names = FALSE)
cat("\n处理后的数据已保存为: 最终result.csv\n")

# 11. 生成缺失数据报告 ----------------------------------------
missing_report <- data.frame(
  Variable = names(missing_rate),
  Missing_Percent = round(missing_rate, 2),
  Handling_Method = case_when(
    names(missing_rate) %in% low_miss_vars ~ "Complete case analysis",
    names(missing_rate) %in% mid_miss_vars ~ "Multiple imputation (MICE)",
    names(missing_rate) %in% high_miss_vars ~ "Created missing indicator / additional category",
    names(missing_rate) == "lvef_percent" ~ "Converted to categorical with 'Unknown' group",
    TRUE ~ "No missing"
  )
)
write.csv(missing_report, "missing_data_report.csv", row.names = FALSE)
cat("缺失数据报告已保存为: missing_data_report.csv\n")

# 12. 样本量变化明细 ----------------------------------------
cat("\n========== 缺失值处理样本量变化明细 ==========\n")
n_raw <- nrow(df_raw)
n_after_core <- n_raw - removed_core
n_after_low <- n_after_core - removed_low
n_final <- final_n
flowchart_data <- data.frame(
  阶段 = c("原始样本", "排除核心变量缺失≥3个", "排除低缺失率变量缺失", "多重插补/分类处理", "最终样本"),
  样本量 = c(n_raw, n_after_core, n_after_low, n_after_low, n_final),
  排除数 = c(NA, removed_core, removed_low, 0, NA)
)
print(flowchart_data)
write.csv(flowchart_data, "sample_size_steps.csv", row.names = FALSE)
cat("\n样本量变化明细已保存为 sample_size_steps.csv\n")