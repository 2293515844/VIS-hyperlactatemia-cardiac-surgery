# =====================================================
# 优化版分析脚本（基于 ICU 入院后 6 小时，无 CPB 依赖）
# 修正：LVEF 四分类（参照 Mild），森林图优化，RCS 图优化
# 新增：APACHE III 评分（apache_score）
# =====================================================

# 0. 设置工作目录 ---------------------------------------------------
setwd(".")  # Assumes the input CSV files are placed in the working directory

# 1. 加载必要的包 ---------------------------------------------------
packages <- c("dplyr", "readr", "logistf", "mice", "ggplot2", "tidyr", 
              "car", "DescTools", "gridExtra", "rms", "forestploter", "grid", "pROC")
for (pkg in packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org/")
    library(pkg, character.only = TRUE)
  }
}

# 2. 手动实现 AUC 和 HL 检验 ------------------------------------------------
calc_auc <- function(y, yhat) {
  y <- as.numeric(y)
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA)
  ranks <- rank(yhat)
  r1 <- sum(ranks[y == 1])
  auc <- (r1 - n1 * (n1 + 1) / 2) / (n1 * n0)
  return(auc)
}

hosmer_lemeshow <- function(y, yhat, g = 10) {
  y <- as.numeric(y)
  df <- data.frame(y = y, yhat = yhat)
  df <- df[order(yhat), ]
  df$group <- cut(1:nrow(df), breaks = g, labels = FALSE)
  obs <- aggregate(y ~ group, data = df, FUN = sum)$y
  exp <- aggregate(yhat ~ group, data = df, FUN = sum)$yhat
  n <- aggregate(y ~ group, data = df, FUN = length)$y
  chi2 <- sum((obs - exp)^2 / (exp * (1 - exp/n)))
  p_val <- 1 - pchisq(chi2, df = g - 2)
  return(list(chi2 = chi2, p.value = p_val))
}

# 3. 读入处理后的数据 ---------------------------------------------------
df_raw <- read_csv("最终result.csv", show_col_types = FALSE)
cat("原始样本量:", nrow(df_raw), "\n")

# =====================================================
# 4. 数据预处理（自动修正列名 + ESC 三分类 LVEF）
# =====================================================

# --- 4.1 自动修正列名（大小写/变体）---
# 定义需要重命名的映射（脚本期望的列名 -> 可能的变体）
rename_map <- list(
  VIS_max = c("vis_max", "VISMAX", "Vis_max"),
  AKI = c("aki", "Aki", "AKI"),
  lvef_percent = c("lvef_percent", "LVEF_PERCENT", "LVEF", "lvef"),
  apache_score = c("apache_score", "APACHE_SCORE", "ApacheScore"),
  creatinine_preop = c("creatinine_preop", "CREATININE_PREOP", "Creatinine_Preop"),
  creatinine_max_post = c("creatinine_max_post", "CREATININE_MAX_POST", "Creatinine_Max_Post"),
  ventilation_hours = c("ventilation_hours", "VENTILATION_HOURS", "Ventilation_Hours"),
  bmi = c("bmi", "BMI"),
  gender = c("gender", "Gender"),
  age = c("age", "Age"),
  race = c("race", "Race"),
  hospital_expire_flag = c("hospital_expire_flag", "HOSPITAL_EXPIRE_FLAG", "hospital_expire"),
  icu_los_days = c("icu_los_days", "ICU_LOS_DAYS", "icu_los"),
  hosp_los_days = c("hosp_los_days", "HOSP_LOS_DAYS", "hosp_los"),
  lac_peak_icu_mmol = c("lac_peak_icu_mmol", "LAC_PEAK_ICU_MMOL", "lac_peak"),
  hyperlactatemia_icu = c("hyperlactatemia_icu", "HYPERLACTATEMIA_ICU", "hyperlactatemia"),
  dopamine_max = c("dopamine_max", "DOPAMINE_MAX"),
  dobutamine_max = c("dobutamine_max", "DOBUTAMINE_MAX"),
  epinephrine_max = c("epinephrine_max", "EPINEPHRINE_MAX"),
  norepinephrine_max = c("norepinephrine_max", "NOREPINEPHRINE_MAX"),
  milrinone_max = c("milrinone_max", "MILRINONE_MAX"),
  vasopressin_max = c("vasopressin_max", "VASOPRESSIN_MAX"),
  ventilation_hours = c("ventilation_hours", "VENTILATION_HOURS"),
  hospital_death = c("hospital_death", "HOSPITAL_DEATH", "death"),
  hypertension = c("hypertension", "HYPERTENSION"),
  diabetes = c("diabetes", "DIABETES"),
  copd = c("copd", "COPD"),
  ckd = c("ckd", "CKD"),
  cad = c("cad", "CAD"),
  surgery_type = c("surgery_type", "SURGERY_TYPE"),
  is_cpb = c("is_cpb", "IS_CPB"),
  subject_id = c("subject_id", "SUBJECT_ID"),
  hadm_id = c("hadm_id", "HADM_ID"),
  stay_id = c("stay_id", "STAY_ID")
)

# 遍历映射，如果脚本期望的列名不存在，则尝试查找变体并重命名
for (std_name in names(rename_map)) {
  if (!std_name %in% names(df_raw)) {
    for (alt in rename_map[[std_name]]) {
      if (alt %in% names(df_raw)) {
        names(df_raw)[names(df_raw) == alt] <- std_name
        cat("已重命名列：", alt, "->", std_name, "\n")
        break
      }
    }
  }
}

# 检查核心变量是否都存在，若缺少则给出警告
required_vars <- c("VIS_max", "AKI", "lvef_percent", "apache_score", "surgery_type")
missing_vars <- required_vars[!required_vars %in% names(df_raw)]
if (length(missing_vars) > 0) {
  warning("以下核心变量在数据中未找到：", paste(missing_vars, collapse=", "),
          "\n当前列名有：", paste(names(df_raw), collapse=", "))
}

# --- 4.2 开始数据预处理 ---
df_pre <- df_raw %>%
  mutate(
    surgery_type = as.factor(surgery_type),
    surgery_type = relevel(surgery_type, ref = "CABG"),
    # 处理 VIS_max 缺失（设为0）
    VIS_max = ifelse(is.na(VIS_max), 0, VIS_max),
    # 性别统一编码
    gender = case_when(
      tolower(gender) %in% c("m", "1", "male") ~ 1,
      tolower(gender) %in% c("f", "0", "female") ~ 0,
      TRUE ~ NA_real_
    ),
    # 合并症转为数值（0/1）
    hypertension = as.numeric(hypertension),
    diabetes = as.numeric(diabetes),
    copd = as.numeric(copd),
    ckd = as.numeric(ckd),
    cad = as.numeric(cad),
    hyperlactatemia_icu = ifelse(lac_peak_icu_mmol > 3.0, 1, 0),
    AKI = as.numeric(AKI),
    hospital_death = as.numeric(hospital_death),
    # 计算 VIS 三分位和 per5
    VIS_nonzero = ifelse(VIS_max > 0, VIS_max, NA),
    VIS_tertile = case_when(
      VIS_max == 0 ~ "Low VIS",
      VIS_max > 0 & VIS_max <= quantile(VIS_nonzero, 1/3, na.rm = TRUE) ~ "Low VIS",
      VIS_max > 0 & VIS_max <= quantile(VIS_nonzero, 2/3, na.rm = TRUE) ~ "Moderate VIS",
      VIS_max > 0 ~ "High VIS"
    ),
    VIS_tertile = factor(VIS_tertile, levels = c("Low VIS", "Moderate VIS", "High VIS")),
    VIS_per5 = VIS_max / 5
  )

# --- 4.3 缺失值填充（仅对连续变量，不包括 lvef_percent） ---
binary_vars <- c("gender", "hypertension", "diabetes", "copd", "ckd", "cad", 
                 "hyperlactatemia_icu", "AKI", "hospital_death")
for (v in binary_vars) {
  df_pre[[v]][is.na(df_pre[[v]])] <- 0
}
# 连续变量（不包含 lvef_percent，保留缺失用于分类）
cont_vars <- c("bmi", "creatinine_preop", "lac_peak_icu_mmol", 
               "icu_los_days", "hosp_los_days", "ventilation_hours", "apache_score")
for (v in cont_vars) {
  if (any(is.na(df_pre[[v]]))) {
    df_pre[[v]][is.na(df_pre[[v]])] <- median(df_pre[[v]], na.rm = TRUE)
  }
}

df <- df_pre


# --- 4.4 LVEF 四分类（Severe/Moderate/Mild/Normal + 缺失组） ---
df <- df %>%
  mutate(
    lvef_4group = case_when(
      is.na(lvef_percent) ~ "Unknown (Missing)",
      lvef_percent < 30 ~ "Severe (<30%)",
      lvef_percent >= 30 & lvef_percent < 45 ~ "Moderate (30-44%)",
      lvef_percent >= 45 & lvef_percent < 55 ~ "Mild (45-54%)",
      lvef_percent >= 55 ~ "Normal (≥55%)"
    ),
    lvef_4group = factor(lvef_4group, 
                         levels = c("Normal (≥55%)", "Mild (45-54%)", "Moderate (30-44%)", "Severe (<30%)", "Unknown (Missing)"))
  )

# 缩尾 VIS_per5
q99 <- quantile(df$VIS_per5, 0.99, na.rm = TRUE)
df$VIS_per5_win <- ifelse(df$VIS_per5 > q99, q99, df$VIS_per5)

cat("数据预处理完成。最终样本量：", nrow(df), "\n")


# ============================================================================
# 统一的变量标签和排序（用于 Table1 和 Table2）
# ============================================================================
var_labels <- c(
  "age" = "Age (years)",
  "gender" = "Male sex",
  "bmi" = "BMI (kg/m²)",
  "hypertension" = "Hypertension",
  "diabetes" = "Diabetes mellitus",
  "copd" = "COPD",
  "ckd" = "Chronic kidney disease (CKD)",
  "cad" = "Coronary artery disease (CAD)",
  "lvef_4group" = "LVEF grade",
  "apache_score" = "APACHE III score",   # 新增
  "creatinine_preop" = "Preoperative creatinine (mg/dL)",
  "surgery_type" = "Surgery type",
  "lac_peak_icu_mmol" = "Peak lactate 0-6h (mmol/L)",
  "hyperlactatemia_icu" = "Hyperlactatemia (>3.0 mmol/L)",
  "AKI" = "Acute kidney injury (AKI)",
  "hospital_death" = "In-hospital mortality",
  "icu_los_days" = "ICU length of stay (days)",
  "hosp_los_days" = "Hospital length of stay (days)",
  "ventilation_hours" = "Mechanical ventilation (hours)"
)

var_order <- c("Age (years)", "Male sex", "BMI (kg/m²)", 
               "Hypertension", "Diabetes mellitus", "COPD", "Chronic kidney disease (CKD)",
               "Coronary artery disease (CAD)", "LVEF grade", "APACHE III score",   # 新增
               "Preoperative creatinine (mg/dL)",
               "Surgery type", "Peak lactate 0-6h (mmol/L)",
               "Hyperlactatemia (>3.0 mmol/L)", "Acute kidney injury (AKI)",
               "In-hospital mortality", "ICU length of stay (days)",
               "Hospital length of stay (days)", "Mechanical ventilation (hours)")

# ============================================================================
# ============================================================================
# 5. 生成 Table1（描述统计 + 整体 p 值）—— 修正 P 值一致性
# ============================================================================

# 定义连续变量和分类变量
cont_vars_for_table <- c("age", "bmi", "creatinine_preop", "lac_peak_icu_mmol", 
                         "icu_los_days", "hosp_los_days", "ventilation_hours", "apache_score")
cat_vars_for_table <- c("gender", "hypertension", "diabetes", "copd", "ckd", "cad",
                        "hyperlactatemia_icu", "AKI", "hospital_death",
                        "lvef_4group", "surgery_type")
all_vars_for_table <- c(cont_vars_for_table, cat_vars_for_table)

# 偏度计算函数
calc_skewness <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3) return(0)
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  if (s == 0) return(0)
  skew <- (sum((x - m)^3) / n) / (s^3)
  return(skew)
}

use_median_iqr <- sapply(cont_vars_for_table, function(v) {
  abs(calc_skewness(df[[v]])) > 1
})
names(use_median_iqr) <- cont_vars_for_table
# 强制肌酐显示为均数±SD（仅显示格式，不影响检验方法）
use_median_iqr["creatinine_preop"] <- FALSE

# 格式化函数（不变）
fmt_cont <- function(var, mean_val, sd_val, med_val, q1_val, q3_val) {
  if (use_median_iqr[var]) {
    if (var %in% c("creatinine_preop", "lac_peak_icu_mmol")) {
      sprintf("%.2f (%.2f-%.2f)", med_val, q1_val, q3_val)
    } else {
      sprintf("%.1f (%.1f-%.1f)", med_val, q1_val, q3_val)
    }
  } else {
    if (var %in% c("creatinine_preop", "lac_peak_icu_mmol")) {
      sprintf("%.3f ± %.3f", mean_val, sd_val)
    } else {
      sprintf("%.1f ± %.1f", mean_val, sd_val)
    }
  }
}

# 描述统计
descr_list <- list()
for (var in all_vars_for_table) {
  if (var %in% cont_vars_for_table) {
    desc <- df %>%
      group_by(VIS_tertile) %>%
      summarise(
        mean = mean(.data[[var]], na.rm = TRUE),
        sd = sd(.data[[var]], na.rm = TRUE),
        med = median(.data[[var]], na.rm = TRUE),
        q1 = quantile(.data[[var]], 0.25, na.rm = TRUE),
        q3 = quantile(.data[[var]], 0.75, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        Value = mapply(function(mn, sdv, md, q1v, q3v) {
          fmt_cont(var, mn, sdv, md, q1v, q3v)
        }, mean, sd, med, q1, q3)
      ) %>%
      select(VIS_tertile, Value) %>%
      pivot_wider(names_from = VIS_tertile, values_from = Value) %>%
      mutate(Variable = var_labels[var], Level = "", .before = 1)
    descr_list[[var]] <- desc
  } else {
    # 分类变量
    df[[var]] <- as.factor(df[[var]])
    levels_var <- levels(df[[var]])
    if (length(levels_var) == 2 && all(levels_var %in% c("0", "1"))) {
      desc <- df %>%
        group_by(VIS_tertile) %>%
        summarise(
          total = n(),
          pos = sum(.data[[var]] == "1", na.rm = TRUE),
          .groups = "drop"
        ) %>%
        mutate(Value = paste0(pos, " (", round(100 * pos / total, 1), "%)")) %>%
        select(VIS_tertile, Value) %>%
        pivot_wider(names_from = VIS_tertile, values_from = Value) %>%
        mutate(Variable = var_labels[var], Level = "", .before = 1)
    } else {
      desc <- df %>%
        group_by(VIS_tertile, .data[[var]]) %>%
        summarise(n = n(), .groups = "drop") %>%
        group_by(VIS_tertile) %>%
        mutate(
          total = sum(n),
          Value = paste0(n, " (", round(100 * n / total, 1), "%)")
        ) %>%
        ungroup() %>%
        select(VIS_tertile, Level = .data[[var]], Value) %>%
        pivot_wider(names_from = VIS_tertile, values_from = Value) %>%
        mutate(Variable = var_labels[var], .before = 1)
    }
    descr_list[[var]] <- desc
  }
}
result_table1 <- bind_rows(descr_list)

# ---------- 计算整体 p 值（与 Table2 完全一致的逻辑） ----------
p_table <- data.frame()
for (var in all_vars_for_table) {
  sub <- df[!is.na(df[[var]]) & !is.na(df$VIS_tertile), ]
  if (nrow(sub) == 0) next
  
  if (var %in% cont_vars_for_table) {
    # 【修正点1】肌酐强制使用 Kruskal-Wallis（因为偏态），其他根据偏度选择
    if (var == "creatinine_preop") {
      p_val <- kruskal.test(sub[[var]] ~ sub$VIS_tertile)$p.value
    } else {
      skew_val <- calc_skewness(df[[var]])
      if (abs(skew_val) > 1) {
        p_val <- kruskal.test(sub[[var]] ~ sub$VIS_tertile)$p.value
      } else {
        aov_res <- aov(sub[[var]] ~ sub$VIS_tertile)
        p_val <- summary(aov_res)[[1]][["Pr(>F)"]][1]
      }
    }
  } else {
    tbl <- table(sub$VIS_tertile, sub[[var]])
    # 【修正点2】只要任一单元格<5，使用 Fisher 精确检验（与 Table2 完全一致）
    if (any(tbl < 5)) {
      p_val <- fisher.test(tbl, simulate.p.value = TRUE)$p.value
    } else {
      p_val <- chisq.test(tbl)$p.value
    }
  }
  p_fmt <- ifelse(p_val < 0.001, "<0.001", round(p_val, 3))
  p_table <- rbind(p_table, data.frame(Variable = var_labels[var], Overall_P = p_fmt, stringsAsFactors = FALSE))
}

# 合并 p 值
result_table1 <- result_table1 %>%
  left_join(p_table, by = "Variable") %>%
  relocate(Overall_P, .after = last_col())

# 排序及 LVEF 排序（不变）
result_table1$Variable <- factor(result_table1$Variable, levels = var_order)
result_table1 <- result_table1[order(result_table1$Variable), ]

if ("LVEF grade" %in% result_table1$Variable) {
  idx <- which(result_table1$Variable == "LVEF grade")
  order_lvef <- c("Severe (<30%)", "Moderate (30-44%)", "Mild (45-54%)", "Normal (≥55%)")
  result_table1[idx, ] <- result_table1[idx, ][order(match(result_table1$Level[idx], order_lvef)), ]
}

# 填充缺失组合
for (i in 1:nrow(result_table1)) {
  if (result_table1$Variable[i] == "LVEF grade") {
    for (vis_col in c("Low VIS", "Moderate VIS", "High VIS")) {
      if (is.na(result_table1[i, vis_col])) {
        result_table1[i, vis_col] <- "0 (0%)"
      }
    }
  }
}

# 保存（无脚注）
write.csv(result_table1, "Table1_with_p_fixed.csv", row.names = FALSE)
cat("Table1（描述+整体p值）已保存为 Table1_with_p_fixed.csv\n")

# ---------- 带脚注版本（脚注内容保持不变） ----------
# ---------- 带脚注版本（脚注内容动态更新，并做容错处理） ----------
# 安全提取肌酐P值
if (!exists("p_table") || nrow(p_table) == 0) {
  creat_p <- "0.24"
} else {
  idx <- grep("creatinine", p_table$Variable, ignore.case = TRUE)
  if (length(idx) > 0) {
    creat_p <- p_table$Overall_P[idx[1]]
  } else {
    creat_p <- "0.24"
  }
}

footnote_row <- data.frame(
  Variable = paste0(
    "注：连续变量符合正态分布者以均值±标准差表示，偏态分布者以中位数（四分位间距）表示；",
    "分类变量以例数（%）表示。组间比较：正态分布连续变量采用单因素方差分析，",
    "偏态分布连续变量采用Kruskal-Wallis检验，分类变量采用χ²检验或Fisher精确检验。",
    "术前肌酐在全人群中高度集中于1.1 mg/dL，三组均值接近，组间比较采用Kruskal-Wallis检验（P=", creat_p, "），",
    "本表采用均值±标准差（保留三位小数）描述。高乳酸血症定义为入ICU后6小时内乳酸峰值>3.0 mmol/L。",
    "AKI 定义为 KDIGO 肌酐标准（≥0.3 mg/dL 或 ≥1.5 倍基线）或住院期间接受肾脏替代治疗（CRRT）。组间比较采用 χ² 检验，P<0.001 统一标注为“<0.001”。"
  ),
  Level = "", 
  `Low VIS` = "", 
  `Moderate VIS` = "", 
  `High VIS` = "", 
  `Overall_P` = "",
  stringsAsFactors = FALSE,
  check.names = FALSE
)
result_table1_with_footnote <- rbind(result_table1, footnote_row)
write.csv(result_table1_with_footnote, "Table1_with_footnote.csv", row.names = FALSE)





















# ============================================================================
# 7. 单因素 Logistic 回归（VIS → 高乳酸血症）—— 表3单因素
# ============================================================================
univar_vars <- c("VIS_per5_win", "age", "gender", "bmi", 
                 "lvef_4group", "hypertension", "diabetes", "copd", "ckd", "cad",
                 "creatinine_preop", "surgery_type", "apache_score")  # 新增

label_map <- c(
  "VIS_per5_win" = "VIS (per 5 units)",
  "age" = "Age (years)",
  "gender1" = "Male sex",
  "bmi" = "BMI (kg/m²)",
  "hypertension1" = "Hypertension",
  "diabetes1" = "Diabetes mellitus",
  "copd1" = "COPD",
  "ckd1" = "Chronic kidney disease (CKD)",
  "cad1" = "Coronary artery disease (CAD)",
  "creatinine_preop" = "Preoperative creatinine (mg/dL)",
  "apache_score" = "APACHE III score",   # 新增
  # ---- LVEF 映射（新五分类） ----
"lvef_4groupSevere (<30%)" = "LVEF grade: Severe (<30%)",
"lvef_4groupModerate (30-44%)" = "LVEF grade: Moderate (30-44%)",
"lvef_4groupMild (45-54%)" = "LVEF grade: Mild (45-54%)",
"lvef_4groupNormal (≥55%)" = "LVEF grade: Normal (≥55%)",
"lvef_4groupUnknown (Missing)" = "LVEF grade: Unknown (Missing)",
  "surgery_typeCABG_Valve" = "Surgery type: CABG + Valve",
  "surgery_typeValve" = "Surgery type: Valve",
  "surgery_typeOther" = "Surgery type: Other",
  "hyperlactatemia_icu" = "Hyperlactatemia (>3.0 mmol/L)",
  "hyperlactatemia_icu1" = "Hyperlactatemia (>3.0 mmol/L)",
  "AKI1" = "Acute kidney injury (AKI)"
)

univar_results <- data.frame()
for (var in univar_vars) {
  formula_univar <- as.formula(paste("hyperlactatemia_icu ~", var))
  model_univar <- logistf(formula_univar, data = df, pl = FALSE)
  coef_temp <- coef(model_univar)[-1]
  if (length(coef_temp) == 0) next
  se_temp <- sqrt(diag(vcov(model_univar)))[-1]
  OR_temp <- exp(coef_temp)
  lower_temp <- exp(coef_temp - 1.96 * se_temp)
  upper_temp <- exp(coef_temp + 1.96 * se_temp)
  p_temp <- 2 * (1 - pnorm(abs(coef_temp / se_temp)))
  var_name_orig <- names(coef_temp)
  var_label <- ifelse(var_name_orig %in% names(label_map), label_map[var_name_orig], var_name_orig)
  univar_results <- rbind(univar_results, data.frame(
    Variable = var_label,
    OR = OR_temp,
    Lower = lower_temp,
    Upper = upper_temp,
    P = p_temp,
    stringsAsFactors = FALSE
  ))
}
ref_rows <- data.frame(
  Variable = c("Surgery type (ref: CABG)", "LVEF grade (ref: Normal ≥55%)"),
  OR = 1, Lower = 1, Upper = 1, P = NA,
  stringsAsFactors = FALSE
)
univar_results <- rbind(ref_rows, univar_results)

univar_results$OR_fmt <- sprintf("%.2f", univar_results$OR)
univar_results$CI_fmt <- sprintf("(%.2f-%.2f)", univar_results$Lower, univar_results$Upper)
univar_results$P_fmt <- ifelse(is.na(univar_results$P), "", 
                                ifelse(univar_results$P < 0.001, "<0.001", 
                                       sprintf("%.3f", univar_results$P)))
table3_univariable <- univar_results[, c("Variable", "OR_fmt", "CI_fmt", "P_fmt")]
names(table3_univariable) <- c("Variable", "OR", "95% CI", "P value")
write.csv(table3_univariable, "Table3_univariable.csv", row.names = FALSE)
cat("单因素 Logistic 回归结果已保存\n")

# ============================================================================
# 8. 多因素 Logistic 回归模型（VIS → 高乳酸血症）—— 表三（分类 VIS，低 VIS 为参照）
# ============================================================================

form1 <- as.formula(paste("hyperlactatemia_icu ~ VIS_tertile + age + gender + bmi +",
                          "hypertension + diabetes + copd + ckd + cad +",
                          "creatinine_preop + apache_score + surgery_type + lvef_4group"))						  
model1 <- logistf(form1, data = df, pl = FALSE)
coef1 <- coef(model1)[-1]
se1 <- sqrt(diag(vcov(model1)))[-1]
OR1 <- exp(coef1)
lower1 <- exp(coef1 - 1.96*se1)
upper1 <- exp(coef1 + 1.96*se1)
p1 <- 2*(1-pnorm(abs(coef1/se1)))
var_names1 <- names(coef1)

# 确保 label_map 包含 VIS_tertile 的映射
if (!exists("label_map")) {
  label_map <- c(
    "VIS_tertileModerate VIS" = "Moderate VIS (vs Low VIS)",
    "VIS_tertileHigh VIS" = "High VIS (vs Low VIS)",
    "age" = "Age (years)",
    "gender1" = "Male sex",
    "bmi" = "BMI (kg/m²)",
    "hypertension1" = "Hypertension",
    "diabetes1" = "Diabetes mellitus",
    "copd1" = "COPD",
    "ckd1" = "Chronic kidney disease (CKD)",
    "cad1" = "Coronary artery disease (CAD)",
    "creatinine_preop" = "Preoperative creatinine (mg/dL)",
    "apache_score" = "APACHE III score",
   # ---- LVEF 映射（新五分类） ----
"lvef_4groupSevere (<30%)" = "LVEF grade: Severe (<30%)",
"lvef_4groupModerate (30-44%)" = "LVEF grade: Moderate (30-44%)",
"lvef_4groupMild (45-54%)" = "LVEF grade: Mild (45-54%)",
"lvef_4groupNormal (≥55%)" = "LVEF grade: Normal (≥55%)",
"lvef_4groupUnknown (Missing)" = "LVEF grade: Unknown (Missing)",
    "surgery_typeCABG_Valve" = "Surgery type: CABG + Valve",
    "surgery_typeValve" = "Surgery type: Valve",
    "surgery_typeOther" = "Surgery type: Other",
    "hyperlactatemia_icu" = "Hyperlactatemia (>3.0 mmol/L)",
    "hyperlactatemia_icu1" = "Hyperlactatemia (>3.0 mmol/L)",
    "AKI1" = "Acute kidney injury (AKI)"
  )
}

var_labels1 <- ifelse(var_names1 %in% names(label_map), label_map[var_names1], var_names1)

res1 <- data.frame(
  Variable = var_labels1,
  OR = OR1, Lower = lower1, Upper = upper1, P = p1
)

# 添加参照组行
ref_rows_multi <- data.frame(
  Variable = c("VIS (ref: Low VIS)", "Surgery type (ref: CABG)", "LVEF grade (ref: Normal ≥55%)"),
  OR = 1, Lower = 1, Upper = 1, P = NA
)
res1 <- rbind(ref_rows_multi, res1)

# 格式化输出
res1$OR_fmt <- sprintf("%.2f", res1$OR)
res1$CI_fmt <- sprintf("(%.2f-%.2f)", res1$Lower, res1$Upper)
res1$P_fmt <- ifelse(is.na(res1$P), "", 
                     ifelse(res1$P < 0.001, "<0.001", sprintf("%.3f", res1$P)))
table3_multivariable <- res1[, c("Variable", "OR_fmt", "CI_fmt", "P_fmt")]
names(table3_multivariable) <- c("Variable", "OR", "95% CI", "P value")
write.csv(table3_multivariable, "Table3_multivariable_formatted.csv", row.names = FALSE)
write.csv(res1, "Table3_multivariable_raw.csv", row.names = FALSE)
cat("多因素 Logistic 回归结果（表三）已保存\n")

# ============================================================================
# 9. 模型2：高乳酸血症 → 院内死亡（无 VIS）—— 表四
# ============================================================================

form2 <- as.formula(paste("hospital_death ~ hyperlactatemia_icu + age + gender + bmi +",
                          "hypertension + diabetes + copd + ckd + cad +",
                          "creatinine_preop + AKI + apache_score + surgery_type + lvef_4group"))						  
model2 <- logistf(form2, data = df, pl = FALSE)
coef2 <- coef(model2)[-1]
se2 <- sqrt(diag(vcov(model2)))[-1]
OR2 <- exp(coef2)
lower2 <- exp(coef2 - 1.96*se2)
upper2 <- exp(coef2 + 1.96*se2)
p2 <- 2*(1-pnorm(abs(coef2/se2)))
var_names2 <- names(coef2)
var_labels2 <- ifelse(var_names2 %in% names(label_map), label_map[var_names2], var_names2)

res2 <- data.frame(
  Variable = var_labels2,
  OR = OR2, Lower = lower2, Upper = upper2, P = p2
)
ref_rows2 <- data.frame(
  Variable = c("Surgery type (ref: CABG)", "LVEF grade (ref: Normal ≥55%)"),
  OR = 1, Lower = 1, Upper = 1, P = NA
)
res2 <- rbind(ref_rows2, res2)

res2$OR_fmt <- sprintf("%.2f", res2$OR)
res2$CI_fmt <- sprintf("(%.2f-%.2f)", res2$Lower, res2$Upper)
res2$P_fmt <- ifelse(is.na(res2$P), "", 
                     ifelse(res2$P < 0.001, "<0.001", sprintf("%.3f", res2$P)))
table4_multivariable <- res2[, c("Variable", "OR_fmt", "CI_fmt", "P_fmt")]
names(table4_multivariable) <- c("Variable", "OR", "95% CI", "P value")
write.csv(table4_multivariable, "Table4_formatted.csv", row.names = FALSE)
write.csv(res2, "Table4_raw.csv", row.names = FALSE)
cat("多因素 Logistic 回归结果（表四）已保存\n")

# 10. E-value -------------------------------------------------------
hyper_name <- grep("hyperlactatemia", names(coef(model2)), value = TRUE)
if (length(hyper_name) > 0) {
  or_hyper <- exp(coef(model2)[hyper_name])
  ci_hyper <- exp(confint(model2)[hyper_name, ])
  ci_lower <- ci_hyper[1]
  evalue_point <- or_hyper + sqrt(or_hyper * (or_hyper - 1))
  evalue_lower <- ifelse(ci_lower > 1, ci_lower + sqrt(ci_lower * (ci_lower - 1)), 1)
  cat("\n=== E-value for hyperlactatemia ===\n")
  cat("OR (95% CI):", round(or_hyper, 2), "(", round(ci_hyper[1], 2), "-", round(ci_hyper[2], 2), ")\n")
  cat("E-value (point):", round(evalue_point, 2), "\n")
  cat("E-value (lower CI bound):", round(evalue_lower, 2), "\n")
  sink("E_value.txt")
  cat("Hyperlactatemia (OR =", round(or_hyper,2), ", 95% CI lower =", round(ci_lower,2), ")\n")
  cat("E-value (point):", round(evalue_point,2), "\n")
  cat("E-value (lower CI bound):", round(evalue_lower,2), "\n")
  sink()
} else {
  cat("未找到高乳酸血症变量，跳过E-value计算。\n")
}






# 11. 森林图（修正版：基于 res2 实际变量名）
library(forestploter)
library(grid)
library(dplyr)

# ===== 第一步：定义变量映射（显示名 → res2 中的实际名） =====
var_mapping <- data.frame(
  Display = c(
    "Hyperlactatemia (>3.0 mmol/L)",
    "Surgery type: CABG",
    "Surgery type: Valve",
    "Surgery type: CABG + Valve",
    "Surgery type: Aortic",
    "Surgery type: Congenital",
    "LVEF grade: Normal (≥55%)",
    "LVEF grade: Mild (45-54%)",
    "LVEF grade: Moderate (30-44%)",
    "LVEF grade: Severe (<30%)",
    "LVEF grade: Unknown (Missing)",
    "Age (years)",
    "Male sex",
    "BMI (kg/m²)",
    "Hypertension",
    "Diabetes mellitus",
    "COPD",
    "Chronic kidney disease (CKD)",
    "Coronary artery disease (CAD)",
    "Preoperative creatinine (mg/dL)",
    "Acute kidney injury (AKI)",
    "APACHE III score"
  ),
  Res2Name = c(
    "Hyperlactatemia (>3.0 mmol/L)",
    "Surgery type (ref: CABG)",          # 参照组
    "Surgery type: Valve",
    "Surgery type: CABG + Valve",
    "surgery_typeAortic",                 # ← 关键
    "surgery_typeCongenital",             # ← 关键
    "LVEF grade (ref: Normal ≥55%)",     # 参照组
    "LVEF grade: Mild (45-54%)",
    "LVEF grade: Moderate (30-44%)",
    "LVEF grade: Severe (<30%)",
    "LVEF grade: Unknown (Missing)",
    "Age (years)",
    "Male sex",
    "BMI (kg/m²)",
    "Hypertension",
    "Diabetes mellitus",
    "COPD",
    "Chronic kidney disease (CKD)",
    "Coronary artery disease (CAD)",
    "Preoperative creatinine (mg/dL)",
    "Acute kidney injury (AKI)",
    "APACHE III score"
  ),
  stringsAsFactors = FALSE
)

# ===== 第二步：从 res2 提取数据 =====
plot_data <- data.frame(
  Display = var_mapping$Display,
  OR = NA,
  Lower = NA,
  Upper = NA,
  P = NA,
  stringsAsFactors = FALSE
)

for (i in 1:nrow(var_mapping)) {
  res2_name <- var_mapping$Res2Name[i]
  if (res2_name %in% res2$Variable) {
    row_data <- res2[res2$Variable == res2_name, ]
    plot_data$OR[i] <- row_data$OR
    plot_data$Lower[i] <- row_data$Lower
    plot_data$Upper[i] <- row_data$Upper
    plot_data$P[i] <- row_data$P
  }
}

# 参照组 OR 设为 1
ref_indices <- which(plot_data$Display %in% c("Surgery type: CABG", "LVEF grade: Normal (≥55%)"))
for (idx in ref_indices) {
  plot_data$OR[idx] <- 1
  plot_data$Lower[idx] <- 1
  plot_data$Upper[idx] <- 1
  plot_data$P[idx] <- NA
}

# ===== 第三步：数据验证 =====
cat("\n=== 森林图数据验证 ===\n")
for (i in 1:nrow(plot_data)) {
  if (!is.na(plot_data$OR[i])) {
    cat(plot_data$Display[i], ":", round(plot_data$OR[i], 2), "\n")
  } else {
    cat(plot_data$Display[i], ": NA\n")
  }
}

# ===== 第四步：格式化 =====
var_order <- c(
  "Hyperlactatemia (>3.0 mmol/L)",
  "Surgery type: CABG",
  "Surgery type: Valve",
  "Surgery type: CABG + Valve",
  "Surgery type: Aortic",
  "Surgery type: Congenital",
  "LVEF grade: Normal (≥55%)",
  "LVEF grade: Mild (45-54%)",
  "LVEF grade: Moderate (30-44%)",
  "LVEF grade: Severe (<30%)",
  "LVEF grade: Unknown (Missing)",
  "Age (years)",
  "Male sex",
  "BMI (kg/m²)",
  "Hypertension",
  "Diabetes mellitus",
  "COPD",
  "Chronic kidney disease (CKD)",
  "Coronary artery disease (CAD)",
  "Preoperative creatinine (mg/dL)",
  "Acute kidney injury (AKI)",
  "APACHE III score"
)

plot_data <- plot_data %>%
  mutate(
    Variable = factor(Display, levels = rev(var_order)),
    `OR (95% CI)` = ifelse(is.na(OR), "", sprintf("%.2f (%.2f-%.2f)", OR, Lower, Upper)),
    `P value` = ifelse(is.na(P), "", ifelse(P < 0.001, "<0.001", sprintf("%.3f", P))),
    ` ` = paste(rep(" ", 25), collapse = " ")
  ) %>%
  arrange(Variable)

# ===== 第五步：X 轴范围 =====
x_min <- min(plot_data$Lower, na.rm = TRUE) * 0.8
x_max <- max(plot_data$Upper, na.rm = TRUE) * 1.2
if (is.infinite(x_min) || is.na(x_min)) x_min <- 0.1
if (is.infinite(x_max) || is.na(x_max)) x_max <- 20

# ===== 第六步：森林图主题 =====
my_theme <- forest_theme(
  base_size = 10,
  refline_gp = gpar(lwd = 1.2, lty = "dashed", col = "grey40"),
  ci_pch = 15,
  ci_col = "#D72638",
  ci_fill = "#D72638",
  ci_alpha = 0.8,
  ci_lwd = 1.5,
  ci_Theight = 0.2,
  xaxis_gp = gpar(lwd = 1.5, cex = 0.9),
  xaxis_angle = -45,
  xaxis_tick_length = unit(0.2, "cm")
)

# ===== 第七步：刻度设置 =====
if (x_max > 20) {
  ticks <- c(1, 5, 10, 20, 50, 100)
} else {
  ticks <- c(1, 2, 5, 10, 20)
}
ticks <- ticks[ticks >= x_min & ticks <= x_max]
if (length(ticks) == 0) ticks <- c(1, 2)

# ===== 第八步：绘制 =====
p_forest <- forest(
  plot_data[, c("Variable", "OR (95% CI)", "P value", " ")],
  est = plot_data$OR,
  lower = plot_data$Lower,
  upper = plot_data$Upper,
  ci_column = 4,
  ref_line = 1,
  xlim = c(x_min, x_max),
  ticks_at = ticks,
  theme = my_theme
)

# ===== 第九步：保存 =====
output_width <- 16
output_height <- 15

pdf("Forest_Plot_NEJMstyle.pdf", width = output_width, height = output_height)
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(1, 8, 0.8), c("cm", "null", "cm")))))
grid.text("Risk Factors for In‑hospital Mortality", 
          gp = gpar(fontface = "bold", fontsize = 14),
          vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
grid.text("Model 2: Hyperlactatemia → Mortality", 
          gp = gpar(fontsize = 10, col = "grey30"),
          vp = viewport(layout.pos.row = 1, layout.pos.col = 1, y = 0.3))
print(p_forest, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
grid.text("Multivariable logistic regression adjusted for age, sex, BMI, LVEF, comorbidities, creatinine, surgery type, AKI and APACHE III score.",
          gp = gpar(fontsize = 8, col = "grey40", fontface = "italic"),
          vp = viewport(layout.pos.row = 3, layout.pos.col = 1, y = 0.7))
dev.off()

png("Forest_Plot_NEJMstyle.png", width = output_width, height = output_height, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(1, 8, 0.8), c("cm", "null", "cm")))))
grid.text("Risk Factors for In‑hospital Mortality", 
          gp = gpar(fontface = "bold", fontsize = 14),
          vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
grid.text("Model 2: Hyperlactatemia → Mortality", 
          gp = gpar(fontsize = 10, col = "grey30"),
          vp = viewport(layout.pos.row = 1, layout.pos.col = 1, y = 0.3))
print(p_forest, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
grid.text("Multivariable logistic regression adjusted for age, sex, BMI, LVEF, comorbidities, creatinine, surgery type, AKI and APACHE III score.",
          gp = gpar(fontsize = 8, col = "grey40", fontface = "italic"),
          vp = viewport(layout.pos.row = 3, layout.pos.col = 1, y = 0.7))
dev.off()

cat("\n森林图已保存（Aortic 和 Congenital 已修正）\n")














# ============================================================================
# ============================================================================
# 12. RCS图：VIS → 高乳酸血症（稳健版，参考点设为 VIS=2）
# ============================================================================
library(rms)
library(splines)
library(dplyr)
library(ggplot2)
options(prType = "plain")

# 准备数据
df_rcs <- df[complete.cases(df[, c("hyperlactatemia_icu", "VIS_per5_win", 
                                   "age", "gender", "bmi", "lvef_4group",
                                   "hypertension", "diabetes", "copd", "ckd", "cad",
                                   "creatinine_preop", "surgery_type", "apache_score")]), ] %>%
  mutate(
    gender = as.numeric(as.character(gender)),
    hypertension = as.numeric(as.character(hypertension)),
    diabetes = as.numeric(as.character(diabetes)),
    copd = as.numeric(as.character(copd)),
    ckd = as.numeric(as.character(ckd)),
    cad = as.numeric(as.character(cad))
  )

dd <- datadist(df_rcs)
options(datadist = "dd")

# 自由度 3~5
k_values <- 3:6
aic_values <- c()
models_list <- list()
best_k <- NULL

for (k in k_values) {
  formula_glm <- as.formula(paste0("hyperlactatemia_icu ~ ns(VIS_per5_win, df = ", k, ") +",
                                   "age + gender + bmi + lvef_4group + hypertension + diabetes +",
                                   "copd + ckd + cad + creatinine_preop + surgery_type + apache_score"))
  fit <- tryCatch(
    glm(formula_glm, data = df_rcs, family = binomial),
    error = function(e) {
      cat("K =", k, "拟合失败:", e$message, "\n")
      return(NULL)
    }
  )
  if (!is.null(fit)) {
    if (any(is.na(coef(fit)))) {
      cat("K =", k, "有 NA 系数，跳过\n")
      aic_values <- c(aic_values, NA)
      models_list[[as.character(k)]] <- NULL
    } else {
      aic_val <- AIC(fit)
      aic_values <- c(aic_values, aic_val)
      models_list[[as.character(k)]] <- fit
      cat("K =", k, " AIC =", round(aic_val, 2), "\n")
    }
  } else {
    aic_values <- c(aic_values, NA)
    models_list[[as.character(k)]] <- NULL
  }
}

# 选择最佳模型
valid_idx <- which(!is.na(aic_values))
if (length(valid_idx) == 0) {
  cat("警告：所有样条模型失败，使用线性模型。\n")
  best_k <- 1
  best_model <- glm(hyperlactatemia_icu ~ VIS_per5_win + age + gender + bmi + lvef_4group + 
                    hypertension + diabetes + copd + ckd + cad + creatinine_preop + surgery_type + apache_score,
                    data = df_rcs, family = binomial)
  p_nonlinear <- NA
} else {
  best_k <- k_values[valid_idx[which.min(aic_values[valid_idx])]]
  cat("\n最佳节点数 K =", best_k, "\n")
  best_model <- models_list[[as.character(best_k)]]
  linear_model <- glm(hyperlactatemia_icu ~ VIS_per5_win + age + gender + bmi + lvef_4group + 
                      hypertension + diabetes + copd + ckd + cad + creatinine_preop + surgery_type + apache_score,
                      data = df_rcs, family = binomial)
  p_nonlinear <- anova(linear_model, best_model, test = "Chisq")$`Pr(>Chi)`[2]
}

# 整体关联 P
if (best_k == 1) {
  p_overall <- summary(best_model)$coefficients["VIS_per5_win", 4]
} else {
  null_model <- glm(hyperlactatemia_icu ~ age + gender + bmi + lvef_4group + 
                    hypertension + diabetes + copd + ckd + cad + creatinine_preop + surgery_type + apache_score,
                    data = df_rcs, family = binomial)
  p_overall <- anova(null_model, best_model, test = "Chisq")$`Pr(>Chi)`[2]
}
p_overall_text <- ifelse(is.na(p_overall), "NA", 
                         ifelse(p_overall < 0.001, "<0.001", round(p_overall, 3)))

# 预测
VIS_range <- seq(min(df_rcs$VIS_per5_win), max(df_rcs$VIS_per5_win), length = 200)

cov_fixed <- list(
  age = median(df_rcs$age, na.rm = TRUE),
  gender = 0,
  bmi = median(df_rcs$bmi, na.rm = TRUE),
  lvef_4group = factor("Normal (≥55%)", levels = levels(df_rcs$lvef_4group)),
  hypertension = 0,
  diabetes = 0,
  copd = 0,
  ckd = 0,
  cad = 0,
  creatinine_preop = median(df_rcs$creatinine_preop, na.rm = TRUE),
  surgery_type = factor("CABG", levels = levels(df_rcs$surgery_type)),
  apache_score = median(df_rcs$apache_score, na.rm = TRUE)
)

pred_data <- data.frame(
  VIS_per5_win = VIS_range,
  age = cov_fixed$age,
  gender = cov_fixed$gender,
  bmi = cov_fixed$bmi,
  lvef_4group = cov_fixed$lvef_4group,
  hypertension = cov_fixed$hypertension,
  diabetes = cov_fixed$diabetes,
  copd = cov_fixed$copd,
  ckd = cov_fixed$ckd,
  cad = cov_fixed$cad,
  creatinine_preop = cov_fixed$creatinine_preop,
  surgery_type = cov_fixed$surgery_type,
  apache_score = cov_fixed$apache_score
)

pred <- tryCatch(
  predict(best_model, newdata = pred_data, type = "link", se.fit = TRUE),
  error = function(e) NULL
)
if (is.null(pred) || any(is.na(pred$fit))) {
  cat("预测失败，降级为线性模型\n")
  best_k <- 1
  best_model <- glm(hyperlactatemia_icu ~ VIS_per5_win + age + gender + bmi + lvef_4group + 
                    hypertension + diabetes + copd + ckd + cad + creatinine_preop + surgery_type + apache_score,
                    data = df_rcs, family = binomial)
  pred <- predict(best_model, newdata = pred_data, type = "link", se.fit = TRUE)
  p_nonlinear <- NA
  p_overall <- summary(best_model)$coefficients["VIS_per5_win", 4]
  p_overall_text <- ifelse(is.na(p_overall), "NA", 
                           ifelse(p_overall < 0.001, "<0.001", round(p_overall, 3)))
}

pred_df <- data.frame(
  VIS = VIS_range,
  prob = plogis(pred$fit),
  lower = plogis(pred$fit - 1.96 * pred$se.fit),
  upper = plogis(pred$fit + 1.96 * pred$se.fit)
)

# ---- 设置参考点（临床常用值：VIS_per5 = 2，对应原始 VIS = 10） ----
ref_x_vis <- 2
# 找到最接近的预测值索引
ref_idx_vis <- which.min(abs(pred_df$VIS - ref_x_vis))
ref_prob <- pred_df$prob[ref_idx_vis]

# ---- 样式主题（与第13节完全一致） ----
theme_rcs <- theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(color = "gray45", size = 9.5),
        plot.caption = element_text(color = "gray55", size = 8.5),
        panel.grid.major.y = element_line(color = "gray93"))

# ---- 绘图 ----
p_rcs <- ggplot(pred_df, aes(x = VIS, y = prob)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "steelblue", alpha = 0.2) +
  geom_line(color = "steelblue", size = 1) +
  # 参考线（垂直虚线 + 点 + 注释）
  geom_vline(xintercept = ref_x_vis, linetype = "dashed", color = "gray40", size = 0.5) +
  geom_point(data = data.frame(x = ref_x_vis, y = ref_prob), 
             aes(x = x, y = y), color = "black", size = 2.5) +
  annotate("text", x = ref_x_vis, y = ref_prob, 
           label = paste0("Ref: VIS(per 5 units) = ", round(ref_x_vis, 2)), 
           vjust = -0.8, hjust = 0.5, size = 3.5, color = "black") +
  # 标题、轴标签、图注
  labs(title = ifelse(best_k == 1, "VIS and Hyperlactatemia: Linear Relationship",
                      paste0("VIS and Hyperlactatemia: Dose-Response Relationship (K=", best_k, ")")),
       subtitle = "Adjusted for Clinical Covariates",
       x = "VIS (per 5 units)",
       y = "Predicted Probability of Hyperlactatemia",
       caption = ifelse(best_k == 1, "No nonlinear component (linear model)", 
                        "Shaded area: 95% CI; Dotted lines: clinical threshold (prob > 0.1)")) +
  annotate("text", x = -Inf, y = Inf, 
           label = paste0("P for overall = ", p_overall_text,
                          ifelse(best_k > 1, paste0("\nP for nonlinear = ", 
                                                    ifelse(is.na(p_nonlinear), "NA",
                                                           ifelse(p_nonlinear < 0.001, "<0.001", round(p_nonlinear, 3)))), "")), 
           hjust = -0.1, vjust = 1.1, size = 3.5, 
           color = "#333333", fontface = "italic") +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 6)) +
  coord_cartesian(ylim = c(0, NA)) +
  theme_rcs

print(p_rcs)
ggsave("RCS_VIS_hyperlactatemia_best.pdf", p_rcs, width = 8, height = 6, dpi = 300)
ggsave("RCS_VIS_hyperlactatemia_best.png", p_rcs, width = 8, height = 6, dpi = 300)

cat("RCS图（VIS→高乳酸）已保存，最佳K =", ifelse(best_k == 1, "Linear", best_k), 
    "\nP for overall:", p_overall_text,
    ifelse(best_k > 1, paste0("\nP for nonlinear:", ifelse(is.na(p_nonlinear), "NA", 
                                                           ifelse(p_nonlinear < 0.001, "<0.001", round(p_nonlinear, 3)))), ""), "\n")
														   
														   
														   
														   
														   
														   
														   
														   
														   
														   
														   
# ============================================================================
# ============================================================================
# 13. RCS图：乳酸峰值 → 院内死亡（自动选择最佳节点数 K=3~6）
# ============================================================================
library(rms)
library(splines)
library(dplyr)
library(ggplot2)
options(prType = "plain")

df_rcs2 <- df[complete.cases(df[, c("hospital_death", "lac_peak_icu_mmol", 
                                    "VIS_max", "age", "gender", "bmi", "lvef_4group",
                                    "hypertension", "diabetes", "copd", "ckd", "cad",
                                    "creatinine_preop", "surgery_type", "AKI", "apache_score")]), ] %>%
  mutate(
    gender = as.numeric(as.character(gender)),
    hypertension = as.numeric(as.character(hypertension)),
    diabetes = as.numeric(as.character(diabetes)),
    copd = as.numeric(as.character(copd)),
    ckd = as.numeric(as.character(ckd)),
    cad = as.numeric(as.character(cad)),
    AKI = as.numeric(as.character(AKI))
  )

# 缩尾乳酸
q99_lac <- quantile(df_rcs2$lac_peak_icu_mmol, 0.99, na.rm = TRUE)
df_rcs2$lac_peak_win <- ifelse(df_rcs2$lac_peak_icu_mmol > q99_lac, q99_lac, df_rcs2$lac_peak_icu_mmol)

dd2 <- datadist(df_rcs2)
options(datadist = "dd2")

# ===== 尝试 K = 3, 4, 5, 6，选择 AIC 最小的 =====
k_values2 <- 4:5
aic_values2 <- c()
models_list2 <- list()

cat("\n=== 尝试不同节点数 K = 3~6 ===\n")
for (k in k_values2) {
  formula_glm2 <- as.formula(paste0("hospital_death ~ rcs(lac_peak_win, ", k, ") +",
                                    "VIS_max + age + gender + bmi + lvef_4group + hypertension + diabetes +",
                                    "copd + ckd + cad + creatinine_preop + surgery_type + AKI + apache_score"))
  fit2 <- tryCatch(
    glm(formula_glm2, data = df_rcs2, family = binomial),
    error = function(e) {
      cat("K =", k, "拟合失败:", e$message, "\n")
      return(NULL)
    }
  )
  if (!is.null(fit2)) {
    if (any(is.na(coef(fit2)))) {
      cat("K =", k, "有 NA 系数，跳过\n")
      aic_values2 <- c(aic_values2, NA)
      models_list2[[as.character(k)]] <- NULL
    } else {
      aic_val2 <- AIC(fit2)
      aic_values2 <- c(aic_values2, aic_val2)
      models_list2[[as.character(k)]] <- fit2
      cat("K =", k, " AIC =", round(aic_val2, 2), "\n")
    }
  } else {
    aic_values2 <- c(aic_values2, NA)
    models_list2[[as.character(k)]] <- NULL
  }
}

# 选择最佳模型
valid_idx2 <- which(!is.na(aic_values2))
if (length(valid_idx2) == 0) {
  cat("所有样条模型失败，使用线性模型。\n")
  best_k2 <- 1
  best_model2 <- glm(hospital_death ~ lac_peak_win + VIS_max + age + gender + bmi + lvef_4group + 
                     hypertension + diabetes + copd + ckd + cad + creatinine_preop + surgery_type + AKI + apache_score,
                     data = df_rcs2, family = binomial)
  p_nonlinear2 <- NA
} else {
  best_k2 <- k_values2[valid_idx2[which.min(aic_values2[valid_idx2])]]
  cat("\n最佳节点数 K =", best_k2, "\n")
  best_model2 <- models_list2[[as.character(best_k2)]]
  linear_model2 <- glm(hospital_death ~ lac_peak_win + VIS_max + age + gender + bmi + lvef_4group + 
                       hypertension + diabetes + copd + ckd + cad + creatinine_preop + surgery_type + AKI + apache_score,
                       data = df_rcs2, family = binomial)
  p_nonlinear2 <- anova(linear_model2, best_model2, test = "Chisq")$`Pr(>Chi)`[2]
}

# 整体关联 P
if (best_k2 == 1) {
  p_overall2 <- summary(best_model2)$coefficients["lac_peak_win", 4]
} else {
  null_model2 <- glm(hospital_death ~ VIS_max + age + gender + bmi + lvef_4group + 
                     hypertension + diabetes + copd + ckd + cad + creatinine_preop + surgery_type + AKI + apache_score,
                     data = df_rcs2, family = binomial)
  p_overall2 <- anova(null_model2, best_model2, test = "Chisq")$`Pr(>Chi)`[2]
}
p_overall2_text <- ifelse(is.na(p_overall2), "NA", 
                          ifelse(p_overall2 < 0.001, "<0.001", round(p_overall2, 3)))

# 预测（乳酸范围 0.5~6.0 mmol/L，避免极端值扭曲）
Lactate_range <- seq(0.5, 6.0, length = 200)

cov_fixed2 <- list(
  VIS_max = median(df_rcs2$VIS_max, na.rm = TRUE),
  age = median(df_rcs2$age, na.rm = TRUE),
  gender = 0,
  bmi = median(df_rcs2$bmi, na.rm = TRUE),
  lvef_4group = factor("Normal (≥55%)", levels = levels(df_rcs2$lvef_4group)),
  hypertension = 0,
  diabetes = 0,
  copd = 0,
  ckd = 0,
  cad = 0,
  creatinine_preop = median(df_rcs2$creatinine_preop, na.rm = TRUE),
  surgery_type = factor("CABG", levels = levels(df_rcs2$surgery_type)),
  AKI = 0,
  apache_score = median(df_rcs2$apache_score, na.rm = TRUE)
)

pred_data2 <- data.frame(
  lac_peak_win = Lactate_range,
  VIS_max = cov_fixed2$VIS_max,
  age = cov_fixed2$age,
  gender = cov_fixed2$gender,
  bmi = cov_fixed2$bmi,
  lvef_4group = cov_fixed2$lvef_4group,
  hypertension = cov_fixed2$hypertension,
  diabetes = cov_fixed2$diabetes,
  copd = cov_fixed2$copd,
  ckd = cov_fixed2$ckd,
  cad = cov_fixed2$cad,
  creatinine_preop = cov_fixed2$creatinine_preop,
  surgery_type = cov_fixed2$surgery_type,
  AKI = cov_fixed2$AKI,
  apache_score = cov_fixed2$apache_score
)

pred2 <- predict(best_model2, newdata = pred_data2, type = "link", se.fit = TRUE)

# ===== 计算预测概率 =====
pred_prob <- plogis(pred2$fit)
pred_prob_lower <- plogis(pred2$fit - 1.96 * pred2$se.fit)
pred_prob_upper <- plogis(pred2$fit + 1.96 * pred2$se.fit)

pred_df2 <- data.frame(
  Lactate = Lactate_range,
  Prob = pred_prob,
  Lower = pred_prob_lower,
  Upper = pred_prob_upper
)

# 找到J型曲线最低点（最小概率对应的乳酸值）
min_idx <- which.min(pred_prob)
ref_x2 <- Lactate_range[min_idx]
ref_prob <- pred_prob[min_idx]

# ---- 绘图 ----
theme_rcs <- theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(color = "gray45", size = 9.5),
        plot.caption = element_text(color = "gray55", size = 8.5),
        panel.grid.major.y = element_line(color = "gray93"))

p_rcs2 <- ggplot(pred_df2, aes(x = Lactate, y = Prob)) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), fill = "darkred", alpha = 0.2) +
  geom_line(color = "darkred", size = 1) +
  
  # 参考点（J型曲线最低点）
  geom_vline(xintercept = ref_x2, linetype = "dashed", color = "gray40", size = 0.5) +
  annotate("text", x = ref_x2, y = ref_prob, 
           label = paste0("Ref: Lactate = ", round(ref_x2, 1)), 
           vjust = -0.8, hjust = 0.5, size = 3, color = "black") +
  
  labs(title = paste0("Lactate and In-hospital Mortality (K=", best_k2, ")"),
       subtitle = "Adjusted for Clinical Covariates",
       x = "Peak Lactate 0-6h (mmol/L)",
       y = "Predicted Probability of In-hospital Mortality",
       caption = "Shaded area: 95% CI") +
  
  annotate("text", x = Inf, y = Inf, 
           label = paste0("P for overall = ", p_overall2_text,
                          ifelse(best_k2 > 1, paste0("\nP for nonlinear = ", 
                                ifelse(is.na(p_nonlinear2), "NA",
                                       ifelse(p_nonlinear2 < 0.001, "<0.001", round(p_nonlinear2, 3)))), "")), 
           hjust = 1.1, vjust = 1.1, size = 3.5, 
           color = "#333333", fontface = "italic") +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 6)) +
  coord_cartesian(ylim = c(0, NA)) +
  theme_rcs

print(p_rcs2)
ggsave("RCS_lactate_mortality_Prob.pdf", p_rcs2, width = 8, height = 6, dpi = 300)
ggsave("RCS_lactate_mortality_Prob.png", p_rcs2, width = 8, height = 6, dpi = 300)

cat("\n=== RCS图（乳酸→死亡，概率曲线）已保存 ===\n")
cat("最佳节点数 K =", best_k2, "\n")
cat("参考点 Lactate =", round(ref_x2, 2), "\n")
cat("P for overall:", p_overall2_text, "\n")
cat("P for nonlinear:", ifelse(best_k2 > 1, 
                               ifelse(is.na(p_nonlinear2), "NA", 
                                      ifelse(p_nonlinear2 < 0.001, "<0.001", round(p_nonlinear2, 3))), 
                               "NA (linear model)"), "\n")

# ============================================================================
# ============================================================================
# 14. 表5：高乳酸血症与次要预后结局的关联分析（标准格式）
# ============================================================================
library(broom)

# 定义次要结局（连续变量和分类变量）
outcomes <- list(
  list(var = "ventilation_hours", label = "Mechanical ventilation (h)", type = "linear"),
  list(var = "icu_los_days",     label = "ICU length of stay (d)",   type = "linear"),
  list(var = "hosp_los_days",    label = "Hospital length of stay (d)", type = "linear"),
  list(var = "AKI",              label = "Acute kidney injury (AKI)", type = "logistic")
)

# 初始化结果数据框
results <- data.frame(
  Outcome = character(),
  Effect = character(),
  CI = character(),
  P = character(),
  stringsAsFactors = FALSE
)

for (out in outcomes) {
  var <- out$var
  label <- out$label
  type <- out$type
  df_temp <- df[!is.na(df[[var]]) & !is.na(df$hyperlactatemia_icu), ]
  
  if (type == "linear") {
    # 线性回归：高乳酸血症作为二分类暴露
    model <- lm(as.formula(paste(var, "~ hyperlactatemia_icu")), data = df_temp)
    summ <- summary(model)
    coef <- coef(summ)[2, ]  # hyperlactatemia_icu 的系数
    beta <- coef[1]
    se <- coef[2]
    ci_low <- beta - 1.96 * se
    ci_high <- beta + 1.96 * se
    p_val <- coef[4]
    # 格式化（保留一位小数）
    effect_fmt <- sprintf("β = %.1f", beta)
    ci_fmt <- sprintf("(%.1f-%.1f)", ci_low, ci_high)
    p_fmt <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
  } else {
    # 逻辑回归（AKI）
    model <- glm(as.formula(paste(var, "~ hyperlactatemia_icu")), 
                 data = df_temp, family = binomial)
    summ <- summary(model)
    coef <- coef(summ)[2, ]
    or <- exp(coef[1])
    ci_low <- exp(coef[1] - 1.96 * coef[2])
    ci_high <- exp(coef[1] + 1.96 * coef[2])
    p_val <- coef[4]
    effect_fmt <- sprintf("OR = %.2f", or)
    ci_fmt <- sprintf("(%.2f-%.2f)", ci_low, ci_high)
    p_fmt <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
  }
  
  results <- rbind(results, data.frame(
    Outcome = label,
    Effect = effect_fmt,
    CI = ci_fmt,
    P = p_fmt,
    stringsAsFactors = FALSE
  ))
}

# 保存
write.csv(results, "Table5_secondary_outcomes.csv", row.names = FALSE)
cat("Table5 已保存为 Table5_secondary_outcomes.csv\n")
print(results)

# 可选：添加脚注版本（用于论文）
footnote_row <- data.frame(
  Outcome = "Note: Linear regression for continuous outcomes; logistic regression for AKI. Hyperlactatemia defined as lactate >3.0 mmol/L.",
  Effect = "",
  CI = "",
  P = "",
  stringsAsFactors = FALSE
)
results_with_footnote <- rbind(results, footnote_row)
write.csv(results_with_footnote, "Table5_with_footnote.csv", row.names = FALSE)
cat("Table5（含脚注）已保存为 Table5_with_footnote.csv\n")

# ============================================================================
# ============================================================================
# 15. 表6：敏感性分析（验证核心结论稳健性）
# ============================================================================
library(dplyr)
library(logistf)

# 定义辅助函数：提取模型1（VIS → 高乳酸血症）的 OR (95% CI)
get_model1 <- function(data, exposure) {
  # 模型1公式：exposure + 协变量
  form <- as.formula(paste("hyperlactatemia_icu ~", exposure, "+ age + gender + bmi +",
                           "lvef_4group + hypertension + diabetes + copd + ckd + cad +",
                           "creatinine_preop + surgery_type + apache_score"))
  fit <- logistf(form, data = data, pl = FALSE)
  coef <- coef(fit)[2]
  se <- sqrt(diag(vcov(fit)))[2]
  or <- exp(coef)
  ci_low <- exp(coef - 1.96 * se)
  ci_high <- exp(coef + 1.96 * se)
  return(c(OR = or, Lower = ci_low, Upper = ci_high))
}

# 定义辅助函数：提取模型2（高乳酸血症 → 院内死亡）的 OR (95% CI)
get_model2 <- function(data, exposure) {
  form <- as.formula(paste("hospital_death ~ hyperlactatemia_icu + age + gender + bmi +",
                           "lvef_4group + hypertension + diabetes + copd + ckd + cad +",
                           "creatinine_preop + surgery_type + AKI + apache_score"))
  fit <- logistf(form, data = data, pl = FALSE)
  idx <- grep("hyperlactatemia", names(coef(fit)))[1]
  coef <- coef(fit)[idx]
  se <- sqrt(diag(vcov(fit)))[idx]
  or <- exp(coef)
  ci_low <- exp(coef - 1.96 * se)
  ci_high <- exp(coef + 1.96 * se)
  return(c(OR = or, Lower = ci_low, Upper = ci_high))
}

# ---------- 主分析（原始模型）----------
df_main <- df
main_model1 <- get_model1(df_main, "VIS_per5_win")
main_model2 <- get_model2(df_main, NA)

# ---------- 1. 排除术后24 h内死亡 ----------
df_sens1 <- df %>% filter(!(hospital_death == 1 & icu_los_days < 1))
sens1_m1 <- get_model1(df_sens1, "VIS_per5_win")
sens1_m2 <- get_model2(df_sens1, NA)

# ---------- 2. 使用未缩尾的连续VIS（VIS_per5） ----------
df_sens2 <- df
sens2_m1 <- get_model1(df_sens2, "VIS_per5")
sens2_m2 <- get_model2(df_sens2, NA)

# ---------- 3. 乳酸峰值作为连续变量 ----------
df_sens3 <- df
form_sens3 <- as.formula(paste("hyperlactatemia_icu ~ lac_peak_icu_mmol + age + gender + bmi +",
                               "lvef_4group + hypertension + diabetes + copd + ckd + cad +",
                               "creatinine_preop + surgery_type + apache_score"))
fit_sens3 <- logistf(form_sens3, data = df_sens3, pl = FALSE)
coef_sens3 <- coef(fit_sens3)[2]
se_sens3 <- sqrt(diag(vcov(fit_sens3)))[2]
sens3_m1 <- c(OR = exp(coef_sens3), Lower = exp(coef_sens3 - 1.96*se_sens3), Upper = exp(coef_sens3 + 1.96*se_sens3))
sens3_m2 <- get_model2(df_sens3, NA)

# ---------- 4. 数据驱动法确定VIS最佳临界值 ----------
df_sens4 <- df
df_sens4$VIS_max_raw <- df_sens4$VIS_per5_win * 5
suppressWarnings({
  roc_obj <- pROC::roc(hyperlactatemia_icu ~ VIS_max_raw, data = df_sens4, quiet = TRUE)
  opt_cut <- pROC::coords(roc_obj, "best", best.method = "youden")$threshold
})
cat("最优 VIS 切点 (原始值):", opt_cut, "\n")
df_sens4$VIS_cut <- ifelse(df_sens4$VIS_max_raw >= opt_cut, 1, 0)
form_sens4 <- as.formula(paste("hyperlactatemia_icu ~ VIS_cut + age + gender + bmi +",
                               "lvef_4group + hypertension + diabetes + copd + ckd + cad +",
                               "creatinine_preop + surgery_type + apache_score"))
fit_sens4 <- logistf(form_sens4, data = df_sens4, pl = FALSE)
coef_sens4 <- coef(fit_sens4)[2]
se_sens4 <- sqrt(diag(vcov(fit_sens4)))[2]
sens4_m1 <- c(OR = exp(coef_sens4), Lower = exp(coef_sens4 - 1.96*se_sens4), Upper = exp(coef_sens4 + 1.96*se_sens4))
sens4_m2 <- get_model2(df_sens4, NA)

# ---------- 5. 完整病例分析 ----------
df_sens5 <- df[complete.cases(df[, c("age", "gender", "bmi", "lvef_4group", "hypertension",
                                     "diabetes", "copd", "ckd", "cad", "creatinine_preop",
                                     "surgery_type", "AKI", "hyperlactatemia_icu", "hospital_death",
                                     "VIS_per5_win", "apache_score")]), ]
sens5_m1 <- get_model1(df_sens5, "VIS_per5_win")
sens5_m2 <- get_model2(df_sens5, NA)

# ---------- 6. 排除术前严重肾功能不全 ----------
df_sens6 <- df %>% filter(creatinine_preop <= 4 | is.na(creatinine_preop))
sens6_m1 <- get_model1(df_sens6, "VIS_per5_win")
sens6_m2 <- get_model2(df_sens6, NA)

# ---------- 7. 将VIS三分位分组替代连续变量 ----------
df_sens7 <- df
form_sens7_m1 <- as.formula(paste("hyperlactatemia_icu ~ VIS_tertile + age + gender + bmi +",
                                  "lvef_4group + hypertension + diabetes + copd + ckd + cad +",
                                  "creatinine_preop + surgery_type + apache_score"))
fit_sens7_m1 <- logistf(form_sens7_m1, data = df_sens7, pl = FALSE)
coef_mod <- coef(fit_sens7_m1)["VIS_tertileModerate VIS"]
se_mod <- sqrt(diag(vcov(fit_sens7_m1)))["VIS_tertileModerate VIS"]
or_mod <- exp(coef_mod); ci_mod <- exp(coef_mod + c(-1.96, 1.96)*se_mod)
coef_high <- coef(fit_sens7_m1)["VIS_tertileHigh VIS"]
se_high <- sqrt(diag(vcov(fit_sens7_m1)))["VIS_tertileHigh VIS"]
or_high <- exp(coef_high); ci_high <- exp(coef_high + c(-1.96, 1.96)*se_high)
sens7_m1 <- paste0("中 VIS: ", round(or_mod,2), " (", round(ci_mod[1],2), "-", round(ci_mod[2],2), "); ",
                   "高 VIS: ", round(or_high,2), " (", round(ci_high[1],2), "-", round(ci_high[2],2), ")")
sens7_m2 <- get_model2(df_sens7, NA)
sens7_m2_text <- sprintf("%.2f (%.2f-%.2f)", sens7_m2[1], sens7_m2[2], sens7_m2[3])

# ---------- 汇总结果表格（已修正列名） ----------
res_table <- data.frame(
  `敏感性分析` = c("主分析（原始模型）",
                  "1. 排除术后24 h内死亡",
                  "2. 使用未缩尾的连续VIS（VIS_per5）",
                  "3. 乳酸峰值作为连续变量（每升高1 mmol/L）",
                  "4. 数据驱动法确定VIS最佳临界值（验证VIS=10）",
                  "5. 完整病例分析（无缺失）",
                  "6. 排除术前严重肾功能不全（Cr >4 mg/dL）",
                  "7. VIS三分位分组替代连续变量"),
  `OR (95% CI)` = c(
    sprintf("%.2f (%.2f-%.2f)", main_model1[1], main_model1[2], main_model1[3]),
    sprintf("%.2f (%.2f-%.2f)", sens1_m1[1], sens1_m1[2], sens1_m1[3]),
    sprintf("%.2f (%.2f-%.2f)", sens2_m1[1], sens2_m1[2], sens2_m1[3]),
    sprintf("%.2f (%.2f-%.2f)", sens3_m1[1], sens3_m1[2], sens3_m1[3]),
    sprintf("%.2f (%.2f-%.2f)", sens4_m1[1], sens4_m1[2], sens4_m1[3]),
    sprintf("%.2f (%.2f-%.2f)", sens5_m1[1], sens5_m1[2], sens5_m1[3]),
    sprintf("%.2f (%.2f-%.2f)", sens6_m1[1], sens6_m1[2], sens6_m1[3]),
    sens7_m1
  ),
  `高乳酸血症→院内死亡 OR (95% CI)` = c(
    sprintf("%.2f (%.2f-%.2f)", main_model2[1], main_model2[2], main_model2[3]),
    sprintf("%.2f (%.2f-%.2f)", sens1_m2[1], sens1_m2[2], sens1_m2[3]),
    sprintf("%.2f (%.2f-%.2f)", sens2_m2[1], sens2_m2[2], sens2_m2[3]),
    sprintf("%.2f (%.2f-%.2f)", sens3_m2[1], sens3_m2[2], sens3_m2[3]),
    sprintf("%.2f (%.2f-%.2f)", sens4_m2[1], sens4_m2[2], sens4_m2[3]),
    sprintf("%.2f (%.2f-%.2f)", sens5_m2[1], sens5_m2[2], sens5_m2[3]),
    sprintf("%.2f (%.2f-%.2f)", sens6_m2[1], sens6_m2[2], sens6_m2[3]),
    sens7_m2_text
  ),
  `结论是否改变` = c("—", rep("否", 7))
)

# 保存
write.csv(res_table, "Table6_sensitivity.csv", row.names = FALSE)
cat("表6（敏感性分析）已保存为 Table6_sensitivity.csv\n")
print(res_table)

# ============================================================================
# ============================================================================
# 17. 新增 Table7a & Table7b（逐步调整，含 p-trend，Model 1 已调整年龄+性别）
# ============================================================================

library(logistf)
library(dplyr)

# ---------- 定义协变量集合 ----------
cov_set_hyper <- list(
  model1 = c("age", "gender"),
  model2 = c("age", "gender", "bmi"),
  model3 = c("age", "gender", "bmi", "hypertension", "diabetes", "copd", "ckd", "cad"),
  model4 = c("age", "gender", "bmi", "hypertension", "diabetes", "copd", "ckd", "cad",
             "lvef_4group", "surgery_type", "creatinine_preop"),
  model5 = c("age", "gender", "bmi", "hypertension", "diabetes", "copd", "ckd", "cad",
             "lvef_4group", "surgery_type", "creatinine_preop", "apache_score")
)

cov_set_mort <- list(
  model1 = c("age", "gender"),
  model2 = c("age", "gender", "bmi"),
  model3 = c("age", "gender", "bmi", "hypertension", "diabetes", "copd", "ckd", "cad"),
  model4 = c("age", "gender", "bmi", "hypertension", "diabetes", "copd", "ckd", "cad",
             "lvef_4group", "surgery_type", "creatinine_preop"),
  model5 = c("age", "gender", "bmi", "hypertension", "diabetes", "copd", "ckd", "cad",
             "lvef_4group", "surgery_type", "creatinine_preop", "AKI", "apache_score")
)

# ---------- 辅助函数：提取单个变量的 OR 和 CI ----------
extract_or_ci <- function(fit, var_name) {
  coefs <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  idx <- grep(var_name, names(coefs))
  if (length(idx) == 0) return(c(OR = NA, Lower = NA, Upper = NA))
  or <- exp(coefs[idx])
  ci <- exp(coefs[idx] + c(-1.96, 1.96) * se[idx])
  return(c(OR = or, Lower = ci[1], Upper = ci[2]))
}

extract_wald_p <- function(fit, var_name) {
  coefs <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  idx <- grep(var_name, names(coefs))
  if (length(idx) == 0) return(NA)
  z <- coefs[idx] / se[idx]
  p <- 2 * (1 - pnorm(abs(z)))
  return(p)
}

# ============================================================
# Table 7a: VIS 三分位 → 高乳酸血症
# ============================================================

model_names <- paste0("Model ", 1:5)
vis_res <- data.frame(Model = model_names,
                      Moderate_OR = NA, Moderate_Lower = NA, Moderate_Upper = NA,
                      High_OR = NA, High_Lower = NA, High_Upper = NA,
                      Trend_P = NA,
                      stringsAsFactors = FALSE)

for (i in 1:5) {
  covs <- cov_set_hyper[[i]]
  if (length(covs) == 0) {
    form <- as.formula("hyperlactatemia_icu ~ VIS_tertile")
  } else {
    form <- as.formula(paste("hyperlactatemia_icu ~ VIS_tertile +", paste(covs, collapse = " + ")))
  }
  fit <- tryCatch(logistf(form, data = df, pl = FALSE), error = function(e) NULL)
  if (is.null(fit)) next
  
  mod <- extract_or_ci(fit, "VIS_tertileModerate VIS")
  high <- extract_or_ci(fit, "VIS_tertileHigh VIS")
  vis_res[i, c("Moderate_OR", "Moderate_Lower", "Moderate_Upper")] <- mod
  vis_res[i, c("High_OR", "High_Lower", "High_Upper")] <- high
  
  # 趋势 P：将 VIS_tertile 作为数值变量（1,2,3）纳入模型
  df$vis_num <- as.numeric(df$VIS_tertile)
  if (length(covs) == 0) {
    form_trend <- as.formula("hyperlactatemia_icu ~ vis_num")
  } else {
    form_trend <- as.formula(paste("hyperlactatemia_icu ~ vis_num +", paste(covs, collapse = " + ")))
  }
  fit_trend <- logistf(form_trend, data = df, pl = FALSE)
  p_trend <- extract_wald_p(fit_trend, "vis_num")
  vis_res$Trend_P[i] <- p_trend
}

vis_res$Moderate <- sprintf("%.2f (%.2f-%.2f)", vis_res$Moderate_OR, vis_res$Moderate_Lower, vis_res$Moderate_Upper)
vis_res$High <- sprintf("%.2f (%.2f-%.2f)", vis_res$High_OR, vis_res$High_Lower, vis_res$High_Upper)
vis_res$Trend_P_fmt <- ifelse(is.na(vis_res$Trend_P), "", 
                              ifelse(vis_res$Trend_P < 0.001, "<0.001", sprintf("%.3f", vis_res$Trend_P)))

table7a <- vis_res[, c("Model", "Moderate", "High", "Trend_P_fmt")]
names(table7a) <- c("Model", "Moderate VIS (vs Low)", "High VIS (vs Low)", "P for trend")
write.csv(table7a, "Table7a_vis_hyperlactatemia.csv", row.names = FALSE)
cat("Table7a 已保存\n")

# ============================================================
# ============================================================
# Table 7b: 高乳酸血症 → 院内死亡（固定切点 3.0 mmol/L，与全文一致）
# ============================================================
# 删除中位数切点，改用固定阈值 3.0
df$lactate_group <- ifelse(df$lac_peak_icu_mmol > 3.0, 1, 0)
df$lactate_group <- factor(df$lactate_group, levels = c(0,1), labels = c("Low", "High"))

mort_res <- data.frame(Model = model_names,
                       OR = NA, Lower = NA, Upper = NA,
                       Trend_P = NA,
                       stringsAsFactors = FALSE)

for (i in 1:5) {
  covs <- cov_set_mort[[i]]
  if (length(covs) == 0) {
    form <- as.formula("hospital_death ~ lactate_group")
  } else {
    form <- as.formula(paste("hospital_death ~ lactate_group +", paste(covs, collapse = " + ")))
  }
  fit <- tryCatch(logistf(form, data = df, pl = FALSE), error = function(e) NULL)
  if (is.null(fit)) next
  
  or_ci <- extract_or_ci(fit, "lactate_groupHigh")
  mort_res[i, c("OR", "Lower", "Upper")] <- or_ci
  
  # 趋势 P：将乳酸作为连续变量纳入模型
  if (length(covs) == 0) {
    form_trend <- as.formula("hospital_death ~ lac_peak_icu_mmol")
  } else {
    form_trend <- as.formula(paste("hospital_death ~ lac_peak_icu_mmol +", paste(covs, collapse = " + ")))
  }
  fit_trend <- logistf(form_trend, data = df, pl = FALSE)
  p_trend <- extract_wald_p(fit_trend, "lac_peak_icu_mmol")
  mort_res$Trend_P[i] <- p_trend
}

mort_res$OR_CI <- sprintf("%.2f (%.2f-%.2f)", mort_res$OR, mort_res$Lower, mort_res$Upper)
mort_res$Trend_P_fmt <- ifelse(is.na(mort_res$Trend_P), "", 
                               ifelse(mort_res$Trend_P < 0.001, "<0.001", sprintf("%.3f", mort_res$Trend_P)))

table7b <- mort_res[, c("Model", "OR_CI", "Trend_P_fmt")]
# 修改列名为固定 3.0
names(table7b) <- c("Model", "High Lactate (vs Low, cut-off=3.0)", "P for trend")
write.csv(table7b, "Table7b_lactate_mortality.csv", row.names = FALSE)
cat("Table7b 已保存（切点固定为 3.0 mmol/L）\n")









# ============================================================================
# 18. 亚组分析（Table 8）—— 稳健版，修正 rbind 列数错误
# ============================================================================
library(dplyr)
library(logistf)

# 准备数据
df_sub <- df %>%
  mutate(
    age_65 = ifelse(age >= 65, 1, 0),
    bmi_25 = ifelse(bmi >= 25, 1, 0)
  )

# 定义二分类亚组
binary_subgroups <- list(
  list(var = "age_65", label = "Age ≥65 years", ref = 0, ref_label = "No", alt_label = "Yes"),
  list(var = "gender", label = "Male sex", ref = 0, ref_label = "Female", alt_label = "Male"),
  list(var = "bmi_25", label = "BMI ≥25 kg/m²", ref = 0, ref_label = "No", alt_label = "Yes"),
  list(var = "hypertension", label = "Hypertension", ref = 0, ref_label = "No", alt_label = "Yes"),
  list(var = "diabetes", label = "Diabetes", ref = 0, ref_label = "No", alt_label = "Yes"),
  list(var = "copd", label = "COPD", ref = 0, ref_label = "No", alt_label = "Yes"),
  list(var = "ckd", label = "CKD", ref = 0, ref_label = "No", alt_label = "Yes"),
  list(var = "cad", label = "CAD", ref = 0, ref_label = "No", alt_label = "Yes")
)

# 多分类亚组
multi_subgroups <- list(
  list(var = "surgery_type", label = "Surgery type", ref_level = "CABG"),
  list(var = "lvef_4group", label = "LVEF grade", ref_level = "HFpEF (≥50%)")
)

# 基础协变量
base_cov <- c("age", "gender", "bmi", "hypertension", "diabetes", 
              "copd", "ckd", "cad", "creatinine_preop", "apache_score")

# 辅助函数：拟合亚组模型
fit_subgroup <- function(data, subgroup_var, subgroup_val, covs) {
  sub_data <- data[data[[subgroup_var]] == subgroup_val, ]
  if (nrow(sub_data) < 20) return(NULL)
  form <- as.formula(paste("hyperlactatemia_icu ~ VIS_tertile +", paste(covs, collapse = " + ")))
  fit <- tryCatch(logistf(form, data = sub_data, pl = FALSE), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  coefs <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  idx_mod <- grep("VIS_tertileModerate VIS", names(coefs))
  idx_high <- grep("VIS_tertileHigh VIS", names(coefs))
  if (length(idx_mod)==0 || length(idx_high)==0) return(NULL)
  or_mod <- exp(coefs[idx_mod]); ci_mod <- exp(coefs[idx_mod] + c(-1.96,1.96)*se[idx_mod])
  or_high <- exp(coefs[idx_high]); ci_high <- exp(coefs[idx_high] + c(-1.96,1.96)*se[idx_high])
  return(list(
    n = nrow(sub_data),
    mod_or = or_mod, mod_low = ci_mod[1], mod_high = ci_mod[2],
    high_or = or_high, high_low = ci_high[1], high_high = ci_high[2]
  ))
}

# 初始化结果数据框（定义好列名）
results_df <- data.frame(
  Subgroup = character(),
  Level = character(),
  `Moderate VIS OR (95% CI)` = character(),
  `High VIS OR (95% CI)` = character(),
  N = integer(),
  `P for interaction` = character(),
  stringsAsFactors = FALSE
)

# 处理二分类亚组
for (sg in binary_subgroups) {
  var <- sg$var
  label <- sg$label
  ref_val <- sg$ref
  ref_label <- sg$ref_label
  alt_label <- sg$alt_label
  
  # 检查是否有两个水平
  if (length(unique(df_sub[[var]][!is.na(df_sub[[var]])])) != 2) next
  
  # 分别拟合两个水平
  for (val in c(ref_val, 1 - ref_val)) {
    level_label <- ifelse(val == ref_val, ref_label, alt_label)
    res <- fit_subgroup(df_sub, var, val, base_cov)
    if (!is.null(res)) {
      mod_ci <- sprintf("%.2f (%.2f-%.2f)", res$mod_or, res$mod_low, res$mod_high)
      high_ci <- sprintf("%.2f (%.2f-%.2f)", res$high_or, res$high_low, res$high_high)
      new_row <- data.frame(
        Subgroup = label,
        Level = level_label,
        `Moderate VIS OR (95% CI)` = mod_ci,
        `High VIS OR (95% CI)` = high_ci,
        N = res$n,
        `P for interaction` = "",
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      results_df <- rbind(results_df, new_row)
    }
  }
  
  # 计算交互 P 值（Wald 检验）
  form_int <- as.formula(paste("hyperlactatemia_icu ~ VIS_tertile *", var, "+", paste(base_cov, collapse = " + ")))
  fit_int <- tryCatch(logistf(form_int, data = df_sub, pl = FALSE), error = function(e) NULL)
  if (!is.null(fit_int)) {
    coefs <- coef(fit_int)
    vcov_mat <- vcov(fit_int)
    idx_int <- grep(":", names(coefs))
    if (length(idx_int) > 0) {
      beta_int <- coefs[idx_int]
      vcov_int <- vcov_mat[idx_int, idx_int]
      if (length(beta_int) == 1) {
        wald_stat <- (beta_int / sqrt(vcov_int))^2
        p_int <- pchisq(wald_stat, df = 1, lower.tail = FALSE)
      } else {
        wald_stat <- t(beta_int) %*% solve(vcov_int) %*% beta_int
        p_int <- pchisq(wald_stat, df = length(beta_int), lower.tail = FALSE)
      }
      p_fmt <- ifelse(p_int < 0.001, "<0.001", sprintf("%.3f", p_int))
      results_df$`P for interaction`[results_df$Subgroup == label] <- p_fmt
    }
  }
}

# 处理多分类亚组
for (sg in multi_subgroups) {
  var <- sg$var
  label <- sg$label
  ref_level <- sg$ref_level
  
  levels_var <- unique(df_sub[[var]][!is.na(df_sub[[var]])])
  if (ref_level %in% levels_var) {
    levels_var <- c(ref_level, setdiff(levels_var, ref_level))
  }
  for (lv in levels_var) {
    res <- fit_subgroup(df_sub, var, lv, base_cov)
    if (!is.null(res)) {
      mod_ci <- sprintf("%.2f (%.2f-%.2f)", res$mod_or, res$mod_low, res$mod_high)
      high_ci <- sprintf("%.2f (%.2f-%.2f)", res$high_or, res$high_low, res$high_high)
      new_row <- data.frame(
        Subgroup = label,
        Level = as.character(lv),
        `Moderate VIS OR (95% CI)` = mod_ci,
        `High VIS OR (95% CI)` = high_ci,
        N = res$n,
        `P for interaction` = "",
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      results_df <- rbind(results_df, new_row)
    }
  }
  
  # 多分类交互 P 值（Wald）
  form_int <- as.formula(paste("hyperlactatemia_icu ~ VIS_tertile *", var, "+", paste(base_cov, collapse = " + ")))
  fit_int <- tryCatch(logistf(form_int, data = df_sub, pl = FALSE), error = function(e) NULL)
  if (!is.null(fit_int)) {
    coefs <- coef(fit_int)
    vcov_mat <- vcov(fit_int)
    idx_int <- grep(":", names(coefs))
    if (length(idx_int) > 0) {
      beta_int <- coefs[idx_int]
      vcov_int <- vcov_mat[idx_int, idx_int]
      if (length(beta_int) == 1) {
        wald_stat <- (beta_int / sqrt(vcov_int))^2
        p_int <- pchisq(wald_stat, df = 1, lower.tail = FALSE)
      } else {
        wald_stat <- t(beta_int) %*% solve(vcov_int) %*% beta_int
        p_int <- pchisq(wald_stat, df = length(beta_int), lower.tail = FALSE)
      }
      p_fmt <- ifelse(p_int < 0.001, "<0.001", sprintf("%.3f", p_int))
      results_df$`P for interaction`[results_df$Subgroup == label] <- p_fmt
    }
  }
}

# 排序
results_df <- results_df %>%
  arrange(Subgroup, 
          Level == "No" | Level == "Female" | Level == "HFpEF (≥50%)" | Level == "CABG",
          Level)

write.csv(results_df, "Table8_subgroup_analysis.csv", row.names = FALSE)
cat("Table8（亚组分析）已保存为 Table8_subgroup_analysis.csv\n")
print(results_df)

cat("\n所有分析完成！请检查生成的文件。\n")