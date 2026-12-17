# ============================================================
# 1. Load required packages
# ============================================================
library(readxl)
library(dplyr)
library(tidyr)
library(openxlsx)
library(effsize)

# ============================================================
# 2. Set file paths (modify according to the actual path)
# ============================================================
file_path <- "C:/Users/10532/Documents/phase3_TMS/manuscript/261125/Codes/Phase3_allscales_prepost_data.xlsx"
output_path <- file.path(dirname(file_path), "Phase3_allscales_stats_report.xlsx")

# ============================================================
# 3. Define scale families (for family-wise FDR correction)
# ============================================================
# Manually defined fixed families (including the RSES total scale)
family_groups <- list(
  depression  = c("HAMD-17", "MADRS", "PHQ-9", "QIDS-SR16"),
  anxiety     = c("HAMA", "GAD-7", "SAS"),
  functioning = c("GAF", "WSAS"),
  RSES        = "RSES",   # Rosenberg Self-Esteem Scale (total scale)
  # Table S4 grouping: CFQ and AAQ-II form one "cognitive flexibility" family;
  # GSES (general self-efficacy) is analysed as an independent family.
  cognitive_flexibility  = c("CFQ", "AAQ_II"),
  general_self_efficacy  = "GSES",
  # The following families will be filled automatically by prefix
  POMS = NULL,
  RESE = NULL,   # Regulation of Emotional Self-Efficacy Scale (sheets starting with RESE_)
  PSS  = NULL,
  RRS  = NULL,
  TAS  = NULL,
  MAIA = NULL,
  ACS  = NULL
)

# No measures are left in the uncorrected "Single" group: CFQ/AAQ-II and GSES
# are now explicit families above, matching Table S4 of the supplementary material.
# A global Bonferroni correction is still computed for all scales.

# ============================================================
# 4. Retrieve all sheet names and classify them by prefix
# ============================================================
all_sheets <- excel_sheets(file_path)

for (s in all_sheets) {
  if (grepl("^POMS_", s)) family_groups[["POMS"]] <- c(family_groups[["POMS"]], s)
  else if (grepl("^RESE_", s)) family_groups[["RESE"]] <- c(family_groups[["RESE"]], s)
  else if (grepl("^PSS_", s)) family_groups[["PSS"]] <- c(family_groups[["PSS"]], s)
  else if (grepl("^RRS_", s)) family_groups[["RRS"]] <- c(family_groups[["RRS"]], s)
  else if (grepl("^TAS_", s)) family_groups[["TAS"]] <- c(family_groups[["TAS"]], s)
  else if (grepl("^MAIA_", s)) family_groups[["MAIA"]] <- c(family_groups[["MAIA"]], s)
  else if (grepl("^ACS_", s)) family_groups[["ACS"]] <- c(family_groups[["ACS"]], s)
}

# ============================================================
# 5. Initialize the results list and loop through each sheet
# ============================================================
results <- list()

for (sheet in all_sheets) {
  cat("Processing:", sheet, "\n")

  df <- read_excel(file_path, sheet = sheet)

  # Find Pre and Post columns (case-insensitive)
  col_names <- names(df)
  pre_col <- col_names[grepl("Pre", col_names, ignore.case = TRUE)][1]
  post_col <- col_names[grepl("Post", col_names, ignore.case = TRUE)][1]

  if (is.na(pre_col) || is.na(post_col)) {
    warning(paste("Sheet", sheet, "is missing Pre or Post column; skipped"))
    next
  }

  pre <- as.numeric(df[[pre_col]])
  post <- as.numeric(df[[post_col]])

  # Pairwise deletion of missing values
  valid <- complete.cases(pre, post)
  pre <- pre[valid]
  post <- post[valid]
  n <- length(pre)

  if (n < 3) {
    warning(paste(sheet, "has fewer than 3 valid cases; skipped"))
    next
  }

  change <- post - pre

  # ---- Descriptive statistics ----
  mean_pre <- mean(pre); sd_pre <- sd(pre); se_pre <- sd_pre / sqrt(n)
  mean_post <- mean(post); sd_post <- sd(post); se_post <- sd_post / sqrt(n)
  mean_ch <- mean(change); sd_ch <- sd(change); se_ch <- sd_ch / sqrt(n)

  # ---- Normality test ----
  shapiro_res <- shapiro.test(change)
  shapiro_W <- shapiro_res$statistic
  norm_p <- shapiro_res$p.value
  is_normal <- norm_p > 0.05

  # ---- 95% CI, paired tests, and effect sizes ----
  if (is_normal) {
    test_res <- t.test(post, pre, paired = TRUE)
    stat_val <- as.numeric(test_res$statistic)
    p_raw <- test_res$p.value
    # t-based CI centered on the mean change
    t_crit <- qt(0.975, df = n - 1)
    ci_lower <- mean_ch - t_crit * se_ch
    ci_upper <- mean_ch + t_crit * se_ch
    cohen_dz <- mean_ch / sd_ch
    effect_size <- cohen_dz
    effect_measure <- "Cohen's dz"
    test_method <- "Paired t-test"
  } else {
    test_res <- wilcox.test(post, pre, paired = TRUE, exact = FALSE,
                            conf.int = TRUE, conf.level = 0.95)
    p_raw <- test_res$p.value
    # Hodges-Lehmann pseudomedian interval (centered on the pseudomedian)
    ci_lower <- as.numeric(test_res$conf.int[1])
    ci_upper <- as.numeric(test_res$conf.int[2])
    # Z derived from the two-tailed p value; sign follows the direction of change
    Z <- abs(qnorm(p_raw / 2))
    hl_est <- as.numeric(test_res$estimate)
    if (is.na(hl_est)) hl_est <- mean_ch
    if (hl_est < 0) Z <- -Z
    stat_val <- Z
    r <- abs(Z) / sqrt(n)
    effect_size <- r
    effect_measure <- "r (Wilcoxon)"
    test_method <- "Wilcoxon signed-rank test"
  }

  # ---- Store results ----
  results[[sheet]] <- data.frame(
    Scale = sheet,
    N = n,
    Pre_Mean = mean_pre, Pre_SD = sd_pre, Pre_SE = se_pre,
    Post_Mean = mean_post, Post_SD = sd_post, Post_SE = se_post,
    Change_Mean = mean_ch, Change_SD = sd_ch, Change_SE = se_ch,
    Change_CI_lower = ci_lower, Change_CI_upper = ci_upper,
    Normality_W = shapiro_W,
    Normality_p = norm_p,
    Is_Normal = is_normal,
    Test_Method = test_method,
    Statistic = stat_val,
    P_raw = p_raw,
    Effect_Size = effect_size,
    Effect_Measure = effect_measure,
    stringsAsFactors = FALSE
  )
}

df_results <- bind_rows(results)

# ============================================================
# 6. Assign families and apply corrections
# ============================================================
df_results$Family <- NA

# First match the manually defined families
for (f in names(family_groups)) {
  members <- family_groups[[f]]
  if (!is.null(members)) {
    df_results$Family[df_results$Scale %in% members] <- f
  }
}
# Label all remaining scales as Single
df_results$Family[is.na(df_results$Family)] <- "Single"

# ---- FDR (within each Family; no correction for Single) ----
df_results$P_FDR <- NA
unique_families <- unique(df_results$Family[df_results$Family != "Single"])
for (fam in unique_families) {
  idx <- which(df_results$Family == fam)
  df_results$P_FDR[idx] <- p.adjust(df_results$P_raw[idx], method = "fdr")
}

# ---- Global Bonferroni correction ----
df_results$P_Bonferroni <- p.adjust(df_results$P_raw, method = "bonferroni")

# ---- Significance flags ----
df_results$Sig_raw <- df_results$P_raw < 0.05
df_results$Sig_FDR <- ifelse(is.na(df_results$P_FDR), NA, df_results$P_FDR < 0.05)
df_results$Sig_Bonferroni <- df_results$P_Bonferroni < 0.05

# ============================================================
# 7. Reorder columns and prepare output
# ============================================================
df_final <- df_results %>%
  select(Scale, Family, N,
         Pre_Mean, Pre_SD, Pre_SE,
         Post_Mean, Post_SD, Post_SE,
         Change_Mean, Change_SD, Change_SE,
         Change_CI_lower, Change_CI_upper,
         Normality_W, Normality_p, Is_Normal,
         Test_Method, Statistic, P_raw,
         P_FDR, P_Bonferroni,
         Sig_raw, Sig_FDR, Sig_Bonferroni,
         Effect_Size, Effect_Measure)

# ============================================================
# 8. Write to Excel
# ============================================================
wb <- createWorkbook()
addWorksheet(wb, "All_Scales")
writeData(wb, "All_Scales", df_final)

info <- data.frame(
  Note = c(
    "Change = Post - Pre",
    "95% CI: t-based around the mean change for normal outcomes; Hodges-Lehmann pseudomedian interval for non-normal outcomes",
    "Effect size: Cohen's dz for paired t-test, r for Wilcoxon",
    "Wilcoxon Z derived from the two-tailed p value, signed by the direction of change",
    "FDR correction applied within each 'Family' group (except 'Single')",
    "Bonferroni correction applied across all scales",
    "Sig_* indicates p < 0.05",
    "Families: depression, anxiety, functioning, cognitive_flexibility (CFQ, AAQ-II), RESE, PSS, RRS, TAS, MAIA, ACS, RSES, general_self_efficacy (GSES)"
  )
)
addWorksheet(wb, "Info")
writeData(wb, "Info", info)

saveWorkbook(wb, output_path, overwrite = TRUE)

cat("Analysis complete! Results saved to:", output_path, "\n")
