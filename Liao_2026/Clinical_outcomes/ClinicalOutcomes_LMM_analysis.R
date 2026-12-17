###############################################################################
# Longitudinal analysis of ALL clinical scales (9 sheets)
#
# Data : Followupweek4_data.xlsx
#         HAMD_17, MADRS, HAMA, GAF, HAMD6, PANAS_Neg, PANAS_Pos, QIDS_SR16, PHQ_9
#
# Statistical specifications (identical across all scales):
#   1) Primary model : linear mixed-effects model, REML
#                      Score ~ Time + (1 | SubjectID)
#      Overall Time effect: F test with Satterthwaite df (lmerTest::anova)
#   2) Robust inference: cluster-robust CR2 covariance (clubSandwich::vcovCR),
#                        clustered by SubjectID, applied to ALL LMM contrasts
#   3) Missing data   : no imputation; all available observations used (MAR)
#   4) Post-hoc comparisons:
#        (a) each time point vs baseline  (trt.vs.ctrl, ref = first level)
#        (b) consecutive time points      (consec: T2-T1, T3-T2, ...)
#      Bonferroni adjustment is applied WITHIN each comparison family of each scale;
#      uncorrected p values are reported alongside.
#   5) Effect size for LMM contrasts: Cohen's d = mean difference / baseline SD.
#      (Switch COHEN_D_DENOMINATOR to "previous" to reproduce the older script,
#       which divided by the SD of the preceding time point.)
#   6) Sensitivity analysis: complete-case paired t-tests on the same contrasts,
#      restricted to participants with non-missing scores at BOTH time points.
#      Cohen's dz = mean(post-pre) / sd(post-pre).
#
# Outputs (written to OUT_DIR):
#   - Longitudinal_Analysis_AllScales_Report.txt
#   - Longitudinal_Analysis_AllScales_Results.xlsx
###############################################################################

## ==================== 0. Packages ====================
pkgs <- c("readxl", "lme4", "lmerTest", "emmeans", "clubSandwich",
          "dplyr", "tidyr", "knitr", "openxlsx")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing required packages: ", paste(missing_pkgs, collapse = ", "),
       "\nInstall them with install.packages(...) before running this script.")
}
suppressPackageStartupMessages({
  library(readxl)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(clubSandwich)
  library(dplyr)
  library(tidyr)
  library(knitr)
  library(openxlsx)
})

## ==================== 1. Configuration ====================
DATA_FILE <- "C:/Users/10532/Documents/phase3_TMS/Scales_data/HAMD_MADRS/Followupweek4_data.xlsx"
OUT_DIR   <- "C:/Users/10532/Documents/phase3_TMS/Scales_data/HAMD_MADRS/LMM_Results"

# "baseline" = divide every LMM contrast by the SD at the first time point
#              (matches the written Methods paragraph).
# "previous" = divide by the SD of the earlier of the two contrasted time points
#              (behaviour of the earlier ClinicalOutcomes_all_models_analysis_refined.R).
COHEN_D_DENOMINATOR <- "baseline"

common_times <- c("Baseline", "TMS_End", "Followup1", "Followup2", "Followup3", "Followup4")
daily_times  <- c("Day0", "Day1", "Day2", "Day3", "Day4", "Day5")

# One entry per sheet in the workbook. Display names are used in the reports only.
scale_specs <- list(
  HAMD17   = list(sheet = "HAMD_17",   times = common_times, label = "HAMD-17"),
  MADRS    = list(sheet = "MADRS",     times = common_times, label = "MADRS"),
  HAMA     = list(sheet = "HAMA",      times = common_times, label = "HAMA"),
  GAF      = list(sheet = "GAF",       times = common_times, label = "GAF"),
  HAMD6    = list(sheet = "HAMD6",     times = daily_times,  label = "HAMD-6"),
  PANASneg = list(sheet = "PANAS_Neg", times = daily_times,  label = "PANAS Negative Affect"),
  PANASpos = list(sheet = "PANAS_Pos", times = daily_times,  label = "PANAS Positive Affect"),
  QIDS     = list(sheet = "QIDS_SR16", times = common_times, label = "QIDS-SR16"),
  PHQ9     = list(sheet = "PHQ_9",     times = common_times, label = "PHQ-9")
)

if (!file.exists(DATA_FILE)) stop("Data file not found: ", DATA_FILE)
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

## ==================== 2. Helper functions ====================
# p-value formatting: 4 decimals, values < .0001 shown as "<0.0001"
format_p <- function(p) {
  out <- rep("NA", length(p))
  ok  <- !is.na(p) & is.finite(p)
  out[ok & p[ok] < 1e-4] <- "<0.0001"
  out[ok & p[ok] >= 1e-4] <- sprintf("%.4f", p[ok & p[ok] >= 1e-4])
  out
}

# "TMS_End - Baseline" -> c("TMS_End", "Baseline") = c(later, earlier)
extract_pair <- function(contrast_str) {
  parts <- trimws(strsplit(as.character(contrast_str), " - ", fixed = TRUE)[[1]])
  if (length(parts) == 2L) parts else NULL
}

# Complete-case paired t-test: d = Score(comp) - Score(ref)
paired_t_test <- function(data_long, t_ref, t_comp) {
  t_ref  <- as.character(t_ref)
  t_comp <- as.character(t_comp)
  wide <- data_long %>%
    dplyr::filter(as.character(Time) %in% c(t_ref, t_comp)) %>%
    dplyr::select(SubjectID, Time, Score) %>%
    tidyr::pivot_wider(id_cols = SubjectID, names_from = Time, values_from = Score)
  empty <- list(N = 0L, mean_diff = NA_real_, ci_lower = NA_real_,
                ci_upper = NA_real_, t = NA_real_, df = NA_real_,
                p = NA_real_, cohens_dz = NA_real_)
  if (!(t_ref %in% names(wide)) || !(t_comp %in% names(wide))) return(empty)
  wide <- wide[!is.na(wide[[t_ref]]) & !is.na(wide[[t_comp]]), , drop = FALSE]
  n <- nrow(wide)
  if (n < 2L) {
    empty$N <- n
    return(empty)
  }
  d   <- wide[[t_comp]] - wide[[t_ref]]
  md  <- mean(d)
  sdd <- sd(d)
  sed <- sdd / sqrt(n)
  tv  <- md / sed
  dfv <- n - 1L
  pv  <- 2 * pt(abs(tv), dfv, lower.tail = FALSE)
  tc  <- qt(0.975, dfv)
  list(N = n, mean_diff = md,
       ci_lower = md - tc * sed, ci_upper = md + tc * sed,
       t = tv, df = dfv, p = pv,
       cohens_dz = if (is.finite(sdd) && sdd > 0) md / sdd else NA_real_)
}

# Wide sheet -> long format; Time levels follow the order given in `time_cols`.
long_format <- function(data_wide, time_cols) {
  miss <- setdiff(time_cols, names(data_wide))
  if (length(miss) > 0) stop("Missing time columns: ", paste(miss, collapse = ", "))
  data_wide %>%
    dplyr::mutate(SubjectID = trimws(as.character(SubjectID))) %>%
    dplyr::filter(!is.na(SubjectID) & nzchar(SubjectID)) %>%
    dplyr::mutate(across(all_of(time_cols), ~ as.numeric(as.character(.)))) %>%
    tidyr::pivot_longer(cols = all_of(time_cols), names_to = "Time", values_to = "Score") %>%
    dplyr::mutate(Time = factor(Time, levels = time_cols))
}

# Extract the Satterthwaite F test into a stable, named data frame.
make_anova_table <- function(model) {
  a <- as.data.frame(anova(model, ddf = "Satterthwaite"))
  num_col <- intersect(c("NumDF", "Num df", "numDF"), names(a))[1]
  den_col <- intersect(c("DenDF", "Den df", "denDF"), names(a))[1]
  f_col   <- intersect(c("F value", "Fvalue", "F"), names(a))[1]
  p_col   <- intersect(c("Pr(>F)", "p.value"), names(a))[1]
  if (any(is.na(c(num_col, den_col, f_col, p_col)))) {
    stop("Unrecognised anova() columns: ", paste(names(a), collapse = " | "))
  }
  p_raw <- as.numeric(a[[p_col]])
  data.frame(
    effect       = rownames(a),
    Num_df       = as.numeric(a[[num_col]]),
    Den_df       = as.numeric(a[[den_col]]),
    F_value      = as.numeric(a[[f_col]]),
    P_raw        = p_raw,
    P_formatted  = format_p(p_raw),
    stringsAsFactors = FALSE
  )
}

# Primary LMM contrast table (CR2 robust SE + Bonferroni + Cohen's d)
build_lmm_table <- function(contrast_obj, data_long, baseline_level) {
  # The CR2 covariance must be attached when emmeans() is constructed (see below).
  # Passing vcov. to summary() is silently ignored by summary.emmGrid().
  s <- as.data.frame(summary(contrast_obj,
                             adjust = "none", infer = c(TRUE, TRUE)))
  if (nrow(s) == 0L) return(NULL)
  lcl <- intersect(c("lower.CL", "asymp.LCL"), names(s))[1]
  ucl <- intersect(c("upper.CL", "asymp.UCL"), names(s))[1]
  raw_p  <- as.numeric(s$p.value)
  bonf_p <- p.adjust(raw_p, method = "bonferroni")
  comps  <- as.character(s$contrast)

  get_sd <- function(tp) sd(data_long$Score[data_long$Time == tp], na.rm = TRUE)
  sd_used <- vapply(comps, function(lbl) {
    pr <- extract_pair(lbl)
    if (is.null(pr)) return(NA_real_)
    tp <- if (identical(COHEN_D_DENOMINATOR, "baseline")) baseline_level else pr[2]
    get_sd(tp)
  }, numeric(1))

  data.frame(
    Comparison     = comps,
    Estimate       = round(as.numeric(s$estimate), 3),
    SE_CR2         = round(as.numeric(s$SE), 3),
    CI95_Lower     = round(as.numeric(s[[lcl]]), 3),
    CI95_Upper     = round(as.numeric(s[[ucl]]), 3),
    df_Satt        = round(as.numeric(s$df), 1),
    t_value        = round(as.numeric(s$t.ratio), 3),
    P_uncorrected  = format_p(raw_p),
    P_Bonferroni   = format_p(bonf_p),
    Cohens_d       = round(as.numeric(s$estimate) / sd_used, 3),
    SD_denominator = if (identical(COHEN_D_DENOMINATOR, "baseline")) {
      rep(baseline_level, length(comps))
    } else {
      vapply(comps, function(lbl) {
        pr <- extract_pair(lbl); if (is.null(pr)) NA_character_ else pr[2]
      }, character(1))
    },
    stringsAsFactors = FALSE
  )
}

# Sensitivity (complete-case paired t) contrast table
build_paired_table <- function(contrast_obj, data_long) {
  s <- as.data.frame(summary(contrast_obj, infer = c(FALSE, FALSE)))
  if (nrow(s) == 0L) return(NULL)
  comps <- as.character(s$contrast)
  pt_raw <- vapply(comps, function(lbl) {
    pr <- extract_pair(lbl)
    if (is.null(pr)) return(NA_real_)
    paired_t_test(data_long, pr[2], pr[1])$p
  }, numeric(1))
  pt_bonf <- p.adjust(pt_raw, method = "bonferroni")

  out <- data.frame(
    Comparison    = comps,
    N_pairs       = NA_integer_,
    Mean_diff     = NA_real_,
    CI95_Lower    = NA_real_,
    CI95_Upper    = NA_real_,
    t_value       = NA_real_,
    df            = NA_real_,
    P_uncorrected = format_p(pt_raw),
    P_Bonferroni  = format_p(pt_bonf),
    Cohens_dz     = NA_real_,
    stringsAsFactors = FALSE
  )
  for (i in seq_len(nrow(out))) {
    pr <- extract_pair(comps[i])
    if (is.null(pr)) next
    pt <- paired_t_test(data_long, pr[2], pr[1])
    out$N_pairs[i]    <- pt$N
    out$Mean_diff[i]  <- round(pt$mean_diff, 3)
    out$CI95_Lower[i] <- round(pt$ci_lower, 3)
    out$CI95_Upper[i] <- round(pt$ci_upper, 3)
    out$t_value[i]    <- round(pt$t, 3)
    out$df[i]         <- pt$df
    out$Cohens_dz[i]  <- round(pt$cohens_dz, 3)
  }
  out
}

## ==================== 3. Read data and convert to long format ====================
sheets_in_file <- readxl::excel_sheets(DATA_FILE)
unhandled <- setdiff(sheets_in_file, vapply(scale_specs, function(z) z$sheet, character(1)))
if (length(unhandled) > 0) {
  warning("Sheets present in the workbook but NOT analysed: ",
          paste(unhandled, collapse = ", "), "\n")
}

scale_list <- list()
for (nm in names(scale_specs)) {
  spec <- scale_specs[[nm]]
  w <- readxl::read_excel(DATA_FILE, sheet = spec$sheet)
  scale_list[[nm]] <- list(
    long  = long_format(w, spec$times),
    label = spec$label,
    sheet = spec$sheet,
    times = spec$times
  )
}
cat("Loaded ", length(scale_list), " scales from ", DATA_FILE, "\n\n", sep = "")

## ==================== 4. Analysis ====================
analyze_scale <- function(dat, label) {
  res <- list(
    scale = label, descriptive = NULL, anova = NULL,
    base_lmm = NULL, base_paired = NULL,
    consec_lmm = NULL, consec_paired = NULL,
    shapiro_p = NA_real_, n_subjects = NA_integer_, n_obs = NA_integer_,
    singular = NA, convergence_note = "none", error = NULL
  )
  tryCatch({
    data_long <- dat$long
    res$n_subjects <- dplyr::n_distinct(data_long$SubjectID)
    res$n_obs <- sum(!is.na(data_long$Score))

    res$descriptive <- data_long %>%
      dplyr::group_by(Time) %>%
      dplyr::summarise(N = sum(!is.na(Score)),
                       Mean = round(mean(Score, na.rm = TRUE), 2),
                       SD   = round(sd(Score, na.rm = TRUE), 2),
                       .groups = "drop") %>%
      as.data.frame()

    warns <- character(0)
    model <- withCallingHandlers(
      lmer(Score ~ Time + (1 | SubjectID), data = data_long, REML = TRUE),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    res$convergence_note <- if (length(warns) > 0) paste(unique(warns), collapse = "; ") else "none"
    res$singular <- tryCatch(isSingular(model), error = function(e) NA)

    res$anova <- make_anova_table(model)
    res$shapiro_p <- shapiro.test(residuals(model))$p.value

    # CR2 cluster-robust covariance, clustered by SubjectID (the model's
    # grouping factor). Do NOT pass a cluster vector built from the full long
    # data: lmer drops NA rows internally, so its length would not match the
    # model frame. vcovCR(model, ...) uses the model frame automatically.
    robust_vcov <- vcovCR(model, type = "CR2")

    # CR2 must be attached at emmeans() construction time. Passing
    # vcov. = robust_vcov to summary() is silently ignored (summary.emmGrid
    # has no such argument), which would leave model-based SEs instead.
    emm <- emmeans(model, ~ Time, vcov = robust_vcov, mode = "satterthwaite")
    time_levels <- levels(data_long$Time)
    ref_level <- time_levels[1]

    contrast_base  <- contrast(emm, method = "trt.vs.ctrl", ref = ref_level)
    contrast_consec <- contrast(emm, method = "consec")

    res$base_lmm      <- build_lmm_table(contrast_base, data_long, ref_level)
    res$base_paired   <- build_paired_table(contrast_base, data_long)
    res$consec_lmm    <- build_lmm_table(contrast_consec, data_long, ref_level)
    res$consec_paired <- build_paired_table(contrast_consec, data_long)
  }, error = function(e) {
    res$error <- paste("Error:", e$message)
  })
  res
}

all_results <- list()
for (nm in names(scale_list)) {
  cat("Analysing:", scale_list[[nm]]$label, "\n")
  flush.console()
  all_results[[nm]] <- analyze_scale(scale_list[[nm]], scale_list[[nm]]$label)
}
cat("\nAnalysis completed.\n\n")

## ==================== 5. TXT report ====================
report_file <- file.path(OUT_DIR, "Longitudinal_Analysis_AllScales_Report.txt")
sink(report_file, split = TRUE)
cat("=====================================================================\n")
cat("  Longitudinal clinical outcomes: ALL scales\n")
cat("  LMM (REML, Satterthwaite df) + CR2 robust SE + paired-t sensitivity\n")
cat("=====================================================================\n")
cat("Analysis time : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Data file     : ", DATA_FILE, "\n", sep = "")
cat("Scales        : ", paste(vapply(scale_list, function(z) z$label, character(1)), collapse = ", "), "\n", sep = "")
cat("\nModel / correction specifications\n")
cat("  - Primary: lmer(Score ~ Time + (1 | SubjectID), REML = TRUE)\n")
cat("  - Overall Time effect: model-based F test with Satterthwaite df (lmerTest::anova);\n")
cat("    CR2 robust inference applies to the pairwise contrasts\n")
cat("  - CR2 cluster-robust SE, cluster = SubjectID (clubSandwich), applied to all LMM contrasts\n")
cat("  - Missing data: not imputed; all available observations used (MAR)\n")
cat("  - Bonferroni: applied within each comparison family, within each scale\n")
cat("  - Cohen's d denominator: ", COHEN_D_DENOMINATOR, " time point SD\n", sep = "")
cat("  - Sensitivity: complete-case paired t-tests (both time points non-missing);\n")
cat("    Cohen's dz = mean(post - pre) / sd(post - pre)\n")
cat("  - p < 0.0001 reported as '<0.0001'\n\n")

for (nm in names(all_results)) {
  res <- all_results[[nm]]
  cat("\n\n+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++\n")
  cat("Scale: ", res$scale, "  |  sheet: ", scale_list[[nm]]$sheet,
      "  |  time points: ", paste(scale_list[[nm]]$times, collapse = ", "), "\n", sep = "")
  cat("+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++\n\n")
  if (!is.null(res$error)) {
    cat("!! Analysis failed: ", res$error, "\n", sep = "")
    next
  }

  cat("--- 1. Descriptive statistics (mean +/- SD) ---\n")
  print(knitr::kable(res$descriptive, digits = 2,
                     caption = paste(res$scale, "descriptive statistics")))
  cat("\n")

  cat("--- 2. Overall time effect (LMM F test, Satterthwaite df) ---\n")
  cat("N subjects = ", res$n_subjects, "; N observations = ", res$n_obs,
      "; singular fit = ", res$singular, "\n", sep = "")
  cat("Model notes: ", res$convergence_note, "\n", sep = "")
  print(knitr::kable(res$anova[, c("effect", "Num_df", "Den_df", "F_value", "P_formatted")],
                     caption = "Overall time effect"))
  cat("Residual normality (Shapiro-Wilk) p = ", format_p(res$shapiro_p), "\n\n", sep = "")

  cat("--- 3a. Each time point vs baseline — PRIMARY (LMM + CR2 robust SE) ---\n")
  if (!is.null(res$base_lmm)) {
    print(knitr::kable(res$base_lmm, digits = 3,
                       caption = paste0(res$scale, ": each time vs baseline [LMM]")))
  } else cat("(no valid comparisons)\n")
  cat("\n")

  cat("--- 3b. Each time point vs baseline — SENSITIVITY (complete-case paired t) ---\n")
  if (!is.null(res$base_paired)) {
    print(knitr::kable(res$base_paired, digits = 3,
                       caption = paste0(res$scale, ": each time vs baseline [paired t]")))
  } else cat("(no valid comparisons)\n")
  cat("\n")

  cat("--- 4a. Consecutive time points (post - pre) — PRIMARY (LMM + CR2 robust SE) ---\n")
  if (!is.null(res$consec_lmm)) {
    print(knitr::kable(res$consec_lmm, digits = 3,
                       caption = paste0(res$scale, ": consecutive contrasts [LMM]")))
  } else cat("(no valid comparisons)\n")
  cat("\n")

  cat("--- 4b. Consecutive time points (post - pre) — SENSITIVITY (complete-case paired t) ---\n")
  if (!is.null(res$consec_paired)) {
    print(knitr::kable(res$consec_paired, digits = 3,
                       caption = paste0(res$scale, ": consecutive contrasts [paired t]")))
  } else cat("(no valid comparisons)\n")
  cat("\n")
}

cat("\n=====================================================================\n")
cat("End of report\n")
cat("=====================================================================\n")
sink()

## ==================== 6. Excel workbook ====================
excel_file <- file.path(OUT_DIR, "Longitudinal_Analysis_AllScales_Results.xlsx")
wb <- openxlsx::createWorkbook()
bold_style  <- openxlsx::createStyle(textDecoration = "bold")
title_style <- openxlsx::createStyle(textDecoration = "bold", fontSize = 14, fgFill = "#DDEBF7")
sub_style   <- openxlsx::createStyle(textDecoration = "bold", fontSize = 11, fgFill = "#F2F2F2")

## --- Sheet: Methods ---
openxlsx::addWorksheet(wb, "Methods")
methods_lines <- data.frame(
  Item = c("Primary model", "Overall test", "Robust SE", "Missing data",
           "Post-hoc families", "Multiplicity", "Cohen's d (LMM)",
           "Sensitivity analysis", "Cohen's dz", "p-value format"),
  Specification = c(
    "lmer(Score ~ Time + (1 | SubjectID), REML = TRUE)",
    "Model-based F test for Time with Satterthwaite df (lmerTest); CR2 robust inference on pairwise contrasts",
    "CR2 cluster-robust covariance, cluster = SubjectID (clubSandwich); all LMM contrasts",
    "No imputation; all available observations used under MAR",
    "Each time vs baseline (trt.vs.ctrl); consecutive time points (consec)",
    "Bonferroni within each family, within each scale; uncorrected p also reported",
    paste0("LMM estimate / SD at the '", COHEN_D_DENOMINATOR, "' time point"),
    "Complete-case paired t-tests at both time points, same contrasts",
    "mean(post - pre) / sd(post - pre)",
    "4 decimals; values < 0.0001 shown as <0.0001"
  ),
  stringsAsFactors = FALSE
)
openxlsx::writeData(wb, "Methods", methods_lines)
openxlsx::addStyle(wb, "Methods", bold_style, rows = 1, cols = 1:2)
openxlsx::setColWidths(wb, "Methods", cols = 1:2, widths = c(24, 95))

## --- Sheet: Summary ---
openxlsx::addWorksheet(wb, "Summary")
summary_df <- do.call(rbind, lapply(names(all_results), function(nm) {
  res <- all_results[[nm]]
  if (!is.null(res$error)) {
    return(data.frame(Scale = res$scale, Sheet = scale_list[[nm]]$sheet,
                      Time_scheme = paste(scale_list[[nm]]$times, collapse = "/"),
                      N_subjects = NA_integer_, N_obs = NA_integer_,
                      Overall_F = NA_real_, Num_df = NA_real_, Den_df = NA_real_,
                      Overall_p = res$error, Shapiro_p = NA_character_,
                      Singular_fit = NA, Model_notes = NA_character_,
                      stringsAsFactors = FALSE))
  }
  data.frame(
    Scale = res$scale, Sheet = scale_list[[nm]]$sheet,
    Time_scheme = paste(scale_list[[nm]]$times, collapse = "/"),
    N_subjects = res$n_subjects, N_obs = res$n_obs,
    Overall_F = res$anova$F_value[1], Num_df = res$anova$Num_df[1],
    Den_df = res$anova$Den_df[1], Overall_p = res$anova$P_formatted[1],
    Shapiro_p = format_p(res$shapiro_p),
    Singular_fit = res$singular, Model_notes = res$convergence_note,
    stringsAsFactors = FALSE
  )
}))
openxlsx::writeData(wb, "Summary", summary_df)
openxlsx::addStyle(wb, "Summary", bold_style, rows = 1, cols = 1:ncol(summary_df))
openxlsx::setColWidths(wb, "Summary", cols = 1:ncol(summary_df), widths = "auto")

## --- Combined long tables across all scales ---
add_family <- function(tbl, nm, family, method) {
  if (is.null(tbl) || nrow(tbl) == 0L) return(NULL)
  cbind(Scale = rep(all_results[[nm]]$scale, nrow(tbl)),
        Family = rep(family, nrow(tbl)),
        Method = rep(method, nrow(tbl)), tbl, stringsAsFactors = FALSE)
}
lmm_parts <- list(); paired_parts <- list()
for (nm in names(all_results)) {
  res <- all_results[[nm]]
  if (!is.null(res$error)) next
  lmm_parts[[length(lmm_parts) + 1L]] <- add_family(res$base_lmm, nm, "vs baseline", "LMM_CR2")
  lmm_parts[[length(lmm_parts) + 1L]] <- add_family(res$consec_lmm, nm, "consecutive", "LMM_CR2")
  paired_parts[[length(paired_parts) + 1L]] <- add_family(res$base_paired, nm, "vs baseline", "paired_t")
  paired_parts[[length(paired_parts) + 1L]] <- add_family(res$consec_paired, nm, "consecutive", "paired_t")
}
lmm_all <- if (length(lmm_parts)) do.call(rbind, lmm_parts) else data.frame()
paired_all <- if (length(paired_parts)) do.call(rbind, paired_parts) else data.frame()
openxlsx::addWorksheet(wb, "AllContrasts_LMM")
openxlsx::writeData(wb, "AllContrasts_LMM", lmm_all)
openxlsx::addStyle(wb, "AllContrasts_LMM", bold_style, rows = 1, cols = 1:ncol(lmm_all))
openxlsx::setColWidths(wb, "AllContrasts_LMM", cols = 1:ncol(lmm_all), widths = "auto")
openxlsx::addWorksheet(wb, "AllContrasts_PairedT")
openxlsx::writeData(wb, "AllContrasts_PairedT", paired_all)
openxlsx::addStyle(wb, "AllContrasts_PairedT", bold_style, rows = 1, cols = 1:ncol(paired_all))
openxlsx::setColWidths(wb, "AllContrasts_PairedT", cols = 1:ncol(paired_all), widths = "auto")

## --- One sheet per scale ---
for (nm in names(all_results)) {
  res <- all_results[[nm]]
  sh <- substr(paste0(nm, "_LMM"), 1, 31)
  openxlsx::addWorksheet(wb, sh)
  r <- 1L
  openxlsx::writeData(wb, sh, paste0("Scale: ", res$scale, "  (sheet: ", scale_list[[nm]]$sheet, ")"), startRow = r)
  openxlsx::addStyle(wb, sh, title_style, rows = r, cols = 1); r <- r + 2L
  if (!is.null(res$error)) {
    openxlsx::writeData(wb, sh, paste("Analysis failed:", res$error), startRow = r)
    next
  }

  openxlsx::writeData(wb, sh, "1. Overall time effect (LMM F, Satterthwaite df)", startRow = r)
  openxlsx::addStyle(wb, sh, sub_style, rows = r, cols = 1); r <- r + 1L
  openxlsx::writeData(wb, sh, res$anova[, c("effect", "Num_df", "Den_df", "F_value", "P_raw", "P_formatted")], startRow = r)
  openxlsx::addStyle(wb, sh, bold_style, rows = r, cols = 1:6); r <- r + nrow(res$anova) + 1L
  openxlsx::writeData(wb, sh, paste0("N subjects = ", res$n_subjects, "; N observations = ", res$n_obs,
                                     "; singular fit = ", res$singular), startRow = r); r <- r + 1L
  openxlsx::writeData(wb, sh, paste0("Residual normality (Shapiro-Wilk) p = ", format_p(res$shapiro_p)), startRow = r)
  r <- r + 2L

  openxlsx::writeData(wb, sh, "2. Descriptive statistics (mean +/- SD)", startRow = r)
  openxlsx::addStyle(wb, sh, sub_style, rows = r, cols = 1); r <- r + 1L
  openxlsx::writeData(wb, sh, res$descriptive, startRow = r)
  openxlsx::addStyle(wb, sh, bold_style, rows = r, cols = 1:ncol(res$descriptive))
  r <- r + nrow(res$descriptive) + 2L

  write_block <- function(title, note, tbl) {
    openxlsx::writeData(wb, sh, title, startRow = r)
    openxlsx::addStyle(wb, sh, sub_style, rows = r, cols = 1); r <<- r + 1L
    openxlsx::writeData(wb, sh, note, startRow = r); r <<- r + 1L
    if (!is.null(tbl) && nrow(tbl) > 0L) {
      openxlsx::writeData(wb, sh, tbl, startRow = r)
      openxlsx::addStyle(wb, sh, bold_style, rows = r, cols = 1:ncol(tbl))
      r <<- r + nrow(tbl)
    }
    r <<- r + 2L
  }
  write_block("3a. Each time point vs baseline - PRIMARY (LMM + CR2 robust SE)",
              paste0("Cohen's d = LMM estimate / SD at '", COHEN_D_DENOMINATOR, "' time point"),
              res$base_lmm)
  write_block("3b. Each time point vs baseline - SENSITIVITY (complete-case paired t)",
              "Cohen's dz = mean(post - pre) / sd(post - pre)", res$base_paired)
  write_block("4a. Consecutive time points (post - pre) - PRIMARY (LMM + CR2 robust SE)",
              paste0("Cohen's d = LMM estimate / SD at '", COHEN_D_DENOMINATOR, "' time point"),
              res$consec_lmm)
  write_block("4b. Consecutive time points (post - pre) - SENSITIVITY (complete-case paired t)",
              "Cohen's dz = mean(post - pre) / sd(post - pre)", res$consec_paired)
  openxlsx::setColWidths(wb, sh, cols = 1:14, widths = "auto")
}

openxlsx::saveWorkbook(wb, excel_file, overwrite = TRUE)

cat("Results saved to:\n")
cat("  TXT report : ", report_file, "\n", sep = "")
cat("  Excel      : ", excel_file, "\n", sep = "")
