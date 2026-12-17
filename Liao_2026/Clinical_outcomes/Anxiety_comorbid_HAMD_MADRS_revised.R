# ==============================================================================
# Revised script: anxiety comorbidity as a moderator of HAMD-17 and MADRS change
# Design: exploratory subgroup analysis; HAMD-17 and MADRS are two independent
# result families, so no multiplicity adjustment is applied across scales.
#
# Key conventions:
#   - sum-to-zero contrasts for Time and Comorbid, so robust Wald main effects
#     represent effects averaged over the other factor
#   - all omnibus tests use clubSandwich CR2 robust Wald HTZ F tests
#   - timewise contrasts are reported as Yes - No (revpairwise)
#   - six timepoint contrasts are Bonferroni-adjusted within each scale only
#   - p-values are formatted instead of being rounded to zero
#   - convergence, singularity, and CR2 cluster diagnostics are exported
#   - descriptive group-difference effect size is added (estimate / pooled SD)
# ==============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(clubSandwich)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
  library(patchwork)
})

# ==============================================================================
# Paths
# ==============================================================================
file_path <- "C:/Users/10532/Documents/phase3_TMS/Scales_data/HAMD_MADRS/Followupweek4_data.xlsx"
out_dir   <- "C:/Users/10532/Documents/phase3_TMS/Scales_data/HAMD_MADRS/Anxiety_Comorbid_comparisons"

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ==============================================================================
# Helpers
# ==============================================================================
format_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 0.0001, "<0.0001", sprintf("%.4f", p)))
}

# Robust joint Wald tests for model terms.
# With sum-to-zero contrasts for both factors:
#   Time        = average time effect across the two comorbidity groups
#   Comorbid    = average group difference across the six time points
#   Interaction = moderation of change trajectories by comorbidity
robust_wald_tests <- function(model, robust_vcov) {
  fe_names <- names(fixef(model))

  if (!all(c("Time1", "Comorbid1") %in% fe_names)) {
    stop("Expected sum-to-zero contrasts for Time and Comorbid.")
  }

  make_constraint <- function(pattern) {
    idx <- grep(pattern, fe_names)
    if (length(idx) == 0) stop("No fixed effect matched pattern: ", pattern)
    C <- matrix(0, nrow = length(idx), ncol = length(fe_names))
    C[cbind(seq_along(idx), idx)] <- 1
    C
  }

  patterns <- list(
    Time        = "^Time[0-9]+$",
    Comorbid    = "^Comorbid[0-9]+$",
    Interaction = "^Time[0-9]+:Comorbid[0-9]+$"
  )

  res <- lapply(names(patterns), function(nm) {
    wt <- clubSandwich::Wald_test(
      model,
      constraints = make_constraint(patterns[[nm]]),
      vcov = robust_vcov,
      test = "HTZ",
      tidy = TRUE
    )
    data.frame(
      Term       = nm,
      F          = wt$Fstat,
      df_num     = wt$df_num,
      df_denom   = wt$df_denom,
      p_value    = wt$p_val,
      p_formatted = format_p(wt$p_val),
      stringsAsFactors = FALSE
    )
  })

  bind_rows(res)
}

# Pooled observed SD at a given time point, used only for a descriptive
# standardized group difference (model contrast estimate / pooled SD).
pooled_sd_at_time <- function(data_long, time_value) {
  d <- data_long %>%
    dplyr::filter(as.character(Time) == as.character(time_value)) %>%
    group_by(Comorbid) %>%
    summarise(
      n = sum(!is.na(Score)),
      s = sd(Score, na.rm = TRUE),
      .groups = "drop"
    )

  n_yes <- d$n[d$Comorbid == "Yes"]
  n_no  <- d$n[d$Comorbid == "No"]
  s_yes <- d$s[d$Comorbid == "Yes"]
  s_no  <- d$s[d$Comorbid == "No"]

  if (length(n_yes) == 0 || length(n_no) == 0 ||
      is.na(n_yes) || is.na(n_no) || n_yes < 2 || n_no < 2) {
    return(NA_real_)
  }

  sqrt(((n_yes - 1) * s_yes^2 + (n_no - 1) * s_no^2) / (n_yes + n_no - 2))
}

# ==============================================================================
# Read and reshape data
# ==============================================================================
time_points <- c("Baseline", "TMS_End", "Followup1", "Followup2", "Followup3", "Followup4")

long_format <- function(data, scale_name) {
  data_long <- data %>%
    mutate(
      Comorbid = factor(Comorbid, levels = c("No", "Yes")),
      across(all_of(time_points), ~ as.numeric(as.character(.)))
    ) %>%
    pivot_longer(
      cols = all_of(time_points),
      names_to = "Time",
      values_to = "Score"
    ) %>%
    mutate(
      Time = factor(Time, levels = time_points),
      Scale = scale_name
    )

  # Sum-to-zero coding: main effects are averaged over the other factor.
  contrasts(data_long$Time) <- "contr.sum"
  contrasts(data_long$Comorbid) <- "contr.sum"

  data_long
}

hamd17_wide <- read_excel(file_path, sheet = "HAMD_17")
madrs_wide  <- read_excel(file_path, sheet = "MADRS")

hamd17_long <- long_format(hamd17_wide, "HAMD-17")
madrs_long  <- long_format(madrs_wide,  "MADRS")

# ==============================================================================
# Main analysis function
# ==============================================================================
analyze_group_diff <- function(data_long, scale_name, alpha_within = 0.05 / 6) {
  cat("\n========== ", scale_name, " ==========\n", sep = "")

  # ---- Descriptive statistics ----
  desc_stats <- data_long %>%
    group_by(Time, Comorbid) %>%
    summarise(
      n      = sum(!is.na(Score)),
      Mean   = mean(Score, na.rm = TRUE),
      SD     = sd(Score, na.rm = TRUE),
      SE     = SD / sqrt(n),
      Median = median(Score, na.rm = TRUE),
      Min    = min(Score, na.rm = TRUE),
      Max    = max(Score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(across(c(Mean, SD, SE, Median, Min, Max), ~ round(., 3))) %>%
    arrange(Time, Comorbid)

  # ---- LMM ----
  model <- lmer(
    Score ~ Time * Comorbid + (1 | SubjectID),
    data = data_long,
    REML = TRUE
  )

  mf <- model.frame(model)
  diag_df <- data.frame(
    Scale              = scale_name,
    Converged          = identical(model@optinfo$conv$opt, 0L) ||
                           isTRUE(model@optinfo$conv$opt == 0),
    Singular_fit       = isSingular(model),
    N_subjects_input   = n_distinct(data_long$SubjectID),
    N_observations_used = nrow(mf),
    N_clusters_CR2     = nlevels(factor(mf$SubjectID)),
    stringsAsFactors   = FALSE
  )

  vc <- as.data.frame(VarCorr(model))
  diag_df$Random_intercept_SD <- vc$sdcor[vc$grp == "SubjectID"][1]
  diag_df$Residual_SD         <- vc$sdcor[vc$grp == "Residual"][1]

  cat("Converged:", diag_df$Converged,
      "| singular:", diag_df$Singular_fit,
      "| clusters:", diag_df$N_clusters_CR2, "\n")

  # ---- CR2 cluster-robust covariance ----
  robust_vcov <- vcovCR(model, type = "CR2")

  # ---- Robust omnibus Wald F tests ----
  wald_df <- robust_wald_tests(model, robust_vcov)
  wald_df$Scale <- scale_name
  wald_df <- wald_df[, c("Scale", "Term", "F", "df_num", "df_denom",
                         "p_value", "p_formatted")]

  cat("\nCR2 robust Wald omnibus tests:\n")
  print(wald_df, row.names = FALSE)

  # ---- Estimated marginal means and timewise group contrasts ----
  emm <- emmeans(model, ~ Comorbid | Time, vcov = robust_vcov,
                 mode = "satterthwaite")
  emm_raw <- as.data.frame(emm)

  emm_df <- emm_raw %>%
    mutate(across(where(is.numeric), ~ round(., 3)))

  pw_summary <- summary(contrast(emm, method = "revpairwise", adjust = "none"))
  pw_raw <- as.data.frame(pw_summary)

  if (!"lower.CL" %in% names(pw_raw)) {
    pw_raw$lower.CL <- pw_raw$estimate - qt(0.975, pw_raw$df) * pw_raw$SE
    pw_raw$upper.CL <- pw_raw$estimate + qt(0.975, pw_raw$df) * pw_raw$SE
  }

  pooled_sd <- vapply(
    as.character(pw_raw$Time),
    function(t) pooled_sd_at_time(data_long, t),
    numeric(1)
  )

  pw <- pw_raw %>%
    mutate(
      Scale              = scale_name,
      Contrast           = "Yes - No",
      pooled_SD          = pooled_sd,
      Cohens_d           = estimate / pooled_SD,
      p_value            = p.value,
      t_ratio            = t.ratio,
      P_bonf_within      = pmin(1, p.value * 6),
      p_formatted        = format_p(p.value),
      P_bonf_within_fmt  = format_p(P_bonf_within),
      Sig_bonf_within    = ifelse(p.value < alpha_within, "Yes", "No")
    ) %>%
    select(
      Scale, Time, Contrast,
      estimate, SE, df, lower.CL, upper.CL,
      pooled_SD, Cohens_d, t_ratio,
      p_value, p_formatted,
      P_bonf_within, P_bonf_within_fmt, Sig_bonf_within
    )

  cat("\nCR2 robust timewise contrasts (Yes - No):\n")
  print(pw[, c("Time", "estimate", "SE", "lower.CL", "upper.CL",
               "p_formatted", "P_bonf_within_fmt")], row.names = FALSE)

  return(list(
    model      = model,
    diag       = diag_df,
    wald       = wald_df,
    emm_raw    = emm_raw,
    emm_df     = emm_df,
    pairwise   = pw,
    desc_stats = desc_stats
  ))
}

# ==============================================================================
# Run analyses
# ==============================================================================
res_hamd17 <- analyze_group_diff(hamd17_long, "HAMD-17")
res_madrs  <- analyze_group_diff(madrs_long,  "MADRS")

# HAMD-17 and MADRS are independent result families in this exploratory
# subgroup analysis. No multiplicity adjustment is applied across scales.
all_pairwise <- bind_rows(res_hamd17$pairwise, res_madrs$pairwise)
all_wald <- bind_rows(res_hamd17$wald, res_madrs$wald)

# ==============================================================================
# Trajectory plots (use unrounded EMMs)
# ==============================================================================
plot_group_trajectory <- function(emm_raw, scale_name,
                                  rem_line = NULL,
                                  y_breaks = seq(0, 50, by = 5),
                                  y_max = NULL) {
  dat <- emm_raw

  tcrit <- qt(0.975, dat$df)
  dat$lower.CL <- dat$emmean - tcrit * dat$SE
  dat$upper.CL <- dat$emmean + tcrit * dat$SE
  dat$Time_num <- as.numeric(factor(as.character(dat$Time),
                                    levels = time_points)) - 1

  x_labels <- c("Baseline", "TMS-End", "Week 1",
                "Week 2", "Week 3", "Week 4")

  if (is.null(y_max)) y_max <- max(dat$upper.CL, na.rm = TRUE) + 2

  p <- ggplot(dat, aes(x = Time_num, y = emmean,
                       color = Comorbid, group = Comorbid)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                  width = 0.2, linewidth = 0.8) +
    scale_x_continuous(breaks = 0:5, labels = x_labels,
                       expand = c(0.02, 0)) +
    scale_y_continuous(breaks = y_breaks, limits = c(0, y_max),
                       expand = c(0, 0)) +
    scale_color_manual(values = c("No" = "blue", "Yes" = "red"),
                       name = "Comorbid") +
    labs(x = "Assessment Point", y = paste(scale_name, "Score")) +
    theme_classic(base_size = 14) +
    theme(
      axis.line = element_line(color = "black"),
      axis.text.x = element_text(size = 10, angle = 0, hjust = 0.5),
      axis.title = element_text(face = "bold"),
      legend.position = "top"
    ) +
    coord_cartesian(clip = "off")

  if (!is.null(rem_line)) {
    p <- p + geom_hline(yintercept = rem_line, linetype = "dashed",
                        color = "gray50", linewidth = 0.8)
  }

  p
}

p_hamd17 <- plot_group_trajectory(res_hamd17$emm_raw, "HAMD-17",
                                  rem_line = 7,
                                  y_breaks = seq(0, 40, by = 5),
                                  y_max = 35)
p_madrs <- plot_group_trajectory(res_madrs$emm_raw, "MADRS",
                                 rem_line = 10,
                                 y_breaks = seq(0, 50, by = 5),
                                 y_max = 45)

ggsave(file.path(out_dir, "HAMD17_Comorbid_trajectory_exploratory.png"),
       plot = p_hamd17, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "MADRS_Comorbid_trajectory_exploratory.png"),
       plot = p_madrs, width = 7, height = 5.5, dpi = 300)

# Two-column, one-row combined figure with panel tags.
tag_style <- theme(
  plot.tag = element_text(size = 14, face = "bold",
                          colour = "#2C2C2A", hjust = 0, vjust = 1),
  plot.tag.position = c(0.02, 0.99)
)

p_hamd17_tagged <- p_hamd17 + labs(tag = "(A)") + tag_style
p_madrs_tagged  <- p_madrs  + labs(tag = "(B)") + tag_style

p_combined <- p_hamd17_tagged + p_madrs_tagged +
  plot_layout(ncol = 2, nrow = 1, widths = c(1, 1))

ggsave(file.path(out_dir, "HAMD17_MADRS_comorbid_trajectories_combined.png"),
       plot = p_combined, width = 14, height = 5.5, dpi = 300)

# ==============================================================================
# Workbook output
# ==============================================================================
wb <- createWorkbook()

add_sheet <- function(wb, sheet_name, df, title = NULL) {
  addWorksheet(wb, sheet_name)
  start_row <- 1

  if (!is.null(title)) {
    writeData(wb, sheet_name, title, startCol = 1, startRow = 1)
    addStyle(
      wb, sheet_name,
      createStyle(textDecoration = "bold", fontSize = 12,
                  fontColour = "#1F4E79"),
      rows = 1, cols = 1
    )
    start_row <- 3
  }

  writeData(wb, sheet_name, df, startRow = start_row)
  header_style <- createStyle(
    textDecoration = "bold",
    fgFill = "#D9E1F2",
    border = "TopBottomLeftRight",
    halign = "center"
  )
  addStyle(wb, sheet_name, header_style,
           rows = start_row, cols = seq_len(NCOL(df)),
           gridExpand = TRUE)
  setColWidths(wb, sheet_name, cols = seq_len(NCOL(df)), widths = "auto")
}

diag_all <- bind_rows(res_hamd17$diag, res_madrs$diag)

add_sheet(wb, "Diagnostics", diag_all,
          "Model convergence, singularity, and CR2 clustering diagnostics")

add_sheet(wb, "HAMD17_Descriptive", res_hamd17$desc_stats,
          "HAMD-17: descriptive statistics by Time x Comorbid group")
add_sheet(wb, "HAMD17_Wald_CR2", res_hamd17$wald,
          "HAMD-17: CR2 robust Wald omnibus F tests (HTZ)")
add_sheet(wb, "HAMD17_EMMeans", res_hamd17$emm_df,
          "HAMD-17: estimated marginal means (CR2 SE, Satterthwaite df)")
add_sheet(wb, "HAMD17_Timewise", res_hamd17$pairwise,
          "HAMD-17: CR2 robust contrasts, Yes - No; within-scale Bonferroni p-values")

add_sheet(wb, "MADRS_Descriptive", res_madrs$desc_stats,
          "MADRS: descriptive statistics by Time x Comorbid group")
add_sheet(wb, "MADRS_Wald_CR2", res_madrs$wald,
          "MADRS: CR2 robust Wald omnibus F tests (HTZ)")
add_sheet(wb, "MADRS_EMMeans", res_madrs$emm_df,
          "MADRS: estimated marginal means (CR2 SE, Satterthwaite df)")
add_sheet(wb, "MADRS_Timewise", res_madrs$pairwise,
          "MADRS: CR2 robust contrasts, Yes - No; within-scale Bonferroni p-values")

add_sheet(wb, "Timewise_AllScales", all_pairwise,
          "All 12 timepoint contrasts; each scale is an independent result family")

add_sheet(wb, "Overall_Summary", all_wald,
          "Robust Wald omnibus tests; no multiplicity adjustment across scales")

methods_note <- data.frame(
  Item = c(
    "Analysis status",
    "Model",
    "Omnibus tests",
    "Contrast coding",
    "Robust covariance",
    "EMMeans and contrasts",
    "Multiplicity: timewise",
    "Multiplicity: interaction",
    "Effect size",
    "Missing data",
    "Direction",
    "Comorbidity definition"
  ),
  Description = c(
    "Exploratory subgroup analysis. HAMD-17 and MADRS are treated as two independent result families; no multiplicity adjustment is applied across scales.",
    "lmer(Score ~ Time * Comorbid + (1 | SubjectID), REML = TRUE)",
    "clubSandwich::Wald_test with CR2 covariance and HTZ small-sample F; no model-based Type III F is reported.",
    "Sum-to-zero contrasts (contr.sum) are used for both Time and Comorbid. Thus, the Time main effect is the average time effect across the two comorbidity groups, the Comorbid main effect is the average group difference across all six time points, and Time:Comorbid tests moderation.",
    "clubSandwich::vcovCR(model, type = 'CR2'), clustered by SubjectID and attached when emmeans() is constructed.",
    "emmeans(~Comorbid | Time, vcov = CR2, mode = 'satterthwaite'); pairwise contrasts use method = 'revpairwise'.",
    "Six timepoint contrasts per scale are Bonferroni-adjusted within that scale only (alpha = 0.05/6). No cross-scale adjustment is applied.",
    "The Time:Comorbid interaction p-value is reported unadjusted within each scale; the two scales are independent result families.",
    "Cohens_d = model contrast estimate / pooled observed SD at that time point; descriptive, not a robust standardized effect.",
    "No imputation. lmer uses all available observations under a missing-at-random assumption.",
    "All timewise contrasts are Yes - No; positive values mean the comorbid group has higher symptom scores.",
    "The definition of anxiety comorbidity must be documented from the study protocol; it is not encoded in the analysis workbook."
  ),
  stringsAsFactors = FALSE
)
add_sheet(wb, "Methods_Note", methods_note, "Methods and reporting conventions")

xlsx_path <- file.path(out_dir, "Comorbid_comparison_results_exploratory_sumcontrasts.xlsx")
saveWorkbook(wb, xlsx_path, overwrite = TRUE)
cat("\nExcel results saved to:", xlsx_path, "\n")

# ==============================================================================
# Console summary
# ==============================================================================
cat("\n========== FINAL SUMMARY ==========\n")

cat("\nRobust Wald omnibus tests:\n")
print(all_wald[, c("Scale", "Term", "F", "df_num", "df_denom",
                   "p_formatted")],
      row.names = FALSE)

cat("\nTimepoint contrasts significant after within-scale Bonferroni:\n")
sig_bonf <- all_pairwise[all_pairwise$Sig_bonf_within == "Yes", ]
if (nrow(sig_bonf) > 0) {
  print(sig_bonf[, c("Scale", "Time", "Contrast", "estimate",
                     "lower.CL", "upper.CL", "p_formatted",
                     "P_bonf_within_fmt")], row.names = FALSE)
} else {
  cat("None.\n")
}
