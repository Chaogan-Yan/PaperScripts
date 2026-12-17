# ============================================================
# 1. Load required packages
# ============================================================
library(readxl)
library(dplyr)
library(tidyr)
library(flextable)
library(officer)
library(ggplot2)
library(cowplot)

# ============================================================
# 2. Set input and output paths
# ============================================================
file_path <- "C:/Users/10532/Documents/phase3_TMS/Cognitive_assessments/CognitiveTasks/Phase3_SST/TMS_SST_stat.xlsx"
output_word <- file.path(dirname(file_path), "SST_three_line_table_FDR.docx")
output_plot <- file.path(dirname(file_path), "SST_violinplots.png")

# ============================================================
# 3. Define indicators
#    NOTE: "Go RT" must use the RT_mean_excl0 sheet. The earlier
#    version pointed to ACC_mean_Response (an accuracy sheet),
#    which produced the incorrect Go RT row in the supplementary table.
#    Five indicators are used for statistics; the Stop Success Rate
#    row is retained in the table but omitted from the 2x2 plot.
# ============================================================
stat_indicators <- list(
  list(sheet = "ACC",               label = "ACC"),
  list(sheet = "RT_mean_excl0",     label = "Go RT (ms)"),
  list(sheet = "ACC_mean_Stopsignal", label = "Stop Success Rate"),
  list(sheet = "SSRT_integration_ms", label = "SSRT - integration (ms)"),
  list(sheet = "SSRT_mean_ms",      label = "SSRT - mean (ms)")
)

plot_indicators <- list(
  list(sheet = "ACC",               label = "ACC"),
  list(sheet = "RT_mean_excl0",     label = "Go RT (ms)"),
  list(sheet = "SSRT_integration_ms", label = "SSRT - integration (ms)"),
  list(sheet = "SSRT_mean_ms",      label = "SSRT - mean (ms)")
)

# ============================================================
# 4. Loop through indicators and compute statistics
# ============================================================
results <- list()
long_data_all <- list()

for (ind in stat_indicators) {
  sheet <- ind$sheet
  label <- ind$label
  cat("Processing:", sheet, "\n")

  df <- read_excel(file_path, sheet = sheet)
  col_names <- names(df)

  # Match column names exactly to avoid mistakenly picking ID or other columns
  pre_col <- col_names[grep("^Pre$", col_names, ignore.case = TRUE)][1]
  post_col <- col_names[grep("^Post$", col_names, ignore.case = TRUE)][1]

  if (is.na(pre_col) || is.na(post_col)) {
    warning(paste("Skipping", sheet, ": missing Pre/Post columns"))
    next
  }

  pre <- as.numeric(df[[pre_col]])
  post <- as.numeric(df[[post_col]])
  valid <- complete.cases(pre, post)
  pre <- pre[valid]
  post <- post[valid]
  n <- length(pre)
  if (n < 3) {
    warning(paste(sheet, ": fewer than 3 valid observations, skipping"))
    next
  }

  change <- post - pre
  mean_pre <- mean(pre); sd_pre <- sd(pre)
  mean_post <- mean(post); sd_post <- sd(post)
  mean_ch <- mean(change); sd_ch <- sd(change); se_ch <- sd_ch / sqrt(n)

  # Normality of change scores
  shapiro_p <- shapiro.test(change)$p.value
  is_normal <- shapiro_p > 0.05

  # 95% CI:
  # - normal rows: t-based interval around the mean change (qt(0.975))
  # - non-normal rows: Hodges-Lehmann pseudomedian interval from wilcox.test
  if (is_normal) {
    t_crit <- qt(0.975, df = n - 1)
    ci_lower <- mean_ch - t_crit * se_ch
    ci_upper <- mean_ch + t_crit * se_ch
  } else {
    wilcox_ci <- wilcox.test(post, pre, paired = TRUE, exact = FALSE,
                             conf.int = TRUE, conf.level = 0.95)
    ci_lower <- as.numeric(wilcox_ci$conf.int[1])
    ci_upper <- as.numeric(wilcox_ci$conf.int[2])
  }

  # Paired test and effect size
  if (is_normal) {
    test_res <- t.test(post, pre, paired = TRUE)
    stat_val <- test_res$statistic
    p_raw <- test_res$p.value
    # mean(change)/SD(change) is Cohen's dz, not between-person Cohen's d
    cohen_dz <- mean_ch / sd_ch
    effect <- cohen_dz
    eff_measure <- "Cohen's dz"
    test_method <- "Paired t-test"
  } else {
    test_res <- wilcox_ci
    p_raw <- test_res$p.value
    # Derive Z from the two-tailed p value and sign it by the direction of
    # the Hodges-Lehmann estimate, so Z always agrees with p even with ties
    Z <- abs(qnorm(p_raw / 2))
    est <- as.numeric(test_res$estimate)
    if (is.na(est) || est == 0) est <- mean_ch
    if (est < 0) Z <- -Z
    stat_val <- Z
    r <- abs(Z) / sqrt(n)
    effect <- r
    eff_measure <- "r (Wilcoxon)"
    test_method <- "Wilcoxon signed-rank test"
  }

  results[[sheet]] <- data.frame(
    Scale = sheet,
    Label = label,
    N = n,
    Pre_Mean = mean_pre, Pre_SD = sd_pre,
    Post_Mean = mean_post, Post_SD = sd_post,
    Change_Mean = mean_ch, Change_SD = sd_ch,
    CI_lower = ci_lower, CI_upper = ci_upper,
    Normality_p = shapiro_p,
    Test_Method = test_method,
    Statistic = stat_val,
    P_raw = p_raw,
    Effect_Size = effect,
    Effect_Measure = eff_measure,
    stringsAsFactors = FALSE
  )

  # Long-format data for plotting (only the four plotting indicators)
  if (sheet %in% sapply(plot_indicators, function(x) x$sheet)) {
    d_long <- data.frame(
      ID = factor(seq_len(n)),
      Pre = pre,
      Post = post
    ) %>%
      pivot_longer(cols = c(Pre, Post), names_to = "Time", values_to = "Score") %>%
      mutate(
        Scale = sheet,
        Label = label,
        Time = factor(Time, levels = c("Pre", "Post"))
      )
    long_data_all[[sheet]] <- d_long
  }
}

df_results <- bind_rows(results)
long_data <- bind_rows(long_data_all)

# FDR correction: all five SST indicators treated as one family
df_results$P_FDR <- p.adjust(df_results$P_raw, method = "fdr")
df_results$Signif <- case_when(
  df_results$P_FDR < 0.0001 ~ "****",
  df_results$P_FDR < 0.001  ~ "***",
  df_results$P_FDR < 0.01   ~ "**",
  df_results$P_FDR < 0.05   ~ "*",
  TRUE                       ~ "ns"
)

# ============================================================
# 5. Generate the three-line table (all five indicators)
#    "Post-Pre (Mean +/- SD)" is always the mean/SD of raw change scores;
#    for Wilcoxon rows the CI is centered on the HL pseudomedian,
#    not on that displayed mean.
# ============================================================
df_table <- df_results %>%
  mutate(
    Baseline = paste0(round(Pre_Mean, 2), " \u00B1 ", round(Pre_SD, 2)),
    Post = paste0(round(Post_Mean, 2), " \u00B1 ", round(Post_SD, 2)),
    Change = paste0(round(Change_Mean, 2), " \u00B1 ", round(Change_SD, 2)),
    CI = paste0("[", round(CI_lower, 2), ", ", round(CI_upper, 2), "]"),
    Test_Stat = case_when(
      Test_Method == "Paired t-test" ~ paste0("t = ", round(Statistic, 2)),
      Test_Method == "Wilcoxon signed-rank test" ~ paste0("Z = ", round(Statistic, 2))
    ),
    P_val = case_when(
      P_FDR < 0.0001 ~ "<0.0001",
      P_FDR < 0.001  ~ "<0.001",
      TRUE           ~ as.character(round(P_FDR, 3))
    ),
    Effect = case_when(
      Effect_Measure == "Cohen's dz" ~ paste0("dz = ", round(Effect_Size, 2)),
      Effect_Measure == "r (Wilcoxon)" ~ paste0("r = ", round(Effect_Size, 2))
    )
  ) %>%
  dplyr::select(Label, N, Baseline, Post, Change, CI, Test_Stat, P_val, Effect)

ft <- flextable(df_table)
ft <- set_header_labels(ft,
                        Label = "Measures",
                        N = "N",
                        Baseline = "Baseline (Mean\u00B1SD)",
                        Post = "Post (Mean\u00B1SD)",
                        Change = "Post-Pre (Mean\u00B1SD)",
                        CI = "95% CI [lower, upper]",
                        Test_Stat = "Test Statistics",
                        P_val = "P value (FDR adjusted)",
                        Effect = "Effect Size"
)

# Three-line table formatting
ft <- ft %>%
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  fontsize(size = 8, part = "body") %>%
  fontsize(size = 8, part = "header") %>%
  border_remove() %>%
  border(i = 1, j = 1:9, border.top = fp_border(width = 1.5), part = "header") %>%
  border(i = 1, j = 1:9, border.bottom = fp_border(width = 0.5), part = "header") %>%
  border(i = 2:(nrow(df_table)-1), j = 1:9, border.bottom = fp_border(width = 0.5), part = "body") %>%
  border(i = nrow(df_table), j = 1:9, border.bottom = fp_border(width = 1.5), part = "body")

# Use Times New Roman when available
tryCatch({
  ft <- font(ft, fontname = "Times New Roman", part = "all")
}, error = function(e) {})

doc <- read_docx() %>%
  body_add_flextable(ft) %>%
  body_add_par("")
print(doc, target = output_word)
cat("Three-line table generated:", output_word, "\n")

# ============================================================
# 6. Violin plots for four indicators (Stop Success Rate omitted)
# ============================================================
get_y_breaks <- function(min_val, max_val) {
  range_val <- max_val - min_val
  step_candidates <- c(0.01, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
  step <- step_candidates[which.min(abs(range_val / step_candidates - 6))]
  start_break <- floor(min_val / step) * step
  end_break <- ceiling(max_val / step) * step
  seq(start_break, end_break, by = step)
}

plot_single <- function(sheet_name) {
  d <- long_data %>% filter(Scale == sheet_name)
  if (nrow(d) == 0) return(NULL)
  stat <- df_results %>% filter(Scale == sheet_name)
  if (nrow(stat) == 0) return(NULL)
  signif_label <- stat$Signif[1]
  label <- stat$Label[1]

  min_val <- min(d$Score, na.rm = TRUE)
  max_val <- max(d$Score, na.rm = TRUE)
  range_val <- max_val - min_val
  y_min <- min_val - range_val * 0.1
  y_max <- max_val + range_val * 0.2
  y_breaks <- get_y_breaks(min_val, max_val)

  y_line <- max_val + range_val * 0.08
  line_len <- range_val * 0.015
  y_star <- max_val + range_val * 0.12
  xmin <- 1; xmax <- 2; x_mid <- 1.5

  p <- ggplot(d, aes(x = Time, y = Score, fill = Time)) +
    geom_violin(width = 0.9, alpha = 0.7, adjust = 1.2, color = NA) +
    geom_boxplot(width = 0.16, outlier.shape = NA, alpha = 0.9, color = "black") +
    geom_line(aes(group = ID), color = "gray40", alpha = 0.6, linewidth = 0.8) +
    geom_point(shape = 21, size = 3.5, color = "grey30", fill = "white", alpha = 0.8,
               position = position_jitter(width = 0.04)) +
    stat_summary(fun = "mean", geom = "point", shape = 18, size = 8, color = "yellow") +
    scale_x_discrete(labels = c("Pre", "Post")) +
    scale_y_continuous(breaks = y_breaks, limits = c(y_min, y_max),
                       name = NULL, expand = c(0, 0)) +
    scale_fill_manual(values = c("#00BFC4", "#F8766D")) +
    ggtitle(label) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      axis.text.x = element_text(size = 18, face = "bold", margin = margin(t = 4)),
      axis.title.y = element_blank(),
      axis.text.y = element_text(size = 18),
      panel.border = element_rect(color = "gray90", fill = NA, linewidth = 0.5),
      plot.margin = unit(c(1.0, 0.5, 0.5, 0.5), "cm"),
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold", margin = margin(b = 8)),
      aspect.ratio = 1
    )

  # Always draw the comparison line; add stars only when significant
  p <- p +
    annotate("segment", x = xmin, xend = xmax, y = y_line, yend = y_line, linewidth = 0.6) +
    annotate("segment", x = xmin, xend = xmin, y = y_line, yend = y_line - line_len, linewidth = 0.6) +
    annotate("segment", x = xmax, xend = xmax, y = y_line, yend = y_line - line_len, linewidth = 0.6)

  if (signif_label != "ns") {
    p <- p + annotate("text", x = x_mid, y = y_star, label = signif_label,
                      size = 10, fontface = "bold")
  } else {
    p <- p + annotate("text", x = x_mid, y = y_star, label = "ns",
                      size = 6, fontface = "italic")
  }
  p + coord_cartesian(clip = "off")
}

plots <- list()
for (ind in plot_indicators) {
  p <- plot_single(ind$sheet)
  if (!is.null(p)) plots[[ind$sheet]] <- p
}

if (length(plots) == 4) {
  combined <- plot_grid(plotlist = plots, nrow = 2, ncol = 2,
                        labels = c("A", "B", "C", "D"),
                        label_size = 22, label_fontface = "bold",
                        label_x = 0, label_y = 1, hjust = -0.1, vjust = 1.5)
  ggsave(filename = output_plot, plot = combined,
         width = 16, height = 16, dpi = 300, bg = "white")
  cat("Violin plot saved:", output_plot, "\n")
} else {
  cat("Expected four subplots but got", length(plots), "; check the input sheets.\n")
}

cat("\nSST analysis complete.\n")
