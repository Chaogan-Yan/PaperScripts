#===============================================================================
# Partial correlations between DMN FC change and HAMD-17 improvement ratio
# for the two NBS-corrected peak edges (Week 4).
#
# Methods implemented here:
#   - FC change = post-treatment minus baseline Fisher-z connectivity
#   - HAMD-17 improvement ratio = (baseline - Week 4) / baseline * 100
#     (the workbook stores the ratio as a proportion; it is multiplied by 100)
#   - Pearson partial correlation controlling for age, sex, education years,
#     and baseline resting motor threshold (RMT)
#   - n = 28 participants with complete baseline and Week 4 data
#
# NOTE: Edge selection, the edge-forming threshold, permutations and component-
# level FWER correction are performed upstream in the NBS analysis. This script
# quantifies and plots the two peak edges already selected by that analysis.
#===============================================================================

# 1. Load required packages
if (!require("readxl")) install.packages("readxl")
if (!require("ggplot2")) install.packages("ggplot2")
library(readxl)
library(ggplot2)

# 2. Paths
data_file <- "C:/Users/10532/Documents/phase3_TMS/DMN_Subsys/DMN_V4/Corr_HAMDratio/Corr_HAMDratio_W4/FCchange_HAMDratio_data_W4.xlsx"
out_dir <- "C:/Users/10532/Documents/phase3_TMS/manuscript/261125/Codes/Corr_HAMDratio_W4"

edges <- list(
  list(sheet = "Neg", name = "PHC_2_L(DMN-MTL) - IPL_2_R(DMN-Core)"),
  list(sheet = "Pos", name = "Temp_1_L(DMN-DMPFC) - pCunPCC_3_R(DMN-Core)")
)
cov_names <- c("Sex", "Age", "Education", "RMT")

# 3. Plotting theme
journal_theme <- theme_bw() +
  theme(
    axis.title.x = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 8)),
    axis.title.y = element_text(size = 11, face = "bold", color = "black", margin = margin(r = 8)),
    axis.text.x  = element_text(size = 10, color = "black"),
    axis.text.y  = element_text(size = 10, color = "black"),
    plot.title   = element_text(size = 12, face = "bold", hjust = 0.5, margin = margin(b = 6)),
    panel.grid.major = element_line(size = 0.5, color = "gray80"),
    panel.grid.minor = element_line(size = 0.3, color = "gray90"),
    panel.border = element_rect(size = 1.0, color = "black"),
    axis.line    = element_line(size = 1.0, color = "black"),
    legend.position = "none"
  )

# 4. Analyse one edge: Pearson partial correlation via residualization
analyse_edge <- function(sheet, edge_name) {
  d <- read_excel(data_file, sheet = sheet)
  d <- na.omit(d)
  n <- nrow(d)

  x <- d$FC_Change
  y_prop <- d$HAMD_Rate
  y <- y_prop * 100  # convert proportion to percent

  # Regress both variables on the covariates; the correlation of the
  # residuals is the Pearson partial correlation.
  fit_x <- lm(FC_Change ~ Sex + Age + Education + RMT, data = d)
  fit_y <- lm(HAMD_Rate ~ Sex + Age + Education + RMT, data = d)
  resid_x <- residuals(fit_x)
  resid_y <- residuals(fit_y) * 100

  r <- cor(resid_x, resid_y)
  df <- n - 2 - length(cov_names)
  t_val <- r * sqrt(df / (1 - r^2))
  p_val <- 2 * pt(-abs(t_val), df)

  # Zero-order correlations for comparison
  zero_p <- cor.test(x, y, method = "pearson")
  rank_p <- cor.test(x, y, method = "spearman", exact = FALSE)

  # Informational normality tests (partial-correlation inference assumes
  # approximate multivariate normality)
  sw_x <- shapiro.test(x)$p.value
  sw_y <- shapiro.test(y)$p.value

  cat("\n=== ", edge_name, " ===\n")
  cat("N =", n, ", covariates:", paste(cov_names, collapse = ", "), "\n")
  cat("Partial r =", sprintf("%.4f", r), ", df =", df,
      ", t =", sprintf("%.3f", t_val),
      ", p =", ifelse(p_val < 0.0001, "< 0.0001", sprintf("%.4f", p_val)), "\n")
  cat("Zero-order Pearson r =", sprintf("%.4f", zero_p$estimate),
      ", p =", sprintf("%.4f", zero_p$p.value), "\n")
  cat("Spearman rho =", sprintf("%.4f", rank_p$estimate),
      ", p =", sprintf("%.4f", rank_p$p.value), "\n")
  cat("Shapiro-Wilk p: FC change =", sprintf("%.4f", sw_x),
      ", improvement ratio =", sprintf("%.4f", sw_y), "\n")

  # Partial-regression residual plot
  x_lim <- max(abs(resid_x)) * 1.1
  y_lim <- max(abs(resid_y)) * 1.1
  r_txt <- sprintf("%.2f", r)
  p_txt <- ifelse(p_val < 0.0001, "< 0.0001", sprintf("%.3f", p_val))
  label_expr <- paste0("italic(r) == ", r_txt, " ~ ',' ~ italic(p) == ", p_txt)

  p <- ggplot(data.frame(resid_x, resid_y), aes(x = resid_x, y = resid_y)) +
    geom_point(size = 3, color = "#2E86AB", shape = 21, fill = "#A23B72", stroke = 1.0) +
    geom_smooth(method = "lm", se = TRUE, color = "#F18F01", fill = "#C73E1D",
                size = 1.2, alpha = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", size = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.6) +
    coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim)) +
    labs(x = "FC Change (adjusted)",
         y = "HAMD-17 Improvement Ratio (%) (adjusted)",
         title = edge_name) +
    journal_theme +
    annotate("text",
             x = x_lim * 0.76, y = y_lim * 0.90,
             label = label_expr, parse = TRUE,
             size = 4, color = "black", hjust = 1, vjust = 1)

  tag <- ifelse(sheet == "Neg", "Negative", "Positive")
  ggsave(file.path(out_dir, paste0("Partial_corr_", tag, "_residualplot_W4.png")), p,
         width = 14, height = 10, dpi = 300, units = "cm", bg = "white")
  ggsave(file.path(out_dir, paste0("Partial_corr_", tag, "_residualplot_W4.pdf")), p,
         width = 14, height = 10, dpi = 300, units = "cm")

  data.frame(
    Edge = edge_name, Sheet = sheet, N = n,
    Partial_r = r, df = df, t = t_val, p = p_val,
    ZeroOrder_r = as.numeric(zero_p$estimate), ZeroOrder_p = zero_p$p.value,
    Spearman_rho = as.numeric(rank_p$estimate), Spearman_p = rank_p$p.value,
    Shapiro_FC_p = sw_x, Shapiro_HAMD_p = sw_y
  )
}

# 5. Run both edges and save a results table
results <- do.call(rbind, lapply(edges, function(e) analyse_edge(e$sheet, e$name)))
write.csv(results, file.path(out_dir, "partial_corr_results_W4.csv"),
          row.names = FALSE)

cat("\n=== Summary ===\n")
print(results[, c("Edge", "N", "Partial_r", "df", "t", "p")], row.names = FALSE)
cat("\nResults saved to:", file.path(out_dir, "partial_corr_results_W4.csv"), "\n")
cat("Analysis complete.\n")
