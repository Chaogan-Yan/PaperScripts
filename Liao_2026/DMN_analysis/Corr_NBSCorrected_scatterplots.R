#===============================================================================
# Zero-order scatterplots of FC change vs. HAMD-17 improvement ratio
# for the two NBS-corrected peak edges.
# NOTE: This script plots RAW (unadjusted) correlations only. The covariate-
# adjusted partial correlations reported in the manuscript are computed in
# Corr_NBSCorrected_partialcorr_W4.R in the same folder.
#===============================================================================

# 1. Install and load required R packages
if (!require("readxl")) install.packages("readxl")
if (!require("ggplot2")) install.packages("ggplot2")
library(readxl)
library(ggplot2)

# 2. Set the working directory (edit to match your local path)
setwd("C:/Users/10532/Documents/phase3_TMS/DMN_Subsys/DMN_V4/Corr_HAMDratio/Corr_HAMDratio_W4")

# 3. Read the data
data_negative <- read_excel("FCchange_HAMDratio_data_W4.xlsx", sheet = "Neg")
data_positive <- read_excel("FCchange_HAMDratio_data_W4.xlsx", sheet = "Pos")

# 4. Helper: normality check and automatic choice of correlation method
#    (results are printed to the console; no plot is produced here)
auto_cor_method <- function(df, var_x = "FC_Change", var_y = "HAMD_Rate", group_name = "") {
  x <- df[[var_x]]
  # improvement ratio is stored as a proportion; convert to percent
  y <- df[[var_y]] * 100
  p_x <- shapiro.test(x)$p.value
  p_y <- shapiro.test(y)$p.value

  cat("\n=== ", group_name, " ===\n")
  cat(var_x, " Shapiro-Wilk p =", sprintf("%.4f", p_x),
      ifelse(p_x > 0.05, "(normal)", "(non-normal)"), "\n")
  cat(var_y, " Shapiro-Wilk p =", sprintf("%.4f", p_y),
      ifelse(p_y > 0.05, "(normal)", "(non-normal)"), "\n")

  method <- ifelse(p_x > 0.05 & p_y > 0.05, "pearson", "spearman")
  cat("=> Selected method:", method, "\n")

  # Print both correlation coefficients for comparison
  pearson_res <- cor.test(x, y, method = "pearson")
  spearman_res <- cor.test(x, y, method = "spearman", exact = FALSE)
  cat("\n--- Correlation coefficients ---\n")
  cat("Pearson : R =", sprintf("%.3f", pearson_res$estimate),
      ", p =", sprintf("%.4f", pearson_res$p.value), "\n")
  cat("Spearman: rho =", sprintf("%.3f", spearman_res$estimate),
      ", p =", sprintf("%.4f", spearman_res$p.value), "\n")

  return(method)
}

# 5. Select the method automatically and print the results
method_neg <- auto_cor_method(data_negative, group_name = "Negative edge (PHC_2_L - IPL_2_R)")
method_pos <- auto_cor_method(data_positive, group_name = "Positive edge (Temp_1_L - pCunPCC_3_R)")

# 6. Plotting theme (no statistical labels)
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

# 7. Draw scatterplots (no statistical labels)
plot_scatter <- function(df, title_str) {
  df$HAMD_Rate <- df$HAMD_Rate * 100  # convert proportion to percent
  p <- ggplot(df, aes(x = FC_Change, y = HAMD_Rate)) +
    geom_point(size = 3, color = "#2E86AB", shape = 21, fill = "#A23B72", stroke = 1.0) +
    geom_smooth(method = "lm", se = TRUE, color = "#F18F01", fill = "#C73E1D",
                size = 1.2, alpha = 0.3) +
    labs(x = "FC Change (Post-Pre)",
         y = "HAMD-17 Improvement Ratio (%)",
         title = title_str) +
    journal_theme
  return(p)
}

plot_negative <- plot_scatter(data_negative, "PHC_2_L - IPL_2_R")
plot_positive <- plot_scatter(data_positive, "Temp_1_L - pCunPCC_3_R")

# 8. Save the figures
ggsave("FC_HAMDratio_Negative_scatterplot.png", plot_negative,
       width = 12, height = 8, dpi = 300, units = "cm", bg = "white")
ggsave("FC_HAMDratio_Negative_scatterplot.pdf", plot_negative,
       width = 12, height = 8, dpi = 300, units = "cm")
ggsave("FC_HAMDratio_Negative_scatterplot.tif", plot_negative,
       width = 12, height = 8, dpi = 300, units = "cm")

ggsave("FC_HAMDratio_Positive_scatterplot.png", plot_positive,
       width = 12, height = 8, dpi = 300, units = "cm", bg = "white")
ggsave("FC_HAMDratio_Positive_scatterplot.pdf", plot_positive,
       width = 12, height = 8, dpi = 300, units = "cm")
ggsave("FC_HAMDratio_Positive_scatterplot.tif", plot_positive,
       width = 12, height = 8, dpi = 300, units = "cm")

cat("\n=== Done ===\n")
cat("No statistical labels are shown in the figures; see the console output for results.\n")
cat("These are zero-order correlations. Partial correlations with covariates are in\n")
cat("Corr_NBSCorrected_partialcorr_W4.R.\n")
