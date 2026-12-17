# ============================================================
# Partial correlation between FC change and HAMD-17 improvement
# ratio (with covariates), plus partial-regression residual plot.
# Data file: FCchange_HAMDratio_data_W4.xlsx
# NOTE: HAMD_Rate is stored as a proportion; the manuscript reports
#       (baseline - Week 4) / baseline * 100.
# ============================================================

# 1. Install and load required R packages
if (!require("readxl")) install.packages("readxl")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("ppcor")) install.packages("ppcor")
library(readxl)
library(ggplot2)
library(ppcor)

# 2. Set the working directory (edit to match your local path)
setwd("C:/Users/10532/Documents/phase3_TMS/DMN_Subsys/DMN_V4/Corr_HAMDratio/Corr_HAMDratio_W4")

# 3. Read the data
data <- read_excel("FCchange_HAMDratio_data_W4.xlsx", sheet = "Pos")
cat("Column names:\n")
print(colnames(data))

# Check for missing values
if (any(is.na(data))) {
  cat("Warning: missing values found; rows with NA will be removed.\n")
  data <- na.omit(data)
}
cat("Valid sample size:", nrow(data), "\n")

# 4. Define variables
FC <- data$FC_Change
HAMD <- data$HAMD_Rate
covariates <- data[, c("Sex", "Age", "Education", "RMT")]

# 5. Normality tests (on raw variables)
cat("\n=== Normality tests (Shapiro-Wilk) ===\n")
p_FC <- shapiro.test(FC)$p.value
p_HAMD <- shapiro.test(HAMD)$p.value
cat("FC_Change  p =", sprintf("%.4f", p_FC), ifelse(p_FC > 0.05, "(normal)", "(non-normal)"), "\n")
cat("HAMD_Rate  p =", sprintf("%.4f", p_HAMD), ifelse(p_HAMD > 0.05, "(normal)", "(non-normal)"), "\n")

# 6. Pearson partial correlation controlling for all covariates
cov_matrix <- as.matrix(covariates)
pcor <- pcor.test(FC, HAMD, cov_matrix)
cat("\n=== Partial correlation (controlling for age, sex, education, RMT) ===\n")
cat("Partial r =", sprintf("%.4f", pcor$estimate), "\n")
cat("p value =", ifelse(pcor$p.value < 0.0001, "< 0.0001", sprintf("%.4f", pcor$p.value)), "\n")
cat("df =", pcor$df, "\n")
cat("t statistic =", sprintf("%.4f", pcor$statistic), "\n")

# 7. Zero-order Pearson correlation (for comparison)
cat("\n--- Zero-order Pearson correlation (no covariates) ---\n")
simple_cor <- cor.test(FC, HAMD, method = "pearson")
cat("r =", sprintf("%.4f", simple_cor$estimate),
    ", p =", sprintf("%.4f", simple_cor$p.value), "\n")

# 8. Compute residuals for the partial-regression plot
lm_FC <- lm(FC ~ Sex + Age + Education + RMT, data = data)
lm_HAMD <- lm(HAMD ~ Sex + Age + Education + RMT, data = data)
data$resid_FC <- residuals(lm_FC)
data$resid_HAMD <- residuals(lm_HAMD)

# Verify that the residual correlation equals the partial correlation
cat("\nCorrelation between residuals (should equal the partial r):",
    sprintf("%.4f", cor(data$resid_FC, data$resid_HAMD)), "\n")

# 9. Plotting theme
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

# Build the statistical label (italic r and p)
r_val <- sprintf("%.2f", pcor$estimate)
p_val <- ifelse(pcor$p.value < 0.0001, "< 0.0001", sprintf("%.3f", pcor$p.value))
label_expr <- paste0("italic(r) == ", r_val, " ~ ',' ~ italic(p) == ", p_val)

# Symmetric axis limits
y_max_abs <- max(abs(data$resid_HAMD), na.rm = TRUE)
x_max_abs <- max(abs(data$resid_FC), na.rm = TRUE)
ylim_sym <- c(-y_max_abs * 1.1, y_max_abs * 1.1)
xlim_sym <- c(-x_max_abs * 1.1, x_max_abs * 1.1)

# Plot
p <- ggplot(data, aes(x = resid_FC, y = resid_HAMD)) +
  geom_point(size = 3, color = "#2E86AB", shape = 21, fill = "#A23B72", stroke = 1.0) +
  geom_smooth(method = "lm", se = TRUE, color = "#F18F01", fill = "#C73E1D",
              size = 1.2, alpha = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", size = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.6) +
  coord_cartesian(xlim = xlim_sym, ylim = ylim_sym) +
  labs(x = "FC Change (adjusted)",
       y = "HAMD-17 Improvement Ratio (adjusted)",
       title = "Temp_1_L (DMN-DMPFC) - pCunPCC_3_R (DMN-Core)") +
  journal_theme +
  annotate("text",
           x = xlim_sym[2] - 0.12 * diff(xlim_sym),
           y = ylim_sym[2] - 0.10 * diff(ylim_sym),
           label = label_expr, parse = TRUE,
           size = 4, color = "black", hjust = 1, vjust = 1)

print(p)

# 10. Save the figures
ggsave("Partial_Regression_Plot_PositiveEdge.png", p,
       width = 14, height = 10, dpi = 300, units = "cm", bg = "white")
ggsave("Partial_Regression_Plot_PositiveEdge.pdf", p,
       width = 14, height = 10, dpi = 300, units = "cm")
ggsave("Partial_Regression_Plot_PositiveEdge.tif", p,
       width = 14, height = 10, dpi = 300, units = "cm", compression = "lzw")

cat("\n=== Analysis complete ===\n")
cat("Partial-regression plots saved as PNG, PDF and TIFF.\n")
