# 加载包
library(readxl)
library(ggplot2)
library(dplyr)
library(patchwork)

# ------------------------------ 设置输出路径 ------------------------------
output_dir <- "C:/Users/10532/Documents/phase3_TMS/manuscript/261125/DMN_violinplots"  # 当前目录，可改为您的路径，例如 "C:/Your/Path"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ------------------------------ 1. 读取数据 ------------------------------
data <- read_excel("C:/Users/10532/Documents/phase3_TMS/DMN_Subsys/DMN_V4/PairedT/DMN_significant_metrics_longformat.xlsx")  # 请确认文件路径
data$Time <- factor(data$Time, levels = c("Pre", "Post"))


metrics <- c("WholeDMN", "Core", "Core-MTL", "DMPFC-MTL")
y_labels <- c("FC within DMN", "FC within Core", 
              "FC between Core and MTL", "FC between DMPFC and MTL")

# 手动输入 p_FDR 和 t 值（来自 Table 2）
p_FDR_vals <- c(WholeDMN = 0.0411, Core = 0.0307, `Core-MTL` = 0.0440, `DMPFC-MTL` = 0.0451)
t_vals <- c(WholeDMN = -2.09, Core = -2.92, `Core-MTL` = -2.52, `DMPFC-MTL` = -2.35)
stars <- ifelse(p_FDR_vals < 0.05, "*", "ns")

# ------------------------------ 2. 绘图函数 ------------------------------
plot_violin <- function(metric_name, y_label, star, t_val) {
  
  df <- data %>% filter(Metric == metric_name)
  
  # Y轴范围（预留顶部空间给星号，避免重叠）
  y_min <- min(df$FC) - 0.02 * diff(range(df$FC))
  y_max <- max(df$FC) + 0.22 * diff(range(df$FC))
  y_breaks <- pretty(c(y_min, y_max), n = 5)
  
  # 标题：t 为斜体（使用 bquote 生成表达式）
  title_expr <- bquote(italic(t) == .(sprintf("%.2f", t_val)))
  
  p <- ggplot(df, aes(x = Time, y = FC, fill = Time)) +
    geom_violin(width = 0.8, trim = TRUE, alpha = 0.7, adjust = 1.2, color = NA) +
    geom_boxplot(width = 0.16, outlier.shape = NA, alpha = 0.9, color = "black") +
    geom_line(aes(group = Subject), color = "gray40", alpha = 0.6, linewidth = 0.6) +
    geom_point(shape = 21, size = 4.0, color = "grey30", fill = "white", alpha = 0.8,
               position = position_jitter(width = 0.04)) +
    stat_summary(fun = "mean", geom = "point", shape = 18, size = 7.0, color = "yellow") +
    scale_fill_manual(values = c("#00BFC4", "#F8766D")) +
    scale_y_continuous(breaks = y_breaks, limits = c(y_min, y_max), expand = c(0, 0)) +
    scale_x_discrete(labels = c("Pre", "Post"), expand = c(0.13, 0.33)) +
    labs(y = y_label) +
    ggtitle(title_expr) +   # ← 关键：传表达式而非字符串
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      axis.text.x = element_text(size = 26, face = "bold", margin = margin(t = 4)),
      axis.title.y = element_text(size = 26, face = "bold", margin = margin(r = 10)),
      axis.text.y = element_text(size = 26),
      panel.border = element_rect(color = "gray90", fill = NA, linewidth = 0.5),
      plot.margin = unit(c(0.8, 0.5, 0.5, 0.5), "cm"),
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(hjust = 0.5, size = 20, face = "plain", margin = margin(b = 5))
    )
  
  # 显著性星号（上移至数据区外）（高度降低：0.25 -> 0.10；星号相对横线 0.05 -> 0.03）
  if (star != "ns") {
    y_line <- max(df$FC) + 0.10 * diff(range(df$FC))
    line_len <- 0.04 * diff(range(df$FC))
    y_star <- y_line + 0.03 * diff(range(df$FC))
    p <- p +
      geom_segment(aes(x = 1, xend = 2, y = y_line, yend = y_line), 
                   inherit.aes = FALSE, linewidth = 0.6) +
      geom_segment(aes(x = 1, xend = 1, y = y_line, yend = y_line - line_len), 
                   inherit.aes = FALSE, linewidth = 0.6) +
      geom_segment(aes(x = 2, xend = 2, y = y_line, yend = y_line - line_len), 
                   inherit.aes = FALSE, linewidth = 0.6) +
      annotate("text", x = 1.5, y = y_star, label = star, 
               size = 12, fontface = "bold")
  }
  return(p)
}

# ------------------------------ 3. 生成四个子图 ------------------------------
p1 <- plot_violin("WholeDMN", "FC within DMN", stars["WholeDMN"], t_vals["WholeDMN"])
p2 <- plot_violin("Core", "FC within Core", stars["Core"], t_vals["Core"])
p3 <- plot_violin("Core-MTL", "FC between Core and MTL", stars["Core-MTL"], t_vals["Core-MTL"])
p4 <- plot_violin("DMPFC-MTL", "FC between DMPFC and MTL", stars["DMPFC-MTL"], t_vals["DMPFC-MTL"])

# 保存单独子图（高分辨率，尺寸 6×7 英寸）
ggsave(file.path(output_dir, "Figure_WholeDMN.png"), p1, width = 6, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Figure_Core.png"), p2, width = 6, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Figure_Core-MTL.png"), p3, width = 6, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Figure_DMPFC-MTL.png"), p4, width = 6, height = 7, dpi = 300)

# 组合图 2×2（无大标题）
#combined_2x2 <- (p1 + p2) / (p3 + p4)
#ggsave(file.path(output_dir, "Figure_2x2.png"), combined_2x2, width = 14, height = 12, dpi = 300)

# 组合图 1×3（仅三个子系统）
combined_1x3 <- p2 + p3 + p4
ggsave(file.path(output_dir, "Figure_1x3.png"), combined_1x3, width = 18, height = 8, dpi = 300)

cat("所有图片已保存至:", output_dir, "\n")