# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
# 加载R包
library(ggplot2)
library(ggpubr)
library(reshape2)
library(ggbeeswarm)
library(ggsignif)
# 读取表格
sepsis_table <- read.csv("./Result/Fig6/败血症LASSON回归筛选相关代谢物丰度表.csv", row.names = 1)
liver_table <- read.csv("./Result/Fig6/肝损伤LASSON回归筛选相关代谢物丰度表.csv", row.names = 1)

# 数据长格式转换
sepsis_table$Group <- c(rep("NL",36), rep("L",32), rep("Control",20))
sepsis_plot_data <- reshape2::melt(sepsis_table[, c(colnames(sepsis_table)[1:(length(colnames(sepsis_table))-1)], "Group")], 
                            id.vars = "Group")
# 确保分组变量是因子且水平正确
sepsis_plot_data$Group <- factor(sepsis_plot_data$Group, 
                                 levels = c("Control", "NL", "L"))
sepsis_plot_data$variable <- factor(sepsis_plot_data$variable)
# 
liver_table$Group <- c(rep("NL",36), rep("L",32), rep("Control",20))
liver_plot_data <- reshape2::melt(liver_table[, c(colnames(liver_table)[1:(length(colnames(liver_table))-1)], "Group")], 
                                   id.vars = "Group")
# 确保分组变量是因子且水平正确
liver_plot_data$Group <- factor(liver_plot_data$Group, 
                                 levels = c("Control", "NL", "L"))
liver_plot_data$variable <- factor(liver_plot_data$variable)



## 箱蜂图
# 脓毒症代谢物可视化
plot_sepsis <- function(metab_name) {
  # 筛选特定代谢物数据
  plot_data <- subset(sepsis_plot_data, variable == metab_name)
  
  # 定义组间比较
  comparisons <- list(c("Control", "NL"), c("Control", "L"), c("NL", "L"))
  
  ggplot(plot_data, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA) +
    geom_beeswarm(size = 1.5, alpha = 0.6, shape = 21, color = "gray30", cex = 0.8) +
    geom_signif(
      comparisons = comparisons,
      map_signif_level = TRUE,
      tip_length = 0.01,
      textsize = 3.5,
      test = "wilcox.test",
      step_increase = 0.1
    ) +
    labs(
      title = paste("Sepsis:", metab_name),
      y = "Normalized Abundance",
      x = ""
    ) +
    scale_fill_manual(values = c("Control" = "#66C2A5", "NL" = "#FC8D62", "L" = "#8DA0CB")) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none",
      axis.text.x = element_text(color = "black")
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))
}

# 肝损伤代谢物可视化（相同结构）
plot_liver <- function(metab_name) {
  plot_data <- subset(liver_plot_data, variable == metab_name)
  comparisons <- list(c("Control", "NL"), c("Control", "L"), c("NL", "L"))
  
  ggplot(plot_data, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA) +
    geom_beeswarm(size = 1.5, alpha = 0.6, shape = 21, color = "gray30", cex = 0.8) +
    geom_signif(
      comparisons = comparisons,
      map_signif_level = TRUE,
      tip_length = 0.01,
      textsize = 3.5,
      test = "wilcox.test",
      step_increase = 0.1
    ) +
    labs(
      title = paste("Liver Injury:", metab_name),
      y = "Normalized Abundance",
      x = ""
    ) +
    scale_fill_manual(values = c("Control" = "#66C2A5", "NL" = "#FC8D62", "L" = "#8DA0CB")) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none",
      axis.text.x = element_text(color = "black")
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))
}

# 批量生成并保存图形
save_plots <- function(plot_data, plot_func, prefix) {
  metab_names <- unique(plot_data$variable)
  
  for(metab in metab_names) {
    # 清理代谢物名称中的特殊字符
    safe_name <- gsub("[/\\\\:*?\"<>|]", "_", metab)
    
    tryCatch({
      ggsave(
        filename = paste0("./Result/Fig6/组间差异箱蜂图/", prefix, "_", safe_name, ".pdf"),
        plot = plot_func(metab),
        width = 5, 
        height = 4,
        device = cairo_pdf  # 使用cairo设备处理特殊字符
      )
      message("成功保存: ", safe_name)
    }, error = function(e) {
      message("保存失败 [", metab, "]: ", conditionMessage(e))

    })
  }
}

# 执行保存
save_plots(sepsis_plot_data, plot_sepsis, "Sepsis")
save_plots(liver_plot_data, plot_liver, "Liver")



####  箱琴图
p <- ggplot(liver_plot_data, aes(x = variable, y = value, fill = Group)) +
  # 箱线图
  geom_boxplot(width = 0.2, alpha = 0.8, outlier.shape = NA,
               position = position_dodge(0.8)) +
  # 配色设置
  scale_fill_manual(values = c("Control" = "#8dd3c7", "NL" = "#fb8072", "L" = "#80b1d3")) +
  # 标签设置
  labs(x = "", y = "Normalized Abundance", 
       title = "Sepsis-Related Metabolites") +
  # 主题设置（经典主题+方框）
  theme_classic(base_size = 13) +  # 使用classic主题自带方框
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    # 以下两行确保坐标轴线和方框可见
    axis.line = element_line(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  # Y轴扩展
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))
p
# 保存图形
ggsave("./Result/Fig6/肝损伤7个代谢物原始丰度箱型图.pdf", plot=p, width = 10, height = 5)



# 结束
dev.off()
rm(list = ls())






