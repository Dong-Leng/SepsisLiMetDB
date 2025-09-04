# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
#加载包
library(pROC)
# 读取原始表格
metab <- read.csv("./定量表格/2894_metab_abund.csv",row.names = 1)
# 去除QC,在最后7个
metab <- metab[,1:88]
# 读取LASSON结果
sepsis_lasson <- read.table("./Result/Fig6/败血症LASSON回归筛选相关代谢物.txt", header = T)
# 转为向量
sepsis_lasson <- sepsis_lasson$x
# 
liver_lasson <- read.table("./Result/Fig6/肝损伤LASSON回归筛选相关代谢物.txt", header = T)
# 转为向量
liver_lasson <- liver_lasson$x
# 取对应表格,并转置
sepsis_table <- t(metab[sepsis_lasson,]) %>% as.data.frame()
liver_table <- t(metab[liver_lasson,]) %>% as.data.frame()
# 保存
write.csv(sepsis_table, "./Result/Fig6/败血症LASSON回归筛选相关代谢物丰度表.csv")
write.csv(liver_table, "./Result/Fig6/肝损伤LASSON回归筛选相关代谢物丰度表.csv")

# 读取表型文件
pheno <- read.csv("./Result/Fig5/表型.csv",row.names = 1)
# 分别读取两个表型
sepsis_pheno <- pheno[,1]
liver_pheno <- pheno[,2]


# ROC曲线绘制函数
generate_roc_plot <- function(sepsis_lasson, sepsis_pheno, sepsis_table, colors_roc, 
                              filename = "ROC_Curves_Final.pdf") {
  
  # 1. 初始化存储列表
  sepsis_rocs <- vector("list", length(sepsis_lasson))
  names(sepsis_rocs) <- sepsis_lasson
  
  # 2. 设置PDF输出
  pdf(filename, width = 8, height = 6, pointsize = 11)
  
  # 3. 专业绘图参数
  par(mar = c(4.5, 4.5, 3, 1), mgp = c(2.5, 1, 0), las = 1)
  
  # 4. 初始化坐标系统
  plot(1, type = "n",
       xlim = c(1, 0), ylim = c(0, 1),
       xlab = "1 - Specificity", 
       ylab = "Sensitivity",
       main = "ROC Analysis of LASSO-Selected Metabolites",
       cex.lab = 1.2, cex.main = 1.3)
  
  # 5. 参考元素
  abline(a = 1, b = -1, lty = 2, col = "gray60")
  grid(col = "gray90", lty = "dotted")
  
  # 6. 计算并绘制曲线
  auc_values <- numeric(length(sepsis_lasson))
  ci_list <- vector("list", length(sepsis_lasson))
  
  for(i in seq_along(sepsis_lasson)) {
    # 智能方向检测
    mean_diff <- mean(sepsis_table[[sepsis_lasson[i]]][sepsis_pheno == 1]) - 
      mean(sepsis_table[[sepsis_lasson[i]]][sepsis_pheno == 0])
    dir <- ifelse(mean_diff > 0, "<", ">")
    
    roc_obj <- roc(sepsis_pheno, sepsis_table[[sepsis_lasson[i]]], 
                   direction = dir)
    sepsis_rocs[[i]] <- roc_obj
    
    # 存储结果（处理完美预测）
    auc_values[i] <- auc(roc_obj)
    if(auc_values[i] == 1) {
      ci_list[[i]] <- c(NA, 1, NA)  # 完美预测特殊处理
      warning(paste("Perfect prediction for", sepsis_lasson[i], "- CI set to NA"))
    } else {
      ci_list[[i]] <- ci(roc_obj)  # 正常计算CI
    }
    
    # 绘制曲线
    lines(roc_obj, col = colors_roc[i], lwd = 2.5)
    
    # 标记最佳阈值（跳过完美预测）
    if(auc_values[i] != 1) {
      best <- coords(roc_obj, "best", ret = c("threshold", "specificity", "sensitivity"))
      points(best["specificity"], best["sensitivity"], 
             pch = 21, bg = colors_roc[i], col = "white", cex = 1.5)
    }
  }
  
  # 7. 专业图例（修正CI显示）
  legend_text <- sapply(seq_along(sepsis_lasson), function(i) {
    if(is.na(ci_list[[i]][1])) {
      paste0(i, ". ", sepsis_lasson[i], "\nAUC = 1.000 (Perfect)")
    } else {
      paste0(i, ". ", sepsis_lasson[i],
             "\nAUC = ", sprintf("%.3f", auc_values[i]),
             " (", sprintf("%.3f", ci_list[[i]][1]), 
             "-", sprintf("%.3f", ci_list[[i]][3]), ")")
    }
  })
  
  legend("bottomright",
         legend = legend_text,
         col = colors_roc,
         lty = 1, lwd = 2.5,
         cex = 0.75,
         ncol = ifelse(length(sepsis_lasson) > 8, 2, 1),
         bg = rgb(1, 1, 1, 0.8),
         box.lty = 0)
  
  # 8. 添加统计摘要（排除完美预测）
  valid_auc <- auc_values[auc_values != 1]
  if(length(valid_auc) > 0) {
    stats_text <- paste("Mean AUC =", round(mean(valid_auc), 3),
                        "\nRange =", round(min(valid_auc), 3), "-", 
                        round(max(valid_auc), 3))
  } else {
    stats_text <- "All models show perfect prediction"
  }
  
  text(x = 0.95, y = 0.15,
       labels = stats_text,
       pos = 2, cex = 0.9)
  
  # 9. 关闭设备
  dev.off()
  
  # 10. 返回结果（标记完美预测）
  return(data.frame(
    Metabolite = sepsis_lasson,
    AUC = auc_values,
    CI_95 = sapply(ci_list, function(x) {
      if(is.na(x[1])) "1.000 (Perfect)" else 
        paste0(sprintf("%.3f", x[1]), "-", sprintf("%.3f", x[3]))
    }),
    Direction = ifelse(auc_values > 0.5, "Normal", "Reversed"),
    Status = ifelse(auc_values == 1, "Perfect", "Normal")
  ))
}


# 使用函数画图
# 败血症
result <- generate_roc_plot(
  sepsis_lasson = sepsis_lasson,  # 代谢物名称向量
  sepsis_pheno = sepsis_pheno,    # 分组变量
  sepsis_table = sepsis_table,    # 数据框
  colors_roc = c("#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", 
                 "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5",
                 "#BC80BD", "#CCEBC5"),  # 10个柔和色
  filename = "./Result/Fig6/败血症ROC分析.pdf"
)
# 肝损伤
result <- generate_roc_plot(
  sepsis_lasson = liver_lasson,  # 代谢物名称向量
  sepsis_pheno = liver_pheno,    # 分组变量
  sepsis_table = liver_table,    # 数据框
  colors_roc = c("#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", 
                 "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5",
                 "#BC80BD", "#CCEBC5"),  # 10个柔和色
  filename = "./Result/Fig6/肝损伤ROC分析.pdf"
)


# # 查看95%CI和AUC值
# ci(sepsis_roc9)
# # 对2个指标进行诊断效能的比较，确认曲线面积有无统计学差异
# test_res <- roc.test(sepsis_roc3, sepsis_roc2, method = "delong")


# 结束
dev.off()
rm(list = ls())


