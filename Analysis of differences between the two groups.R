# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
##加载R包
library(tidyr)
library(ropls)
library(pheatmap)
library(ggplot2)
library(UpSetR)
library(RColorBrewer)
##读取定量tpm表
metab <- read.csv("./定量表格/2894_metab_abund.csv",row.names = 1)
# 去除QC,在最后7个
metab <- metab[,1:88]

# 
####构建分类因子-condition
info = data.frame(sample = colnames(metab), 
                  condition = as.character(c(rep("NL_D1",9),rep("NL_D3",9),rep("NL_D7",9),rep("NL_D14",9),
                                             rep("L_D1",8),rep("L_D3",8),rep("L_D7",8),rep("L_D14",8),
                                             rep("Control",20))))
#两两排列组合所有可能情况
sample_combine = combn(unique(info$condition), 2, simplify=F)


####创建一个表格记录上下调差异代谢物数量
diff_num <- data.frame()
####再创建一个表格记录所有差异代谢物数量
diff_num_all <- data.frame()
# 创建表格保存所有与control组比显著的表格
control_comparisons <- data.frame()
# 创建文件夹保存结果
dir.create("./Result/Fig2/两组间差异分析") 
# 对每个两两比较进行分析
for (comb in sample_combine) {    # comb = sample_combine[[8]]
  group1 <- comb[1]
  group2 <- comb[2]
  
  # 筛选两个组的样本
  group1_samples <- info$sample[info$condition == group1]
  group2_samples <- info$sample[info$condition == group2]
  
  # 提取两个组的数据
  combined_data <- metab[, colnames(metab) %in% c(group1_samples, group2_samples)]
  group_labels <- ifelse(colnames(combined_data) %in% group1_samples, group1, group2)
  
  # 转置数据以符合ropls要求（行为样本，列为变量）
  X <- t(combined_data)
  Y <- as.factor(group_labels)
  
  # 执行PLS-DA分析
  plsda_result <- opls(X, Y, predI = 2, algoC = "nipals", crossvalI = 7)
  
  # 执行OPLS-DA分析
  oplsda_result <- opls(X, Y, predI = 1, orthoI = 1, algoC = "nipals", crossvalI = 7)
  
  # 提取VIP值
  plsda_vip <- getVipVn(plsda_result)
  oplsda_vip <- getVipVn(oplsda_result)
  
  # 创建结果数据框
  result <- data.frame(
    metab_ID = rownames(metab),
    mean_group1 = rowMeans(metab[, colnames(metab) %in% group1_samples], na.rm = TRUE),
    mean_group2 = rowMeans(metab[, colnames(metab) %in% group2_samples], na.rm = TRUE),
    FC = NA,
    log2FC = NA,
    up_down = "none",
    pvalue = NA,
    qvalue = NA,
    sig = "no",
    PLSDA_VIP = plsda_vip,
    OPLSDA_VIP = oplsda_vip,
    stringsAsFactors = FALSE
  )
  
  # 计算每个代谢物的统计量
  for (i in 1:nrow(result)) {  
    # t检验
    t_test <- t.test(metab[i, colnames(metab) %in% group1_samples], 
                     metab[i, colnames(metab) %in% group2_samples])
    result$pvalue[i] <- t_test$p.value
    
    # 计算FC和log2FC
    result$FC[i] <- result$mean_group1[i] / result$mean_group2[i]
    result$log2FC[i] <- log2(result$FC[i])
    
    # 处理异常值
    if (is.na(result$log2FC[i]) || is.infinite(result$log2FC[i])) {
      result$log2FC[i] <- 0
    }
    if (is.na(result$pvalue[i]) || is.infinite(result$pvalue[i])) {
      result$pvalue[i] <- 1
    }
    
    # 设置上下调
    if (result$log2FC[i] > 0.5) {
      result$up_down[i] <- "up"
    } else if (result$log2FC[i] < -0.5) {
      result$up_down[i] <- "down"
    }
  }
  
  # 计算q值（FDR校正）
  result$qvalue <- p.adjust(result$pvalue, method = "BH")
  # 设置显著性标记
  result$sig[result$pvalue < 0.05] <- "yes"
  # 保存结果
  filename <- paste0("./Result/Fig2/两组间差异分析/", group1, "_vs_", group2, "_diff_results.csv")
  write.csv(result, file = filename, row.names = FALSE)
  
  # 提取显著位点数     & (log2FC > 0.5 | log2FC < -0.5)
  diff_result = subset(result, pvalue < 0.05 & OPLSDA_VIP > 1)
  ####统计差异数量
  diff_num[comb[1],comb[2]] = sum(diff_result$log2FC > 0)
  diff_num[comb[2],comb[1]] = sum(diff_result$log2FC < 0)
  diff_num_all[comb[1],comb[2]] = length(rownames(diff_result))    ##统计差异基因总数不分正负
  
  # 统计不同组与对照组差异代谢物列表
  if (group2 == "Control") {
    diff_result$comparison <- group1
      
    control_comparisons <- rbind(control_comparisons, diff_result)
  }

  
  
  # 打印进度
  message(paste("已完成比较:", group1, "vs", group2))
  message(paste("PLS-DA模型R2Y:", plsda_result@summaryDF$`R2Y(cum)`))
  message(paste("OPLS-DA模型R2Y:", oplsda_result@summaryDF$`R2Y(cum)`))
}
#保存表格
write.csv(diff_num, "./Result/Fig2/两组间差异基因数量分上下调.csv")
write.csv(diff_num_all, "./Result/Fig2/两组间差异基因数量.csv")
write.csv(control_comparisons, "./Result/Fig2/每组与control组的差异代谢物列表.csv")

## 绘画两组间差异代谢物数量热图
####所有NA替换为0
diff_num_all[is.na(diff_num_all)] <- 0
###画图
p1 <- pheatmap(t(diff_num_all), 
               cluster_rows = F, 
               cluster_cols = F, 
               border = F,
               show_rownames = T,
               legend = T,
               # border_color ="white",
               display_numbers=T,
               number_format = "%d", # 设置为整数格式
               fontsize=13,
               number_color = "black")
#color=colorRampPalette(rev(c("#E19C35","white","#414786")))(200))
###保存图
ggsave("./Result/Fig2/两组间差异基因数量heatmap.pdf", plot=p1, width = 6.5, height =5.8)


# 8组和control组的差异基因数量
# 读取表格
control_comparisons <- read.csv("./Result/Fig2/每组与control组的差异代谢物列表.csv")
# 颜色条
my_cols <- c("#FED439FF","#71D0F5FF","#46732EFF","#FD7446FF","#D2AF81FF",
             "#D5E4A2FF","#197EC0FF","#F05C3BFF")

# Upset图
input = list(NL_D1 = subset(control_comparisons, comparison == "NL_D1")$metab_ID, 
             NL_D3 = subset(control_comparisons, comparison == "NL_D3")$metab_ID, 
             NL_D7 = subset(control_comparisons, comparison == "NL_D7")$metab_ID, 
             NL_D14 = subset(control_comparisons, comparison == "NL_D14")$metab_ID,
             L_D1 = subset(control_comparisons, comparison == "L_D1")$metab_ID, 
             L_D3 = subset(control_comparisons, comparison == "L_D3")$metab_ID, 
             L_D7 = subset(control_comparisons, comparison == "L_D7")$metab_ID, 
             L_D14 = subset(control_comparisons, comparison == "L_D14")$metab_ID)
# 计算唯一元素（单组特有）
calculate_unique_elements <- function(sets_list) {
  lapply(names(sets_list), function(set_name) {
    other_sets <- sets_list[names(sets_list) != set_name]
    setdiff(sets_list[[set_name]], Reduce(union, other_sets))
  }) |> setNames(names(sets_list))
}
unique_elements <- calculate_unique_elements(input)
# 计算两两特有共有元素（关键修正部分）
calculate_exclusive_pairs <- function(sets_list) {
  groups <- names(sets_list)
  pairs <- combn(groups, 2, simplify = FALSE)
  exclusive_pairs <- lapply(pairs, function(pair) {
    A <- sets_list[[pair[1]]]
    B <- sets_list[[pair[2]]]
    other_groups <- setdiff(groups, pair)
    other_elements <- Reduce(union, sets_list[other_groups])
    setdiff(intersect(A, B), other_elements)  # (A ∩ B) - others
  })
  names(exclusive_pairs) <- sapply(pairs, paste, collapse = "&")
  return(exclusive_pairs)
}
exclusive_pairs <- calculate_exclusive_pairs(input)
# 移除空列表
# exclusive_pairs <- exclusive_pairs[sapply(exclusive_pairs, length) > 0]
# 计算所有组共有元素
all_intersection <- Reduce(intersect, input)
# 筛选总表为后续Vene图用
vene_table <- subset(control_comparisons, metab_ID %in% all_intersection)
# 保存
write.csv(vene_table, "./Result/Fig2/8个组与control组差异的交集.csv", row.names = F)

# 创建一个列表存储统计结果
stats = list()
# 特异元素数目
for (name in names(unique_elements)) {
  stats[[name]] = length(unique_elements[[name]])
}
# 两组中特异元素数目
for (name in names(exclusive_pairs)) {
  stats[[name]] = length(exclusive_pairs[[name]])
}
# 所有集合的交集数目
stats[[paste(names(unique_elements), collapse = '&')]] = length(all_intersection)
# unlist
stats = unlist(stats)
# 只保留非0值
stats <- stats[stats > 0]

# 画图
pdf("./Result/Fig2/每组与control组的DEM_upset.pdf", width = 10, height = 7)
upset(fromExpression(stats),
      # fromList(input),   # fromList() 用于将列表转换为与UpSetR兼容的数据形式
      nsets = 8,   # 比较的集合数量（最大）
      mainbar.y.label = "DEM number", # 上面的柱状图的标签
      keep.order = TRUE,   # 左侧barplot保持与输入sets参数的顺序一致, 默认值是FALSE
      nintersects = NA,      # 绘制的最大交集个数，NA则全部绘制
      # order.by = c("freq"),     # 矩阵中的交点是如何排列的。 "freq"根据交集个数排序，"degree"根据
      # decreasing = c(TRUE),
      mb.ratio = c(0.7,0.3),             # 左侧和上方条形图的比例关系
      text.scale = c(1.5, 1.5, 1.5, 1, 1.5, 1.5),          # 文字标签的大小
      sets.x.label = "DEM number",          # 左边的柱状图的标签
      show.numbers = "yes",                    # 是否显示number
      set_size.show = T,                    # 是否显示样本number
      set_size.numbers_size = 9,            # 样本number字体大小
      number.angles = 0,                       # 数字角度
      point.size = 4,                          # 点的大小
      line.size = 1.5,                           # 点阵图中线的粗细
      sets.bar.color = my_cols,  # 设置左侧barplot图柱子的颜色
      matrix.color = "gray70",
      main.bar.color = "gray70",
      sets = c("NL_D1","NL_D3","NL_D7","NL_D14","L_D1","L_D3","L_D7","L_D14"),
      queries = list(
        list(query = elements, params = list("NL_D1"), color = my_cols[1], active = T),       # 此处的query可以是“intersects, elements，active = T 覆盖上方柱子颜色
        list(query = elements, params = list("NL_D3"), color = my_cols[2], active = T), 
        list(query = elements, params = list("NL_D7"), color = my_cols[3], active = T),
        list(query = elements, params = list("NL_D14"), color = my_cols[4], active = T),
        list(query = elements, params = list("L_D1"), color = my_cols[5], active = T),
        list(query = elements, params = list("L_D3"), color = my_cols[6], active = T),
        list(query = elements, params = list("L_D7"), color = my_cols[7], active = T),
        list(query = elements, params = list("L_D14"), color = my_cols[8], active = T),
        list(query = intersects, params = list("NL_D1","NL_D3","NL_D7","NL_D14","L_D1","L_D3","L_D7","L_D14"), color = "#CD5C5C", active = T)
      ))
dev.off()




#结束
dev.off()
rm(list = ls())


















