# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
##加载R包
library(Mfuzz)
library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(ggrepel)
library(dplyr)
##读取定量tpm表
metab <- read.csv("./定量表格/2894_metab_abund.csv",row.names = 1)
# 去除QC,在最后7个
metab <- metab[,1:88]
# 筛选 NL 和 L 组分开分析
metab_NL <- metab[,c(69:88, 1:36)]
metab_L <- metab[,c(69:88, 37:68)]
# control <- metab[,69:88]
####合并所有重复  # c("L_D1","L_D3","L_D7","L_D14")
times = c("Control","D1","D3","D7","D14")
# 两组切换，改这就行   NL   L
group <- "NL"
####创建空表
data_mean = as.data.frame(matrix(ncol = length(times), nrow = nrow(get(paste0("metab_", group)))))
rownames(data_mean) = rownames(get(paste0("metab_", group)))
colnames(data_mean) = times
###循环求平均值
for (time in times) { # time = 'Control'       time = 'D1'
  if(time == 'Control'){
    one_time_data <- get(paste0("metab_", group))[, 
                                                  grep(paste0("^(", "C[0-9]+)$"), 
                                                       colnames(get(paste0("metab_", group))), 
                                                       value = TRUE)]
  } else if(time != 'Control'){
    one_time_data <- get(paste0("metab_", group))[, 
                                                  grep(paste0("^(", group, "[0-9]+_", time, ")$"), 
                                                       colnames(get(paste0("metab_", group))), 
                                                       value = TRUE)]
  }

  one_time_data[['average']] = rowMeans(one_time_data)
  
  data_mean[[time]] = one_time_data[['average']]
}

####删除所有样本中表达量都为0的基因,转换为矩阵
data_mean1 <- data_mean[!rowSums(data_mean == 0) == ncol(data_mean), ] %>% as.matrix()
#构建 mfuzz 对象并处理缺失及异常值
mfuzz_class <- new('ExpressionSet',exprs = data_mean1)
mfuzz_class <- filter.NA(mfuzz_class, thres = 0.25)
mfuzz_class <- fill.NA(mfuzz_class, mode = 'mean')
mfuzz_class <- filter.std(mfuzz_class, min.std = 0)
###标准化数据
mfuzz_class <- standardise(mfuzz_class)
###Mfuzz 聚类分析
# 基于 fuzzy c-means 的算法进行聚类，详情 ?mfuzz
set.seed(150)
## m 值设置
# m <- mestimate(mfuzz_class)
# ## c 值设置
# # cselection 函数，repeats 为重复聚类，visu=TRUE 意味着输出可视化
# tmp  <- cselection(mfuzz_class, m = m, crange=seq(0,20,5), repeats=5, visu=TRUE) 
# # 此处为出现空聚类的示例，由此可确定 c 的范围
# # Dmin 函数确定最优 c, D.min 在达到最优 c 后下降得更慢
# tmp  <- Dmin(mfuzz_class, m=m, crange=seq(0,20,5), repeats=5, visu=TRUE)
# 确定C值
cluster_num <- 4
mfuzz_cluster <- mfuzz(mfuzz_class, c = cluster_num, m = mestimate(mfuzz_class))   #  mestimate用于评估出最佳的m值

#创建文件夹储存结果
dir.create("./Result/Fig2")
# 作图，详情 ?mfuzz.plot2
pdf(paste0('./Result/Fig2/', group, '_加对照4个cluster时序分析.pdf'),height = 4.8, width = 6.2)
mfuzz.plot2(mfuzz_class,
            cl = mfuzz_cluster,
            mfrow = c(2, 2),
            time.labels = colnames(data_mean1),
            xlab = "",
            x11 = F   ###是否在单独页面展示图
)
dev.off()

####保存每个cluster基因数量
cluster_size <- mfuzz_cluster$size
names(cluster_size) <- 1:cluster_num
####
write.table(cluster_size, paste0('./Result/Fig2/', group, '__加对照4个each_cluster_gene_num.txt'), 
            sep = '\t', col.names = NA, quote = FALSE)

#####计算每个趋势分组里面的基因的重要性,MEM.SHIP
class.thres <- acore(mfuzz_class,
                     mfuzz_cluster,
                     min.acore=0) 
###标准化后的表达值（绘制曲线图用的那个值，而非原始表达值）
gene_cluster <- mfuzz_cluster$cluster
gene_standard <- mfuzz_class@assayData$exprs
gene_standard_cluster <- cbind(gene_standard[names(gene_cluster), ], gene_cluster) %>% as.data.frame()
gene_standard_cluster$NAME <- rownames(gene_standard_cluster)
# 将 class.thres 列表转换为数据框
mem_ship_df <- data.frame()
merge_table <- data.frame()
result <- data.frame()
# 循环提取合并
for (i in 1:length(class.thres)) {  # i = 1
  # 提取列表
  mem_ship_df <- class.thres[i] %>% as.data.frame()
  # mem_ship_df$gene_cluster <- i
  # 合并信息
  merge_table <- merge(gene_standard_cluster, mem_ship_df, by = "NAME")
  # 所有信息汇总
  result <- rbind(result, merge_table)
}
# 保存
write.csv(result, paste0('./Result/Fig2/', group, '_标准化后4个cluster的表达值+MEM.SHIP值.csv'), row.names = F)

#
rownames(result) <- result$NAME
cluster_groups <- result$gene_cluster
plot_data <- result[,2:6]
# 画热图展示
# # 筛选MEM.SHIP >0.5的代谢物
# sign_metab <- (subset(result, MEM.SHIP >0.5))$NAME
# # 原始值
# gene_cluster <- mfuzz_cluster$cluster
# gene_cluster <- cbind(metab_NL[names(gene_cluster), ], gene_cluster)
# # 取MEM.SHIP >0.5的代谢物
# gene_cluster <- gene_cluster[sign_metab, ]
# # 排序
# gene_cluster <- gene_cluster[order(gene_cluster$gene_cluster, decreasing = F), ]
# cluster_groups <- gene_cluster$gene_cluster
# # 去掉这列
# gene_cluster <- gene_cluster[, 1:36]
# # 取Z-score
# plot_data <- scale(gene_cluster, center=T, scale=T)
# # 归一化
# max(plot_data)
# min(plot_data)
# plot_data[plot_data > 1] = 1
# plot_data[plot_data < -1] = -1

# 创建行注释（cluster分组）
row_anno <- data.frame(Cluster = factor(cluster_groups))
rownames(row_anno) <- rownames(plot_data)

# 创建列注释（时间点）
# col_anno <- data.frame(
#   Time = rep(c("D1", "D3", "D7", "D14"), 
#              each = ncol(gene_cluster)/4),
#   row.names = colnames(gene_cluster)
# )
# 为cluster设置不同颜色（使用RColorBrewer）
cluster_colors <- brewer.pal(length(unique(cluster_groups)), "Set2")
names(cluster_colors) <- unique(cluster_groups)

ann_colors <- list(
  Cluster = cluster_colors
)

# 计算cluster分界线位置
cluster_breaks <- cumsum(table(cluster_groups))
gap_positions <- cluster_breaks[-length(cluster_breaks)]

# 画图
p <- pheatmap(plot_data,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              border_color = NA,  # 去除小格子边框
              # annotation_col = col_anno,
              annotation_row = row_anno,
              annotation_colors = ann_colors,
              show_rownames = FALSE,
              show_colnames = T,
              scale = "none", # 不使用pheatmap内置标准化（已手动标准化）
              color = colorRampPalette(c("#4575B4", "white", "#D73027"))(200),
              gaps_row = gap_positions,  # 在cluster之间添加白线分隔
              legend = TRUE,  # 确保显示颜色条
              annotation_legend = TRUE,  # 显示注释图例
              main = ""  # 添加标题
)
# 保存
ggsave(paste0('./Result/Fig2/', group, '_4个cluster样本表达热图.pdf'), plot=p, width = 3.5, height = 4.5)


# 读表进行功能富集分析
NL <- read.csv('./Result/Fig2/NL/功能富集/NL功能富集作图表.csv')
L <- read.csv('./Result/Fig2/L/功能富集/L功能富集作图表.csv')
# 添加LOG10 P 值
NL$LogP <- -log10(NL$pvalue)
L$LogP <- -log10(L$pvalue)
# 定义顺序
NL$id = factor(NL$id, levels = rev(unique(NL$id)), ordered = TRUE)
NL$Cluster = factor(NL$Cluster, levels = unique(NL$Cluster), ordered = TRUE)
L$id = factor(L$id, levels = rev(unique(L$id)), ordered = TRUE)
L$Cluster = factor(L$Cluster, levels = unique(L$Cluster), ordered = TRUE)
# NL画图
P = ggplot(NL, aes(x = Cluster, y = id, size = num, color = LogP))+ 
  geom_point(stat ="identity")+
  scale_colour_gradient(low="#d90424",high="#374a89")+  #调颜色   98CB00 FF9797
  labs(
    color=expression(-Log10P),
    size="Count Number",
    x=""
  )+
  theme_bw()+
  scale_size_continuous(range = c(2.5, 6))+    # 设置点的大小范围
  theme(
    axis.text.y = element_text(size = rel(1.2)),
    axis.title.x = element_text(size=rel(1.2)),
    axis.title.y = element_blank()
  )
P
# 保存
ggsave(P, filename = "./Result/Fig2/NL/NL_KEGG_气泡图.pdf", width = 7.3, height = 6)

# L画图
P1 = ggplot(L, aes(x = Cluster, y = id, size = num, color = LogP))+ 
  geom_point(stat ="identity")+
  scale_colour_gradient(low="#98CB00",high="#FF9797")+  #调颜色   98CB00 FF9797
  labs(
    color=expression(-Log10P),
    size="Count Number",
    x=""
  )+
  theme_bw()+
  scale_size_continuous(range = c(2.5, 6))+    # 设置点的大小范围
  theme(
    axis.text.y = element_text(size = rel(1.2)),
    axis.title.x = element_text(size=rel(1.2)),
    axis.title.y = element_blank()
  )
P1
# 保存
ggsave(P1, filename = "./Result/Fig2/L/L_KEGG_气泡图.pdf", width = 8.1, height = 6)


#结束
dev.off()
rm(list = ls())


