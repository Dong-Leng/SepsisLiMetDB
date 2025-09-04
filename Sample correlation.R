# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
##加载R包
library(tidyr)
##读取定量tpm表
metab <- read.csv("./定量表格/2894_metab_abund.csv",row.names = 1)
###定义分组信息
group1 <- colnames(metab) %>%
  as.data.frame()
colnames(group1) <- "Sample"
#
group1$Time <- c(rep("D1",9),rep("D3",9),rep("D7",9),rep("D14",9),
                rep("D1",8),rep("D3",8),rep("D7",8),rep("D14",8),
                rep("Control",20),rep("QC",7))
# 按疾病情况分组
group1$Disease <- c(rep("NL",36),rep("L",32),
                   rep("Control",20),rep("QC",7))
###计算相关性
sample_cor <- round(cor(metab,method = "spearman"),digits = 5)   ### method :pearson, spearman
###保存表格
write.csv(sample_cor,"./Result/Fig1/相关性表格.csv")


anno <- group1[,c(2,4)]
musclecolor <- c("#FED439FF","#709AE1FF","#8A9197FF","#D2AF81FF","#FD7446FF","#D5E4A2FF","#197EC0FF","#F05C3BFF","#46732EFF","#71D0F5FF")
names(musclecolor) <- unique(group1$muscle)
#####品种颜色条
breedcolor <- c("#ECA8A9","#6CA9D1")
names(breedcolor) <- unique(group1$breed)
ann_colors <- list(muscle=musclecolor, breed = breedcolor)

###行名需要一致
rownames(anno) <- rownames(sample_cor)
# 相关系数热图
library(pheatmap)
p <- pheatmap(sample_cor,
              cluster_rows = F,
              cluster_cols = F,
              border = F,  ### 每个小格子的边框
              annotation_col = anno,
              annotation_colors = ann_colors,
              show_rownames =F,
              show_colnames =F,
              scale = "none", #无需标准化
              color=colorRampPalette(c("#4575B4","white","#D73027"))(200)
) 
p
# 保存
ggsave("./result/TPM_Spearman_cor_heatmap.pdf", plot=p, width = 7, height =6)




# 结束
dev.off()
rm(list = ls())







