# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
# 加载R包
library(factoextra)
library(stringr)
library(ggplot2)
library(ggrepel)
library(ggforce)
library(scatterplot3d)
# 读取表格
metab <- read.csv("./定量表格/2894_metab_abund.csv",row.names = 1)
# metab <- read.table("./定量表格/metab_abund.txt", header = T, row.names = 1)
##转置为列metab，行样本
all_TPM_t <- t(metab) %>% as.data.frame()
# 删除方差为0的列
all_0_col_1 <- all_TPM_t[ , which(apply(all_TPM_t, 2, var) != 0)]

# 计算每列的方差，1为行2为列
# vars <- apply(all_0_col_1, 2, var)
# # 获取方差排名前1000的列名
# top_var_cols <- names(sort(vars, decreasing = TRUE)[1:1500])
# # 从all_TPM_t中选择方差排名前1000的列
# all_0_col <- all_0_col_1[, top_var_cols]

###PCA分析 
###设置随机数
set.seed(150)
#对数据标准化后做PCA，这是后续作图的文件
data.pca <- prcomp(all_0_col_1, scale. = F,center = T)
# 提取每个样本对应的PCA坐标
pca.res = data.pca[["x"]] %>%
  as.data.frame()        
###设置分组信息
# group <- c(rep("NL_D1",9),rep("NL_D3",9),rep("NL_D7",9),rep("NL_D14",9),
#            rep("L_D1",8),rep("L_D3",8),rep("L_D7",8),rep("L_D14",8),
#            rep("Control",20),rep("QC",7))
# 按时期分组
Time_group <- c(rep("D1",9),rep("D3",9),rep("D7",9),rep("D14",9),
           rep("D1",8),rep("D3",8),rep("D7",8),rep("D14",8),
           rep("Control",20),rep("QC",7))
# 按疾病情况分组
Disease_group <- c(rep("NL",36),rep("L",32),
           rep("Control",20),rep("QC",7))

# 规定画图分组顺序
pca.res$Disease_group <- Disease_group
pca.res$Disease_group = factor(pca.res$Disease_group, levels = unique(Disease_group), ordered = TRUE)
#
pca.res$Time_group <- Time_group
pca.res$Time_group = factor(pca.res$Time_group, levels = unique(Time_group), ordered = TRUE)
###ggpolt2画图
p <- ggplot(pca.res, aes(PC1, PC2, color = Time_group, shape = Disease_group))+ 
  # 选择X轴Y轴并映射颜色和形状
  geom_point(size = 3.2)+ # 画散点图并设置大小
  geom_hline(yintercept = 0,linetype="dashed") + # 添加横线
  geom_vline(xintercept = 0,linetype="dashed") + # 添加竖线
  theme_bw() + # 加上边框
  # stat_ellipse(level = 0.95)+ # 添加置信椭圆
  # geom_mark_ellipse(data = pca.res, aes(x = PC1, y = PC2, color = Time_group), expand = unit(0, "mm"))+   ###最小圆
  scale_color_manual(values=c("#FED439FF","#709AE1FF","#8A9197FF","#FD7446FF","#D2AF81FF","#D5E4A2FF","#197EC0FF","#F05C3BFF","#46732EFF","#71D0F5FF"))+
  # 自动提取主成分解释度进行绘图
  labs(x = paste('PC1 (', round(get_eigenvalue(data.pca)[1,2],1),'%)', sep = ''),
       y = paste('PC2 (', round(get_eigenvalue(data.pca)[2,2],1),'%)', sep = ''))+
  scale_shape_manual(values = c(1:10)) +  # 设置不同的形状
  theme(panel.grid = element_blank())  # 去掉底框
p
##保存图
ggsave("./Result/Fig1/pca_ggplot2.pdf", plot=p, width = 6.7, height =5)




#####TSNE
##加载R包
library(ggpubr)
library(ggthemes)
library(Rtsne)
####样本排序
# all_TPM1 <- all_TPM[,match(group1$Sample, colnames(all_TPM))]
####筛选
# # 计算每行的方差，1为行2为列
# vars <- apply(all_TPM1, 1, var)
# # 获取方差排名前1000的列名
# top_var_cols <- names(sort(vars, decreasing = TRUE)[1:1000])
# # 从all_TPM_t中选择方差排名前1000的列
# all_TPM2 <- all_TPM1[top_var_cols,]
###tSNE
tsne <- Rtsne(t(metab), perplexity = 3)
#####提取数据画图
colnames(tsne$Y) <- c("TSNE1","TSNE2")
tsne_data <- data.frame(sample=colnames(metab),
                        Time_group = Time_group,
                        Disease_group = Disease_group,
                        tsne$Y)
####定义排序
# 规定画图分组顺序
tsne_data$Disease_group = factor(tsne_data$Disease_group, levels = unique(Disease_group), ordered = TRUE)
#
tsne_data$Time_group = factor(tsne_data$Time_group, levels = unique(Time_group), ordered = TRUE)
# tsne_data$Type = factor(tsne_data$Type, levels =c("E4","E5","E6","E7","E8","E9","E10","E11","E12","E13"), ordered = TRUE)
####画图
p1 <- ggplot(tsne_data, aes(TSNE1, TSNE2, color = Time_group, shape = Disease_group))+ 
  # 选择X轴Y轴并映射颜色和形状
  geom_point(size = 3.2)+ # 画散点图并设置大小
  geom_hline(yintercept = 0,linetype="dashed") + # 添加横线
  geom_vline(xintercept = 0,linetype="dashed") + # 添加竖线
  theme_bw() + # 加上边框
  #stat_ellipse(level = 0.95)+ # 添加置信椭圆
  # geom_mark_ellipse(data = tsne_data, aes(x = TSNE1, y = TSNE2, color = Time_group), expand = unit(0, "mm"))+   ###最小圆
  scale_color_manual(values=c("#FED439FF","#709AE1FF","#8A9197FF","#FD7446FF","#D2AF81FF","#D5E4A2FF","#197EC0FF","#F05C3BFF","#46732EFF","#71D0F5FF","#FED439FF","#709AE1FF","#8A9197FF","#D2AF81FF","#FD7446FF","#D5E4A2FF","#197EC0FF","#F05C3BFF","#46732EFF","#71D0F5FF"))+
  scale_shape_manual(values = c(1:20))+  # 设置不同的形状
  theme(panel.grid = element_blank())  # 去掉底框
p1

##保存图
ggsave("./Result/Fig1/tsne_ggplot2.pdf", plot=p1, width = 6.7, height =5)



# 结束
dev.off()
rm(list = ls())


