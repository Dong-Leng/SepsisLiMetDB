# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
# 加载R包
library(glmnet) 
library(survival)
library(ggplot2)
library(ggpubr)
library(ggforce)
# 读取数据
metab <- read.csv("./定量表格/2894_metab_abund.csv",row.names = 1)
# 去除QC,在最后7个
metab <- metab[,1:88]
# 读取正负相关的交集
sepsis_pos <- readLines("./Result/Fig5/Vene图/功能富集/败血症正相关交集代谢物.txt")
sepsis_neg <- readLines("./Result/Fig5/Vene图/功能富集/败血症负相关交集代谢物.txt")
liver_pos <- readLines("./Result/Fig5/Vene图/功能富集/肝损伤正相关交集代谢物.txt")
liver_neg <- readLines("./Result/Fig5/Vene图/功能富集/肝损伤负相关交集代谢物.txt")
# 读取表型文件
pheno <- read.csv("./Result/Fig5/表型.csv",row.names = 1)
# 分别读取两个表型
sepsis_pheno <- pheno[,1]
liver_pheno <- pheno[,2]
# 取对应表格
metab$ID <- rownames(metab)

# 败血症
# 正相关表格
sepsis_pos_table <- subset(metab, ID %in% sepsis_pos)
sepsis_pos_table <- sepsis_pos_table[,-89]
# 负相关表格
sepsis_neg_table <- subset(metab, ID %in% sepsis_neg)
sepsis_neg_table <- sepsis_neg_table[,-89]
# 标准化 Z-score转化
sepsis_pos_table_scale <- scale(t(sepsis_pos_table), center = T, scale = T)
# 负相关表格,所有值取负数，以保持和疾病方向一致
sepsis_neg_table_scale <- scale(t(sepsis_neg_table), center = T, scale = T)
sepsis_neg_table_scale_change <- -sepsis_neg_table_scale
# 合并正负表格
sepsis_merge <- cbind(sepsis_pos_table_scale, sepsis_neg_table_scale_change)
# 保存表格
write.csv(sepsis_merge, "./Result/Fig6/败血症正79负53相关交集代谢物Zscore_负相关所有代谢物值取了负值.csv")

# 肝损伤
# 正相关表格
liver_pos_table <- subset(metab, ID %in% liver_pos)
liver_pos_table <- liver_pos_table[,-89]
# 负相关表格
liver_neg_table <- subset(metab, ID %in% liver_neg)
liver_neg_table <- liver_neg_table[,-89]
# 标准化 Z-score转化
liver_pos_table_scale <- scale(t(liver_pos_table), center = T, scale = T)
# 负相关表格,所有值取负数，以保持和疾病方向一致
liver_neg_table_scale <- scale(t(liver_neg_table), center = T, scale = T)
liver_neg_table_scale_change <- -liver_neg_table_scale
# 合并正负表格
liver_merge <- cbind(liver_pos_table_scale, liver_neg_table_scale_change)
# 保存表格
write.csv(liver_merge, "./Result/Fig6/肝损伤正17负15相关交集代谢物Zscore_负相关所有代谢物值取了负值.csv")

# 设置随机种子数
set.seed(150)
# 建立模型   
# lambda是总的正则化程度，该值越大惩罚力度越大，最终保留的变量越少，模型复杂度越低
fit <- glmnet(sepsis_merge, sepsis_pheno, family = "binomial")
# family的其他选项如下："gaussian"（默认）, "poisson", "multinomial", "cox", "mgaussian"。 binomial 为二分类数据。

# 可视化
pdf("./Result/Fig6/败血症各个变量系数的变化.pdf",width = 7, height = 5)
# 每一条线都代表1个变量。下面的横坐标是L1范数，上面的横坐标是L1范数下对应的非零系数的个数，左侧纵坐标是变量的系数值。
# 基础图形
plot(fit, 
     xvar = "lambda",
     label = TRUE,
     # col = "black",
     lwd = 1.5,
     main = "LASSO Coefficient Paths",
     xlab = expression(-Log(lambda)))
# xvar 参数
# norm：横坐标是L1 norm.
# lambda：横坐标是log-lambda；这个是默认值；
# dev：横坐标是模型解释的%deviance
dev.off()

### 10折交叉验证LASSO
# alpha是L1正则化的比例，当alpha=1时，就是lasso，当alpha=0时，就是岭回归，当0<alpha<1时，就是弹性网络。
cvfit <- cv.glmnet(x = sepsis_merge, 
                   y = sepsis_pheno, 
                   family = "binomial", 
                   alpha = 1, 
                   nfolds = 10)
# nfolds：交叉验证的折数，默认是10折交叉验证；
# foldid：指定哪个观测在哪一折中，一般用不到；
# type.measure：模型性能指标，对于不同的family，也是略有不同，可查看帮助文档
# type.measure方法包括
# mse：均方误差；
# deviance：偏差； 默认
# mae：平均绝对误差，mean absolute error；
# class：错分率；
# auc：只能用于二分类逻辑回归

# 可视化
pdf("./Result/Fig6/败血症LASSO交叉验证.pdf",width = 7, height = 5)
plot(cvfit,
     main = "LASSO Cross-Validation")
dev.off()
# 左边虚线是lambda.1se，右边是lambda.min

# 提取最优lambda下的非零系数代谢物
# 查看最优lambda
print(paste("Optimal lambda:", cvfit$lambda.min))
# 提取不同lambda的结果
coef_min <- coef(cvfit, s = "lambda.min")  # 更敏感
coef_1se <- coef(cvfit, s = "lambda.1se")  # 更严格
# 比较选择的变量数
print(paste("lambda.min variables:", sum(coef_min != 0) - 1))  # 去除截距
print(paste("lambda.1se variables:", sum(coef_1se != 0) - 1))
# 计算共同选择的代谢物
metabolites_min <- rownames(coef_min)[coef_min[,1] != 0][-1]
metabolites_1se <- rownames(coef_1se)[coef_1se[,1] != 0][-1]
# 取交集
result <- intersect(metabolites_min, metabolites_1se)
# 保存结果
write.table(result, "./Result/Fig6/败血症LASSON回归筛选相关代谢物.txt", row.names = F)

# 提取绘图数据
cv_data <- data.frame(
  lambda = cvfit$lambda,
  mse = cvfit$cvm,
  upper = cvfit$cvm + cvfit$cvsd,
  lower = cvfit$cvm - cvfit$cvsd
)

# 画图
p <- ggplot(cv_data, aes(x = -log(lambda), y = mse)) +
  geom_line(color = "steelblue", linewidth = 1.2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "#4682B4") +
  geom_vline(
    xintercept = c(-log(cvfit$lambda.min), -log(cvfit$lambda.1se)),
    linetype = "dashed",
    color = c("#E41A1C", "#4DAF4A"),
    linewidth = 0.8
  ) +
  labs(
    title = "LASSO Cross-Validation",
    x = "-log(Lambda)",
    y = ifelse(cvfit$name == "AUC", "AUC", "Binomial Deviance"),
    caption = paste(
      "Optimal lambda:", round(cvfit$lambda.min, 4),
      "| 1SE lambda:", round(cvfit$lambda.1se, 4)
    )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    # 移除所有网格线
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # 添加四周边框
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
  ) +
  annotate(
    "text",
    x = -log(cvfit$lambda.min),
    y = max(cv_data$mse) * 0.95,
    label = "lambda.min",
    color = "#E41A1C",
    hjust = -0.2,
    size = 4
  ) +
  annotate(
    "text",
    x = -log(cvfit$lambda.1se),
    y = max(cv_data$mse) * 0.85,
    label = "lambda.1se",
    color = "#4DAF4A",
    hjust = -0.2,
    size = 4
  ) +
  # 添加刻度线
  theme(axis.ticks = element_line(color = "black"))
p
# 保存
ggsave(p, filename = paste0("./Result/Fig6/败血症LASSO交叉验证ggplot2.pdf"), width = 5.5, height = 3.8)





# 结束
dev.off()
rm(list = ls())


