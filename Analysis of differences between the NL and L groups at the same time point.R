# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
##加载R包
library(tidyr)
library(ropls)
library(ggplot2)
library(scRNAtoolVis)
library(dplyr)
# 读入表格画多重火山图
NLvsL_alltime_sign_diff <- read.csv("./Result/Fig3/两组多时间点显著差异代谢物.csv")
###颜色
my_cols <- c("#FED439FF","#709AE1FF","#8A9197FF","#FD7446FF")
# 定义顺序
NLvsL_alltime_sign_diff$cluster <- factor(NLvsL_alltime_sign_diff$cluster, 
                                          levels = unique(NLvsL_alltime_sign_diff$cluster))
p <- jjVolcano(diffData = NLvsL_alltime_sign_diff,
               tile.col = my_cols,
               topGeneN = 1,
               size = 3.5,
               fontface = 'italic')
p
###保存
ggsave("./Result/Fig3/NL_vs_L_4个时期多重火山图.pdf", plot=p, width = 6, height = 6)


# 做功能富集后
# 双向柱状图
# 读表
kegg_plot <- read.csv("./Result/Fig3/NLvsL功能富集画图用表.csv")
# 定义顺序
kegg_plot$id <- factor(kegg_plot$id, levels = rev(kegg_plot$id), ordered = TRUE)
# Y轴位置
tmp = with(kegg_plot, labeling::extended(range(Log10P)[1], range(Log10P)[2], m = 5))
lm = tmp[c(1,length(tmp))]
# 定义颜色方案
color_palette <- c("#377EB8", "#E41A1C")

# 示例2：渐变色（适合连续型change值，如log2FC范围）
# color_palette <- colorRampPalette(c("#377EB8", "white", "#E41A1C"))(5)

p1 <- ggplot(kegg_plot, aes(x = id, y = Log10P)) +
  geom_segment(
    aes(x = id, xend = id, y = 0, yend = Log10P, color = change),  # 按change列分组上色
    size = 6, 
    alpha = 0.75
  ) +
  scale_color_manual(values = color_palette) +  # 应用自定义颜色
  theme_light() +
  theme(
    panel.border = element_blank(),
    legend.title = element_blank(),  # 隐藏图例标题（若change列标签清晰）
    legend.position = "top"          # 图例置于顶部，避免干扰坐标轴
  ) +
  xlab("") +
  ylab("-Log10P") +  # 规范Y轴标签
  ylim(lm) +
  scale_y_continuous(breaks = tmp, labels = abs(tmp)) +
  coord_flip()
p1
# 保存
ggsave(p1, filename = "./Result/Fig3/KEGG富集图.pdf", width = 6.5, height = 5.5)

colnames(TOP_vip)
# 展示VIP最大前20个代谢物
# 读表
TOP_vip <- read.csv("./Result/Fig3/各时间点VIP值TOP20.csv")
# 统计代谢物的重复次数
NLvsL_alltime_sign_diff <- NLvsL_alltime_sign_diff %>%
  group_by(metab_ID) %>%
  mutate(count = n()) %>%
  ungroup()
# 将 count 列映射到 TOP_vip
TOP_vip_merge <- merge(
  TOP_vip,
  NLvsL_alltime_sign_diff[, c("metab_ID","Group", "count")],
  by = c("metab_ID","Group"),
  all.x = TRUE  # 保留 TOP_vip 的所有行
)

# 改这就行   D1   D3  D7   D14
time <- "D3"
# 取子集
D1 <- subset(TOP_vip_merge, Group == time)
# 定义顺序
D1$metab_ID <- factor(D1$metab_ID, levels = rev(subset(TOP_vip, Group == time)$metab_ID), ordered = T)
D1$count <- factor(D1$count, levels = c("1","2","3","4"), ordered = T)
# 画图
p2 <- ggplot(D1, aes(x = metab_ID, 
               y = OPLSDA_VIP, 
               color = count)) +
  # 灰色线段（统一用color映射，避免硬编码）
  geom_segment(aes(y = 0,
                   x = metab_ID,
                   yend = OPLSDA_VIP*0.94,
                   xend = metab_ID,
                   color = count),  # 颜色与点一致
               size = 1.2, 
               alpha = 0.8,
               lineend = "round") +  # 适当透明度
  # 点（根据log2FC绝对值设置空心/实心）
  geom_point(aes(fill = count, 
                 shape = ifelse(abs(log2FC) > 0.5, "hollow", "solid")),
             stroke = 1.2,
             size = 2.5) +
  # 手动定义形状和填充
  scale_shape_manual(values = c("hollow" = 1, "solid" = 16), guide = "none") +
  # 添加黑色虚线（Y=0的参考线）
  geom_hline(
    yintercept = 0,          # 因为coord_flip()，实际是垂直于Y轴的线
    linetype = "dashed",     # 虚线
    color = "grey60",        # 黑色
    linewidth = 0.5         # 线粗细
  ) +
  # 标题与标签
  labs(
    title = time,  # 主标题
    y = "OPLS-DA VIP Score",                           # Y轴标题
    x = ""                                            # X轴留空（代谢物ID）
  ) +
  # 主题调整
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_text(size = 12, face = "bold"),  # Y轴标题加粗
    axis.text.y = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),  # 标题居中加粗
    legend.position = "right"
  ) +
  # 翻转坐标轴
  coord_flip() +
  # 颜色标度（可选：自定义颜色）
  scale_color_manual(
    values = c("#8DB6CD","#C7A8C3","#D9C7B8","#A2D4C5")
  )
p2
# 保存   width   D1 D7  = 6   D3 = 7.29  D14 = 8.95
ggsave(p2, filename = paste0("./Result/Fig3/", time, "_TOP_vip棒棒糖图.pdf"), width = 7.29, height = 6)




#结束
dev.off()
rm(list = ls())

