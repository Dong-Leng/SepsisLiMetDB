# 设置工作路径
setwd("D:/杂/其他人/博士/LH/人脓毒症代谢组")
##加载R包
library(WGCNA)
library(reshape2)
library(stringr)
library(dplyr)
###将字符型的列设置为字符变量而不是因子变量。R中默认为因子变量
options(stringsAsFactors = FALSE)
# 打开多线程
enableWGCNAThreads()
#读取定量表
metab <- read.csv("./定量表格/2894_metab_abund.csv", row.names = 1)
# 去除QC,在最后7个
metab <- metab[,1:88]
####1.输入数据的准备###
RNAseq_voom <- metab 
## 因为WGCNA针对的是基因进行聚类，而一般我们的聚类是针对样本用hclust即可，所以这个时候需要转置。
datExpr0 <- t(RNAseq_voom)  ## top 5000 mad genes
datExpr <- datExpr0
###检查是否有缺失值，TRUE为无
gsg = goodSamplesGenes(datExpr0, verbose = 3);
gsg$allOK
##若为FALSE，运行该循环
# if (!gsg$allOK)
# {
#   # Optionally, print the gene and sample names that were removed:
#   if (sum(!gsg$goodGenes)>0)
#     printFlush(paste("Removing genes:", paste(names(datExpr0)[!gsg$goodGenes], collapse = ", ")));
#   if (sum(!gsg$goodSamples)>0)
#     printFlush(paste("Removing samples:", paste(rownames(datExpr0)[!gsg$goodSamples], collapse = ", ")));
#   # Remove the offending genes and samples from the data:
#   datExpr0 = datExpr0[gsg$goodSamples, gsg$goodGenes]
# }
####读取表型数据
datTraits <- read.csv("./Result/Fig5/表型.csv")
#行名
rownames(datTraits) <- datTraits$Sample
##查看行列数和列名
dim(datTraits)
names(datTraits)
## 下面主要是为了防止临床表型与样本名字对不上
sampleNames = rownames(datExpr);
traitRows = match(sampleNames, datTraits$Sample)  
rownames(datTraits) = datTraits[traitRows, 1] 
###确认无误后，删除第一列样本名
datTraits <- datTraits[,-1]


####2.确定最佳beta值###
###选择合适“软阀值（soft thresholding power）”beta，同样的，也是使用教程标准代码即可：
powers = c(c(1:10), seq(from = 12, to=30, by=2))
# Call the network topology analysis function
sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)
#设置网络构建参数选择范围，计算无尺度分布拓扑矩阵

# Plot the results:（画图确定最佳软阈值）
####pdf保存画图
pdf("./Result/Fig5/确定最佳软阈值.pdf",width = 8.3,height = 4.2)
##sizeGrWindow(9, 5)
par(mfrow = c(1,2))
cex1 = 0.9
# Scale-free topology fit index as a function of the soft-thresholding power
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red");
# this line corresponds to using an R^2 cut-off of h 筛选标准。R-square=0.9
abline(h=0.9,col="red")
# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
####结束画图
dev.off()
###查看计算产生的最佳beta值
sft$powerEstimate

####3.一步法构建共表达矩阵
net = blockwiseModules(
  datExpr,
  power = sft$powerEstimate,
  maxBlockSize = 6000,
  TOMType = "unsigned", minModuleSize = 30,
  reassignThreshold = 0, mergeCutHeight = 0.35,
  numericLabels = TRUE, pamRespectsDendro = FALSE,
  saveTOMs = F, 
  verbose = 3
)
table(net$colors) 

###模块可视化
# Convert labels to colors for plotting
mergedColors = labels2colors(net$colors)
table(mergedColors)
# Plot the dendrogram and the module colors underneath
####pdf保存画图
pdf("./Result/Fig5/树图+module.pdf",width = 7,height = 4.5)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Dynamic tree cut",
                    dendroLabels = F, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
####结束画图
dev.off()
## assign all of the gene to their corresponding module 
## hclust for the genes.


###可视化表型数据与基因表达量数据的联系，重构样本聚类树
sampleTree2 = hclust(dist(datExpr), method = "average")
traitColors = numbers2colors(datTraits, signed = FALSE) #用颜色代表关联度
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(datTraits),
                    main = "Sample dendrogram and trait heatmap")




## step 5 (最重要的) 模块和性状的关系
## 这一步主要是针对于连续变量，如果是分类变量，需要转换成连续变量方可使用
# table(datTraits$Time)
if(T){
  nGenes = ncol(datExpr)
  nSamples = nrow(datExpr)
  ####若为文本例如E4-E13则先运行下面转换为包含0和1的混淆矩阵
  # design=model.matrix(~0+ datTraits$Asp)
  # colnames(design)=levels(datTraits$Asp)
  moduleColors <- labels2colors(net$colors)
  # Recalculate MEs with color labels
  MEs0 = moduleEigengenes(datExpr, moduleColors)$eigengenes
  MEs = orderMEs(MEs0); ##不同颜色的模块的ME值矩 (样本vs模块)
  ###若为文本，贼为 design，数值直接 datTraits
  moduleTraitCor = cor(MEs, datTraits , use = "p");
  moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)
  
  sizeGrWindow(10,6)
  # Will display correlations and their p-values 展示模块与表型数据的相关系数和 P值
  textMatrix = paste(signif(moduleTraitCor, 2), "\n(",
                     signif(moduleTraitPvalue, 1), ")", sep = "");
  dim(textMatrix) = dim(moduleTraitCor)
  ###转置后画图，方便拼图，行列转换
  # moduleTraitCor1 <-  t(moduleTraitCor)
  pdf("./Result/Fig5/Module-meat_quality-relationships.pdf",width = 6.5,height = 8)
  par(mar = c(6, 8.5, 3, 3));
  # Display the correlation values within a heatmap plot
  labeledHeatmap(Matrix = moduleTraitCor,
                 xLabels = colnames(moduleTraitCor),
                 yLabels = names(MEs),
                 ySymbols = names(MEs),
                 colorLabels = FALSE,
                 colors = blueWhiteRed(50),
                 textMatrix = textMatrix,
                 setStdMargins = FALSE,
                 cex.text = 0.5,
                 zlim = c(-1,1),
                 main = paste("Module-meat quality relationships"))
  dev.off()
}

### 6:感兴趣性状的模块的具体基因分析  (可以不跑)
###首先计算模块与基因的相关性矩阵 
# names (colors) of the modules
modNames = substring(names(MEs), 3)
geneModuleMembership = as.data.frame(cor(datExpr, MEs, method = "spearman"));
###保存表格
write.csv(geneModuleMembership,"./Result/Fig5/each_module_MM_value.csv")
## 算出每个模块跟基因的皮尔森相关系数矩阵
## MEs是每个模块在每个样本里面的值
## datExpr是每个基因在每个样本的表达量
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples));
names(geneModuleMembership) = paste("MM", modNames, sep="");
names(MMPvalue) = paste("p.MM", modNames, sep="");
### MMPvalue表中的数值为显著性，越小与模块相关性约显著
###保存表格
write.csv(MMPvalue,"./Result/Fig5/each_module_MM_Pvalue.csv")

geneInfo0 = data.frame(ID = colnames(datExpr),
                       moduleColor = mergedColors,
                       geneModuleMembership,
                       MMPvalue)
write.csv(geneInfo0,"./Result/Fig5/代谢物-模板-MM-P.csv",row.names = F)





#结束
dev.off()
rm(list = ls())





