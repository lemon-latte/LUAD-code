# 2. WGCNA ----------------------------------------------------------------

pacman::p_load(GSEABase, GSVA, RColorBrewer, tibble, cowplot, tidyr, msigdbr, xCell, immunedeconv, tidyverse) 
pacman::p_load(ggplot2, ggpubr, aplot, ggvenn, psych, ggcorrplot, corrplot, pROC, UpSetR, patchwork, VennDiagram, eulerr, ggcor, ggunchained, ggrepel) 
pacman::p_load(survival, UpSetR, glmnet, survivalROC, timeROC, survminer, pheatmap, rms, regplot)

file_name <- "02_WGCNA"; dir.create(file_name); setwd(file_name)

library(WGCNA)
options(stringsAsFactors = FALSE)
# Thread
enableWGCNAThreads()

## 2.0 ssGSEA_score-------------------------------------

## Creating gmt files
gene <- readLines("../../01_rawdata/02_gene/MTDMRGs.txt")
gset <- c("MTDM","NA",gene)
gset <- gset %>% as.data.frame() %>% t()
write.table(gset,file = "../../01_rawdata/02_gene/MTDM.gmt",sep = "\t",row.names = F,col.names = F,quote = F)

## Calculate Score

GSE_accession = "TCGA-LUAD"
exp_xl <- read.csv("../00_cleandata/expression_fpkm_TCGA-LUAD.csv", row.names = 1, check.names = F)
group_xl <- read.csv("../00_cleandata/group_TCGA-LUAD.csv")
rownames(group_xl) <- group_xl$sample
group_xl$group <- factor(group_xl$group, levels = c("Control", "Case"))

exp_ssGSEA <- exp_xl %>% as.matrix()
gene_gmt <- getGmt("../../01_rawdata/02_gene/MTDM.gmt")
score <- gsva(expr = exp_ssGSEA,
              gset.idx.list = gene_gmt,
              kcdf = "Gaussian" ,#"Gaussian" for logCPM,logRPKM,logTPM, "Poisson" for counts
              verbose = T,
              method = "ssgsea"
)

dataExpr <- exp_xl %>% t() %>% as.data.frame()
dataTraits <- data.frame(t(score))
dataTraits$group <- ifelse(group_xl$group == "Control", 0, 1)
dataTraits <- dataTraits %>% as.matrix()
colnames(dataTraits) <- c("MTDM_Score", "Case")
# save(dataExpr, dataTraits, file = paste0("00_",GSE_accession, "_", colnames(dataTraits)[1],"WGCNA_dt.rda"))
save(dataExpr, dataTraits, file = paste0("00_",GSE_accession, "_WGCNA_dt.rda"))
# load("00_GSE28042_WGCNA_dt.rda")
write.csv(dataTraits, file = paste0("00_",GSE_accession, "_dataTraits.csv"), row.names = T)


data <- data.frame(group = group_xl$group, dataTraits, check.names = F)
pdf(file=paste0("00_",GSE_accession, "_dataTraits_box.pdf"),height = 5,width = 7)
# pdf(file=paste0("00_",GSE_accession,  "_", colnames(dataTraits)[1], "_box.pdf"),height = 5,width = 7)
ggplot(data,aes(x=group,y=data[,colnames(dataTraits)[1]]),palette = "jco", add = "jitter")+
  geom_boxplot(aes(fill=group),position=position_dodge(0.5),width=0.6)+
  stat_compare_means(
    label = "p.signif",
    bracket.size = 0.8,
    size = 13,
    label.y = max(data[,2])*0.9,
    label.x = 1.5,
    method = "wilcox.test"
  ) +
  labs(x = "", y = colnames(dataTraits)[1]) +
  scale_fill_manual(values = c("#00A087FF","#DC0000FF")) +
  theme(
    axis.line = element_line(size = 1, colour = "black"),
    axis.ticks = element_line(colour = "black", size = 1),
    axis.title = element_text(size = 20, hjust = 0.5, colour = "black"),
    axis.text = element_text(size = 20, color = "black"),
    panel.background = element_rect(fill = NA),
    legend.position = "NA"
  )

dev.off()

## 2.0 KM --------------------------------------------------------------------------------------------------------



sur_xl <- fread("../../01_rawdata/01_data/TCGA-LUAD/TCGA-LUAD.survival.tsv") %>% as.data.frame()
rownames(sur_xl) <- sur_xl$sample
sur_xl <- sur_xl[,c(2,4)]
colnames(sur_xl) <- c("fustat", "futime") 
sur_xl$futime <- sur_xl$futime/365
km_sample <- Reduce(intersect, list(group_xl$sample[group_xl$group == "Case"], rownames(sur_xl)))


cox_train <- data.frame(cox_train[km_sample,], t(exp_xl_fpkm[cox_gene, km_sample] %>% na.omit()), check.names = F)

sur_xl <- read.csv("../00_cleandata/", row.names = 1)
km_sample <- Reduce(intersect, list(group_xl$sample[group_xl$group == "Case"], sur_xl$sample))

km_dt <- data.frame(sur_xl[km_sample,], dataTraits[km_sample,], check.names = F)

i = 1
sur_cut <- surv_cutpoint(km_dt, time = "futime",
                         event = "fustat", 
                         variables = colnames(dataTraits)[i], 
                         minprop = 0.3
)
sur_cat <- surv_categorize(sur_cut)
diff_train=survdiff(Surv(futime, fustat) ~ sur_cat[,3], data = sur_cat)
pValue=1-pchisq(diff_train$chisq,df=1)
pValue=round(pValue,5)
fit_train <- survfit(Surv(futime, fustat) ~ sur_cat[,3], data = sur_cat)
# fit_train <- survfit(Surv(futime, fustat) ~ group, data = km_dt)
summary(fit_train)
km_dt <- cbind(km_dt,group = sur_cat[,3]) %>% as.data.frame()
write.csv(km_dt, file=paste0("00_",GSE_accession,  "_", colnames(dataTraits)[1], "_KM.csv"), row.names = T)

pdf(file=paste0("00_", GSE_accession, "_dataTraits_KM.pdf"),height = 9,width = 9)
ggsurvplot(fit_train,
           # conf.int=TRUE,
           pval=T,
           pval.size = 8,
           risk.table=TRUE,
           xlab="Time (years)",
           legend.labs=c("High", "Low"),
           legend.title=colnames(dataTraits)[i],
           # linetype = lty,
           palette = c( "#E95C59", "#6D9EC1"),
           title=paste0("Kaplan-Meier Curve for Survival"),
           xlim = c(0,10),
           break.x.by = 1,
           font.title = c(20),
           font.x = c(25),
           font.y = c(25),
           font.tickslab = c(20),
           font.legend = c(20),
           risk.table.col = "strata", 
           # risk.table.y.text.col = TRUE, #颜色风险表文本注释（按层）
           # risk.table.y.text = FALSE, #在风险表图例中的文本注释中显示条形而不是名称
           risk.table.height = 0.25,
           risk.table.title="Number",
           fontsize=6,#风险表字体
           ggtheme = theme_classic2(base_size=22),
           # surv.median.line = "hv"
)  
dev.off()

dataExpr <- dataExpr[km_sample,]
dataTraits <- dataTraits[km_sample,]

## 2.0 Disease traits-------------------------------------------

## Check if the missing values of all genes and samples are low enough
gsg = goodSamplesGenes(dataExpr, verbose = 3);
if (!gsg$allOK){
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:",
                     paste(names(dataExpr)[!gsg$goodGenes], collapse = ",")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:",
                     paste(rownames(dataExpr)[!gsg$goodSamples], collapse = ",")));
  # Remove the offending genes and samples from the data:
  dataExpr = dataExpr[gsg$goodSamples, gsg$goodGenes]
}
nGenes = ncol(dataExpr)  # 13888
nSamples = nrow(dataExpr)  # 497
dim(dataExpr)

## 2.1 Sample clustering---------------------------------------

sampleTree = hclust(dist(dataExpr), method = "average")
traitColors = numbers2colors(dataTraits[,1], signed =FALSE)

pdf(file = "01_Sample_cluster_before.pdf", width = 12, height = 6)
par(mar = c(0,4,2,0),xpd=F)
plotDendroAndColors(sampleTree, traitColors,
                    groupLabels = colnames(dataTraits)[1],
                    main = "Sample dendrogram and trait heatmap",
                    dendroLabels = F, ## Display sample name or not
                    # abHeight = 120,
                    # abCol = "red"
)
dev.off()


clust <- cutreeStatic(sampleTree, cutHeight = 120, minSize = 10)
table(clust)
deleetsample <- (clust==0)
rownames(dataExpr)[deleetsample]
# "GSM693751" "GSM693752" "GSM693754" "GSM693820" "GSM693823"
keepSamples <- (clust==1)
keepSamples <- rownames(sur_xl)[keepSamples]
dataExpr <- dataExpr[keepSamples, ]
dataTraits <- dataTraits[keepSamples, ]
nGenes <- ncol(dataExpr)
nSamples <- nrow(dataExpr)
sampleTree = hclust(dist(dataExpr), method = "average")
traitColors = numbers2colors(dataTraits, signed =FALSE)
sur_xl <- sur_xl[keepSamples,]
exp_xl <- exp_xl[,keepSamples]

pdf(file = "01_Sample_cluster_after.pdf", width = 12, height = 6)
par(mar = c(0,4,2,0),xpd=F)
plotDendroAndColors(sampleTree, traitColors,
                    groupLabels = colnames(dataTraits),
                    main = "Sample dendrogram and trait heatmap",
                    # dendroLabels = F, ## Display sample name or not
)
dev.off()

## 2.2 power----------------------------------

allowWGCNAThreads() # maximum thread
enableWGCNAThreads(nThreads = 15)   
powers =seq(from = 1, to=20, by=1)  
sft = pickSoftThreshold(dataExpr, powerVector = powers,  verbose = 1) 

pdf('02_Soft.Threshold.pdf',width = 10,height = 6)
par(mfrow = c(1,2))
cex1 = 0.85
### Fit Index
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
abline(h=cex1,col="red") #可以修改
### Mean Connectivity
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()

## 2.3 Adjacency matrix transformation-----------------------------

softPower = sft$powerEstimate; print(softPower) # Best power value
# softPower = 5 # 5
adjacency = adjacency(dataExpr, power = softPower)

## 2.4 TOM matrix--------------------------------------------------

TOM = TOMsimilarity(adjacency) 
dissTOM = 1-TOM  # dissimilarity matrix
save(dissTOM,file='dissTOM.Rdata')
load('dissTOM.Rdata')
# load("00_GSE30529_MDM-ScoreWGCNA_dt.rda")

## 2.5 Gene clustering--------------------------------

geneTree = hclust(as.dist(dissTOM), method = "average")
# save(geneTree,file='geneTree.Rdata')
#load('geneTree.Rdata')
# pdf(file="03_Gene.cluster.pdf",width=6,height=5)
# # png(file="Fig3.Gene.cluster.png",width=600,height=500)
# plot(geneTree, xlab="", sub="", main = "Gene clustering on TOM-based dissimilarity",
#      labels = FALSE, hang = 0.04)
# dev.off()

## 2.6 Dynamic cutting module identification------------------------------

minModuleSize = 100  
dynamicMods = cutreeDynamic(dendro = geneTree, distM = dissTOM,
                            deepSplit = 2, pamRespectsDendro = FALSE,
                            minClusterSize = minModuleSize) ## deepSplit:2~4
#save(dynamicMods,file='dynamicMods.Rdata')
# load('dynamicMods.Rdata')
table(dynamicMods)
dynamicColors = labels2colors(dynamicMods)
table(dynamicColors)
pdf(file="03_DynamicTree.pdf",width=7,height=5)
plotDendroAndColors(geneTree, dynamicColors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors")
dev.off()

# load(file="geneTree.Rdata")
# load(file="dynamicMods.Rdata")
# load(file="dataExpr.Rdata")

## 2.7 Similar module clustering--------------------------------------------

dynamicColors = labels2colors(dynamicMods)
table(dynamicColors)
MEList = moduleEigengenes(dataExpr, colors = dynamicColors)
MEs = MEList$eigengenes
# MEs = MEList$eigengenes[,-5]

# If not merged, run the next two lines
moduleColors = MEList$validColors
table(moduleColors)

MEDiss = 1-cor(MEs);
METree = hclust(as.dist(MEDiss), method = "average")

pdf('04_merge.cluster.pdf',width = 7,height = 5)
par(mar=c(2,3,3,3))
#png('Fig4.merge.cluster.png',width = 600,height = 400)
plot(METree, main = "Clustering of module eigengenes",
     xlab = "", sub = "")
# MEDissThres = 0.4
# abline(h=MEDissThres, col = "red")
dev.off()

## 2.8 Merge Similar Modules------------------------------------------
merge = mergeCloseModules(dataExpr, dynamicColors, cutHeight = MEDissThres, verbose = 3)  
mergedColors = merge$colors
mergedMEs = merge$newMEs  # 13
pdf(file="03_DynamicTree_merge.pdf",width=6.5,height=5)
plotDendroAndColors(geneTree, cbind(dynamicColors,mergedColors),c("Dynamic Tree Cut","Merged dynamic"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors")
dev.off()

moduleColors = mergedColors
table(moduleColors)
colorOrder = c("grey", standardColors(30))
moduleLabels = match(moduleColors, colorOrder)-1
MEs = mergedMEs

## 2.9 Module and trait data heatmap-----------------------------------------

nGenes = ncol(dataExpr)
nSamples = nrow(dataExpr)
moduleTraitCor = cor(MEs, dataTraits[,1], use = "p")
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)
textMatrix = paste(signif(moduleTraitCor, 2), "\n(",
                   signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) = dim(moduleTraitCor)
write.table(moduleTraitPvalue,'05_moduleTraitPvalue.txt',sep = '\t',quote = F,row.names = T)
write.table(moduleTraitCor,'05_moduleTraitCor.txt',sep = '\t',quote = F,row.names = T)
pdf(file="05_Module_trait.pdf",width=7,height=8)
par(mar = c(3, 8, 3, 1))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = colnames(dataTraits)[1],
               xLabelsAngle = 0,
               xLabelsAdj = 0.5,
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(500),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text =0.8,
               main = paste("Module-trait relationships"))
dev.off()

## 2.10 Output genes for each module--------------------------------
for (mod in 1:nrow(table(moduleColors)))
{  
  modules = names(table(moduleColors))[mod]
  probes = colnames(dataExpr)
  inModule = (moduleColors == modules)
  modGenes = probes[inModule]
  write.table(modGenes, file =paste0('06_WGCNA.',modules,".txt"),sep=",",row.names=F,col.names=F,quote=F)
}

setwd("..")
