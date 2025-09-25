
rm(list = ls())
gc()

setwd("/data/home/antao/20231206_ZZZK-20103-11/")
library(Seurat)
library(data.table)
library(magrittr)
library(ggplot2)

# 1.数据整理 ------------------------------------------------------------------

ann <- fread("GSE131907_Lung_Cancer_cell_annotation.txt.gz")
table(ann$Sample_Origin)
# mBrain    mLN    nLN  nLung     PE   tL/B  tLung 
# 29060  21479  37446  42995  20304  12073  45149 
object <- readRDS("GSE131907_Lung_Cancer_raw_UMI_matrix.rds")
exp <- object
lung_control <- c("LUNG_N01",
                  "LUNG_N06",
                  "LUNG_N08",
                  "LUNG_N09",
                  "LUNG_N18",
                  "LUNG_N19",
                  "LUNG_N20",
                  "LUNG_N28",
                  "LUNG_N30",
                  "LUNG_N31",
                  "LUNG_N34")
lung_case <- c("LUNG_T06",
               "LUNG_T08",
               "LUNG_T09",
               "LUNG_T18",
               "LUNG_T19",
               "LUNG_T20",
               "LUNG_T25",
               "LUNG_T28",
               "LUNG_T30",
               "LUNG_T31",
               "LUNG_T34")
exp <- exp[,ann$Index[ann$Sample %in% c(lung_control, lung_case)]]
ann_lung <- ann[ann$Sample %in% c(lung_control, lung_case),] %>% as.data.frame()

# object <- CreateSeuratObject(counts = exp)
rownames(ann_lung) <- ann_lung$Index
ann_lung <- ann_lung[names(object$orig.ident), ]
object$orig.ident <- ann_lung$Sample
object@meta.data$sample <- ann_lung$Sample
object@meta.data$cell <- ann_lung$Cell_type
object@meta.data$group <- ann_lung$Sample_Origin
object[["percent.mt"]] <- PercentageFeatureSet(object, pattern = "^MT-")
object <- NormalizeData(object)
object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000)
# An object of class Seurat 
# 29634 features across 88144 samples within 1 assay 
# Active assay: RNA (29634 features, 2000 variable features)
table(object$orig.ident)
# LUNG_N01 LUNG_N06 LUNG_N08 LUNG_N09 LUNG_N18 LUNG_N19 LUNG_N20 LUNG_N28 LUNG_N30 LUNG_N31 LUNG_N34 LUNG_T06 LUNG_T08 LUNG_T09 LUNG_T18 
# 3194     2839     3380     2528     4628     3870     5798     3411     3884     4241     5222     3426     3765     3840     3705 
# LUNG_T19 LUNG_T20 LUNG_T25 LUNG_T28 LUNG_T30 LUNG_T31 LUNG_T34 
# 4361     4021     4374     4705     4094     5578     3280 

dir.create("1_QC")
pdf('1_QC/QC后小提琴图.pdf',height = 8, width = 30)
VlnPlot(object, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3,group.by = 'orig.ident',pt.size = 0)
dev.off()

my36colors <-c( '#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3','#476D87', '#E95C59', '#E59CC4', 
                '#AB3282', '#23452F', '#BD956A','#8C549C', '#585658', '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', 
                '#58A4C3', '#E4C755', '#F7F398','#AA9A59', '#E63863', '#E39A35','#C1E6F3', '#6778AE', '#91D0BE', 
                '#B53E2B', '#712820', '#DCC1DD','#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963', '#968175')

top10 <- head(VariableFeatures(object), 10)
plot6 <- VariableFeaturePlot(object, pt.size = 2, cols = c("black", "#6778AE"))
# plot7 <- LabelPoints(plot = plot6, points = top10, repel = TRUE)+ NoLegend()
plot7 <- LabelPoints(plot = plot6, points = top10, repel = TRUE)
p <- CombinePlots(plots = list(plot6, plot7), legend = "bottom")
# pdf(paste0("1_QC/visualize high varible genes.pdf"),width=17,height =9)
# print(p)
# dev.off()
pdf(paste0("1_QC/visualize high varible genes.pdf"),width=8,height = 5)
print(plot7)
dev.off()


## 降维

sample_all <- object
sample_all <- ScaleData(sample_all, verbose = FALSE, vars.to.regress = c("nCount_RNA", 'nFeature_RNA'))
sample_all <- RunPCA(sample_all, npcs = 50, verbose = FALSE, do.print = TRUE, 
                     pcs.print = 1:5, genes.print = 5)
save(sample_all, file='sample_all.rda')

dir.create("03_PCA")
pdf(file = "03_PCA/二维PCA细胞分布图.pdf",width = 8, height = 6)
print(DimPlot(sample_all, dims = 1:2, reduction = "pca",group.by = 'orig.ident') )
dev.off()

pdf(file = "03_PCA/Examine and visualize PCA singlecells with ElbowPlot.pdf", width = 6, height = 6)
print(ElbowPlot(sample_all, ndims = 50, reduction = "pca"))
dev.off()

# 置换检验

sample_all <- JackStraw(sample_all, num.replicate = 100, dims = 50)
sample_all@commands$JackStraw.RNA.pca
sample_all <- ScoreJackStraw(sample_all, dims = 1:50)

pdf('03_PCA/PCA置换检验.pdf',height = 8, width = 13)
JackStrawPlot(sample_all, dims = 1:50)
dev.off()

## 降维聚类
sample_all <- RunUMAP(sample_all, reduction = "pca", dims = 1:30)
sample_all <- RunTSNE(sample_all, reduction = "pca", dims = 1:30)
sample_all <- FindNeighbors(sample_all, reduction = "pca", dims = 1:30)
sample_all <- FindClusters(sample_all, resolution = 0.1)

my36colors <-c( '#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3','#476D87', '#E95C59', '#E59CC4', 
                         '#AB3282', '#23452F', '#BD956A','#8C549C', '#585658', '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', 
                         '#58A4C3', '#E4C755', '#F7F398','#AA9A59', '#E63863', '#E39A35','#C1E6F3', '#6778AE', '#91D0BE', 
                         '#B53E2B', '#712820', '#DCC1DD','#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963', '#968175')
                         
plot_umap_sample <- DimPlot(sample_all, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = my36colors,label.size = 6)
plot_umap_cluster <- DimPlot(sample_all, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1,cols = my36colors,
                             label.size = 6)
plot_umap_cell <- DimPlot(sample_all, reduction = "umap", group.by = "cell",pt.size = 1,cols = my36colors,label.size = 6)+ggtitle('')
plot_umap_group <- DimPlot(sample_all, reduction = "umap", group.by = "group",pt.size = 1,cols = my36colors,label.size = 6)+ggtitle('')
plot_sample_cluster <- plot_umap_sample+plot_umap_cluster
pdf(file = "03_PCA/umap_sample_cluster.pdf", width = 10, height = 9)
print(plot_umap_sample)
print(plot_umap_cluster)
print(plot_umap_cell)
print(plot_umap_group)
dev.off()

plot_tsne_sample <- DimPlot(sample_all, reduction = "tsne", group.by = "orig.ident",pt.size = 1,cols = my36colors,label.size = 6)
plot_tsne_cluster <- DimPlot(sample_all, reduction = "tsne", label = TRUE, repel = TRUE,pt.size = 1,cols = my36colors,
                             label.size = 6)
plot_tsne_cell <- DimPlot(sample_all, reduction = "tsne", group.by = "cell",pt.size = 1,cols = my36colors,label.size = 6)+ggtitle('')
plot_tsne_group <- DimPlot(sample_all, reduction = "tsne", group.by = "group",pt.size = 1,cols = my36colors,label.size = 6)+ggtitle('')
plot_sample_cluster <- plot_tsne_sample+plot_tsne_cluster
pdf(file = "03_PCA/tsne_sample_cluster.pdf", width = 10, height = 9)
print(plot_tsne_sample)
print(plot_tsne_cluster)
print(plot_tsne_cell)
print(plot_tsne_group)
dev.off()


dir.create("04_annotion")
features <- c(
  "IGHA2","IGHG3","IGHM","CD79A",
  "RAMP2","FLT1","CLDN5","PECAM1",
  "CDH1","KRT18","KRT19","EPCAM",
  "COL1A2","COL1A1","THY1","DCN",
  "GATA2","MS4A2","KIT",
  "FCGR3A","CD68","MARCO","LYZ",
  "KLRD1","NCAM1","GNLY","NKG7",
  "TRAC","CD3G","CD3E","CD3D"
) %>% unique()

pdf(file = "04_annotion/DotPlot_after.pdf", width = 13, height = 6)
# DotPlot(sample_all, features = features, group.by = 'cell',assay='RNA') + RotatedAxis() 
DotPlot(sample_all, features = features, group.by = 'cell',assay='RNA') +
  theme_bw()+
  theme(panel.grid = element_blank(), 
        axis.text.x=element_text(hjust = 1,vjust=1,size = 15,angle = 45),
        axis.text.y=element_text(hjust = 1,vjust=0.5,size = 15),
  )+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = c('#330066','#336699','#66CC66','#FFCC33'))
dev.off()

sample_all@meta.data$cell_group <- paste0(sample_all@meta.data$cell, " - ", sample_all@meta.data$group)

features <- c("GJB3","RGS20","PTPRH","GPR37","STK32A","CNTNAP2")

dir.create("05_gene")
pdf(file = "各细胞聚类marker基因表达点图.pdf", width = 10, height = 6)
print(DotPlot(sample_all, group.by = 'cell_group', features = features, assay='RNA') + RotatedAxis())
dev.off()

pdf('05_gene/hub-DotPlot-cell_dis.pdf',height = 6.5, width = 8)
DotPlot(sample_all, features = features, group.by = "cell_group", assay='RNA') + RotatedAxis()
dev.off()

pdf('05_gene/hub-DotPlot-cell.pdf',height = 5, width = 8)
DotPlot(sample_all, features = features, group.by = "cell", assay='RNA') + RotatedAxis()
dev.off()

pdf('05_gene/hub-DotPlot-group.pdf',height = 5, width = 8)
DotPlot(sample_all, features = features, group.by = "group", assay='RNA') + RotatedAxis()
dev.off()

### 细胞通讯--------

library(Seurat)
library(SeuratData)
library(tidyverse)
library(CellChat)
library(NMF)
library(ggalluvial)
library(patchwork)
library(ggplot2)
library(svglite)
options(stringsAsFactors = FALSE)
dir.create("06_cellphone")

# 创建cellchat对象


cellchat_group <- SplitObject(sample_all, split.by='group')
object <- cellchat_group[[1]]

cellchat <- createCellChat(object@assays$RNA@data)
meta <- data.frame(cellType = object@meta.data$cell, row.names =  Cells(object))
cellchat <- addMeta(cellchat, meta = meta, meta.name = "cellType")
cellchat <- setIdent(cellchat, ident.use = "cellType") # set "labels" as default cell identity
groupSize <- as.numeric(table(cellchat@idents)) # number of cells in each cell group

# 加载与设定需要的CellChatDB数据库

CellChatDB <- CellChatDB.human
# colnames(CellChatDB$interaction)
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted signaling for cell-cell communication analysis
cellchat@DB <- CellChatDB.use # set the used database in the object
# unique(CellChatDB$interaction$annotation)

# 预处理表达数据以进行细胞间相互作用分析

cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
cellchat <- identifyOverExpressedGenes(cellchat) 
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)

# 推断细胞间相互作用网络与分析

# dir.create("06_cellphone")
#根据表达值推测细胞互作的概率（cellphonedb是用平均表达值代表互作强度）。
cellchat <- computeCommunProb(cellchat, raw.use = FALSE, population.size = TRUE) #如果不想用上一步PPI矫正的结果，raw.use = TRUE即可。
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 10)
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "06_cellphone/net_lr_Control.csv")

cellchat <- computeCommunProbPathway(cellchat)
df.netp <- subsetCommunication(cellchat, slot.name = "netP")
write.csv(df.netp, "06_cellphone/net_pathway_Control.csv")


#统计细胞和细胞之间通信的数量（有多少个配体-受体对）和强度（概率）
cellchat <- aggregateNet(cellchat)
#计算每种细胞各有多少个
groupSize <- as.numeric(table(cellchat@idents))

pdf('06_cellphone/cellphone_Control.pdf',height = 7, width = 15)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= T, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Interaction weights/strength")
# ggsave("8.cellphone-all.pdf", width = 16, height = 8)
dev.off()
# save as TIL/net_number_strength.pdf

mat <- cellchat@net$count

pdf('06_cellphone/cellphone-number_Control.pdf',height = 4, width = 13)
par(mfrow = c(1,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  # i = 1
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, arrow.width = 0.2, 
                   arrow.size = 0.1, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

pdf('06_cellphone/cellphone-weight_Control.pdf',height = 4, width = 13)
mat <- cellchat@net$weight
par(mfrow = c(1,4), xpd=T)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, arrow.width = 0.2,
                   arrow.size = 0.1, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()


