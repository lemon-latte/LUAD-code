# 6. GSEA ----------------------------------------------------------------

file_name <- "07_GSEA"
dir.create(file_name)
setwd(file_name)

gsea.plot = function(res.kegg, top.hall, gene){
  gsdata <- do.call(rbind, lapply(top.hall, enrichplot:::gsInfo, object = res.kegg))
  gsdata$Description = factor(gsdata$Description, levels = top.hall)
  p1 = ggplot(gsdata, aes_(x = ~x)) + xlab(NULL) + theme_classic(14) + 
    theme(panel.grid.major = element_line(colour = "grey92"), 
          panel.grid.minor = element_line(colour = "grey92"), 
          panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank()) + 
    scale_x_continuous(expand = c(0, 0)) +
    scale_color_brewer(palette = "Set1") +
    ggtitle(gene) +
    geom_hline(yintercept = 0, color = "black", size = 0.8) +
    geom_line(aes_(y = ~runningScore, color = ~Description), size = 1) +
    theme(legend.position = "right", legend.title = element_blank(), legend.background = element_rect(fill = "transparent")) +
    ylab("Running Enrichment Score") + 
    theme(axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.line.x = element_blank(),
          text = element_text(face = "bold", family = "Times"))
  i = 0
  for (term in unique(gsdata$Description)) {
    idx <- which(gsdata$ymin != 0 & gsdata$Description == term)
    gsdata[idx, "ymin"] <- i
    gsdata[idx, "ymax"] <- i + 1
    i <- i + 1 }
  p2 = ggplot(gsdata, aes_(x = ~x)) + geom_linerange(aes_(ymin = ~ymin, ymax = ~ymax, color = ~Description)) + xlab(NULL) + ylab(NULL) + 
    theme_classic(14) + theme(legend.position = "none", 
                              axis.ticks = element_blank(), 
                              axis.text = element_blank(), 
                              axis.line.x = element_blank(),
                              text = element_text(face = "bold", family = "Times")) + 
    scale_x_continuous(expand = c(0,0)) + 
    scale_y_continuous(expand = c(0,0)) + 
    scale_color_brewer(palette = "Set1")
  p = aplot::insert_bottom(p1, p2, height = 0.15)
  return(p)
}

exp_xl_count <- read.csv("../00_cleandata/expression_count_TCGA-LUAD.csv", row.names = 1, check.names = F)
exp_GSEA <- exp_xl_count[,risk.train.group$id]
# exp_GSEA <- exp_GSEA[rowSums(exp_GSEA > 0) > ncol(exp_GSEA) * 0.8,] #这里是为了去除表达不连续的基因
# exp_GSEA <- exp_GSEA[rowMeans(exp_GSEA) > 4,]  #去除低表达的基因,colMeans是对每一列取平均值
dim(exp_GSEA) # 25586    85

KEGG <- msigdbr(species = "Homo sapiens", category = "C2")
KEGG <- KEGG %>% subset(gs_subcat == "CP:KEGG") %>% dplyr::select(gs_name, gene_symbol)
Hallmark <- msigdbr(species = "Homo sapiens", category = "H") %>% dplyr::select(gs_name, gene_symbol)

# GSEA_median <- median(GSEA_dt[,symbol])
group_GSEA <- factor(risk.train.group$group, levels = c("low", "high"))

dataExpr <- exp_GSEA
coldata <- data.frame(condition = group_GSEA)
dds <- DESeqDataSetFromMatrix(countData = dataExpr, 
                              colData = coldata, 
                              design= ~condition)
dds1 <- DESeq(dds)
res <- results(dds1, contrast = c('condition', 'high', 'low'))
res <- res %>% as.data.frame() %>% na.omit()
GSEA_FC <- data.frame(SYMBOL = rownames(res), logFC = res$log2FoldChange)

#将基因按照logFC进行从高到低排序，只需要基因列和logFC即可
data_all_sort <- GSEA_FC %>% arrange(desc(logFC))
geneList <-  data_all_sort$logFC #把foldchange按照从大到小提取出来
names(geneList) <- data_all_sort$SYMBOL #给上面提取的foldchange加上对应上ENTREZID
GSEA_result <- GSEA(geneList, TERM2GENE = KEGG, seed = 1)
GSEA_result <- GSEA(geneList, TERM2GENE = Hallmark, seed = 1)
top.kegg = GSEA_result@result
top.kegg = top.kegg[order(top.kegg$p.adjust, decreasing = F),]$Description[1:5]
p = gsea.plot(GSEA_result, top.kegg, "riskScore")
write.csv(data.frame(GSEA_result),file = "GSEA_risk_KEGG.csv",row.names = F)
write.csv(data.frame(GSEA_result),file = "GSEA_risk_HALL.csv",row.names = F)

pdf('GSEA_KEGG_risk.pdf',height = 6, width = 12)
pdf('GSEA_HALL_risk.pdf',height = 6, width = 12)
print(p)
# gseaplot2(GSEA_result, geneSetID = c(2,5,10,14,15), title = "High-risk group", base_size = 14)
# gseaplot2(GSEA_result, geneSetID = c(1,3,4,6,7), title = "Low-risk group", base_size = 14)
dev.off()
setwd("..")
