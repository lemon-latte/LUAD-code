
## IC50
pacman::p_load(oncoPredict, data.table, gtools, reshape2, ggpubr, aplot)

# 10.IC50 ------------------------------------------------------------------

if(! dir.exists("08_IC50")){
  dir.create("08_IC50")
}


options(stringsAsFactors = F)

th=theme(axis.text.x = element_text(angle = 45,vjust = 0.5))
dir='D:/00_1741/01_Database//GDSC/DataFiles/Training Data/'
# GDSC2_Expr = readRDS(file=file.path(dir,'CTRP2_Expr (RPKM, not log transformed).rds'))
GDSC2_Expr = readRDS(file=file.path(dir,'GDSC2_Expr (RMA Normalized and Log Transformed).rds'))
GDSC2_Res = readRDS(file = file.path(dir,"GDSC2_Res.rds"))
GDSC2_Res <- exp(GDSC2_Res) 
dim(GDSC2_Res)

testExpr <- exp_xl_fpkm[,risk.train.group$id] %>% as.matrix()

calcPhenotype(trainingExprData = GDSC2_Expr,
              trainingPtype = GDSC2_Res,
              testExprData = testExpr,
              batchCorrect = 'eb',  #   "eb" for ComBat  
              powerTransformPhenotype = TRUE,
              removeLowVaryingGenes = 0.2,
              minNumSamples = 10, 
              printOutput = TRUE, 
              removeLowVaringGenesFrom = 'rawData' )


exp_ic50 <- read.csv("08_IC50/01_DrugPredictions.csv", row.names = 1, check.names = F)
exp_ic50 <- na.omit(exp_ic50)


exp_ic50 <- exp_ic50[risk.train.group$id,]
exp_ic50 <- data.frame(group = risk.train.group$group, riskscore = risk.train.group$riskScore ,exp_ic50, check.names = F)
exp_ic50$group <- factor(exp_ic50$group, levels = c("low", "high"))
write.csv(exp_ic50,"08_IC50/02_exp_ic50_risk.csv")


outTab <- data.frame()
for (Drug in colnames(exp_ic50)[-c(1:2)]) {
  x <- as.numeric(exp_ic50[,2])
  y <- as.numeric(exp_ic50[,Drug])
  corT <- cor.test(x,y,method = "spearman")
  cor <- corT$estimate
  pvalue <- corT$p.value
  if(pvalue < 0.05){
    outVector <- cbind("riskScore", Drug, cor, pvalue)
    outTab <- rbind(outTab,outVector)
  }
}
outTab <- outTab[abs(outTab$cor %>% as.numeric()) >= 0.3,]
outTab <- outTab[outTab$pvalue %>% as.numeric() < 0.05,]
outTab <- outTab[order(abs(outTab$cor %>% as.numeric()), decreasing = T),]
write.table(outTab, file = "08_IC50/03_drugCor.txt", sep = "\t", row.names = F, quote = F)




pic_fun <- function(exp,drug){
  p <- ggplot(exp,aes(x=group,y=exp_ic50[,drug], fill = group),palette = "jco", add = "jitter")+
    geom_violin(trim=FALSE,color="white") + 
    geom_boxplot(width=0.2,position=position_dodge(0.9))+ 
    scale_fill_manual(values=c("#53A85F","#E95C59"))+ 
    stat_compare_means(
      label = "p.signif",
      bracket.size = 0.8,
      size = 10,
      # label.y = 1800,
      label.x = 1.5
    ) +
    labs(x = "", title = i, y = i) +
    theme(
      axis.line = element_line(size = 1, colour = "black"),
      axis.ticks = element_line(colour = "black", size = 1),
      axis.title = element_text(size = 20, hjust = 0.5, colour = "black"),
      axis.text = element_text(size = 20, color = "black"),
      panel.background = element_rect(fill = NA),
      legend.position = "NA"
    )
  print(p)
}

# pic <- list()
# for (i in colnames(exp_ic50)[-c(1:2)]) {
#   pic[[i]] <- pic_fun(exp_ic50, i)
# }
# 
# pdf(file='calcPhenotype_Output/drug_high_low.pdf',height = 7,width = 7)
# print(pic)
# dev.off()

cor <- cor(exp_ic50$riskscore, exp_ic50[,outTab$Drug], method = "spearman") %>% t() %>% as.data.frame()
cor$drug <- rownames(cor)
# cor <- cor[order(abs(cor$V1), decreasing = T),] %>% as.data.frame()
write.csv(cor, "08_IC50/04_cor_risk_drug.csv")

mytheme_gg <- theme(plot.subtitle    = element_text(vjust = 1,size = 20, hjust = 0.5,colour = "black"),
                    plot.caption     = element_text(vjust = 1,size = 20, hjust = 0.5,colour = "black"),                                            
                    axis.line        = element_line(size = 1,colour = "black"),
                    axis.ticks       = element_line(colour = "black", size = 1),
                    axis.title       = element_text(size = 20, hjust = 0.5,colour = "black"),
                    axis.text        = element_text(size = 20,colour = "black", hjust = 0.5), #label of axis
                    plot.title       = element_text(size = 20, colour = "black",hjust = 0.5),
                    # legend.position  = "top",
                    legend.text      = element_text(size = 15, hjust = 0.5,colour = "black"),
                    legend.title     = element_text(size = 15, hjust = 0.5,colour = "black"),
                    panel.grid.major=element_blank(),
                    panel.grid.minor=element_blank(),
                    panel.border = element_rect(fill=NA,color="black", size=1.5, linetype="solid"),
                    panel.background = element_rect(fill = NA), #backgroud
                    plot.background  = element_rect(colour = NA), #background
                    panel.grid       = element_line(colour = "grey90")) #background line

point_pic <- function(i,j){
  # k <- paste0("group_",i)
  p_point <- ggplot(exp_ic50, aes(x = exp_ic50[,i], y = exp_ic50[,j]))+
    geom_point(size = 2) +
    # scale_fill_manual(values=c("#53A85F","#E95C59"))+
    labs(title = paste0(i, " & ", j)) +
    xlab(i) +
    ylab(j) +
    geom_smooth(method = "lm", se=TRUE, size=1.2, fill = "pink",
                color="black", formula = y ~ x)+
    stat_cor(data=exp_ic50, method = "spearman",size = 10, color = "#476D87")+
    mytheme_gg
  
  
  p_box <- ggplot(exp_ic50,aes(x=group,y=exp_ic50[,j]),palette = "jco", add = "jitter")+
    geom_boxplot(aes(fill=group),position=position_dodge(0.5),width=0.6)+
    scale_fill_manual(values=c("#53A85F","#E95C59"))+
    stat_compare_means(
      label = "p.signif",
      bracket.size = 0.8,
      size = 10,
      label.y = (max(exp_ic50[,j])-max(exp_ic50[,j])*0.1),
      label.x = 1.5,
      method = "wilcox.test"
    ) +
    theme_minimal()+
    theme(axis.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.position  = "none")
  print(p_point %>% insert_right(p_box,0.2) )
}


for (i in c("riskscore")) {
  # data1 <- point_gene_ic50_cor[point_gene_ic50_cor$Gene == i,]
  box_pic <- list()
  for (j in outTab$Drug) {
    box_pic[[j]] <- point_pic(i,j)
  }
  pdf(file = paste0("08_IC50/", i, "_drug.pdf"), height=8, width=10)
  print(box_pic)
  dev.off()
}
setwd("..")
