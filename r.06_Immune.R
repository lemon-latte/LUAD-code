
## Immune--ssGSEA
pacman::p_load(GSEABase, GSVA, RColorBrewer, tibble, cowplot, tidyr, msigdbr, xCell, immunedeconv, tidyverse) 


# 7.免疫浸润-ssGESA ----------------------------------------------------------------------------------------------------------

if(! dir.exists("06_Immune")){
  dir.create("06_Immune")
}

#表达数据

exp_xl_fpkm <- read.csv("00_cleandata/expression_fpkm_TCGA-LUAD.csv", row.names = 1, check.names = F)
group_xl <- read.csv("00_cleandata/group_TCGA-LUAD.csv")
rownames(group_xl) <- group_xl$sample
group_xl$group <- factor(group_xl$group, levels = c("Control", "Case"))

data <- exp_xl_fpkm[,risk.train.group$id]

#分组

Group <- risk.train.group

#背景免疫细胞
gmtFile="D:/00_Laborer/00_1741/01_Database/00_code/Immunity/mmc3.gmt"

## 14.1 分析免疫细胞含量
#载入背景基因
geneSet=getGmt(gmtFile,
               geneIdType=SymbolIdentifier())

## 7.1 开始ssGSEA分析,数据一定要是矩阵，不是数据框--------
ssgseaScore=gsva(as.matrix(data), geneSet, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE) #"Gaussian" for logCPM,logRPKM,logTPM, "Poisson" for counts
# ssgseaScore = xcell %>% as.data.frame()
# rownames(ssgseaScore) <- ssgseaScore$cell_type
# ssgseaScore <- ssgseaScore[,-1]
range(ssgseaScore)
ssgseaScore <- ssgseaScore[,risk.train.group$id]

ssgseaOut <- data.frame(t(ssgseaScore), check.names = F)
ssgseaOut <- data.frame(group = Group$group, ssgseaOut, check.names = F)
ssgseaOut$group <- factor(ssgseaOut$group, levels = c("low", "high"))

## 7.2 整理数据格式-----
result1 <- ssgseaOut
write.csv(result1,"06_Immune/00_ssGSEA_result.csv")
#根据风险组排序
# re1 <- result1[order(result1[,1],decreasing = T),]
re1 <- result1[order(result1[,1]),]
# re1 <- result1

colnames(re1)[1] <- "Type"

#查看高低风险组个有几个
table(re1$Type)  
# low high 
# 248  249 

#去除分组信息
re2 = re1[,-1]       #含有分组信息的数据。
mypalette <- colorRampPalette(brewer.pal(8,"Set1"))
dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
#提取数据
dat_group = gather(re1,Cell_type,Proportion,-Type )
#合并分组
dat = cbind(dat_cell,dat_group$Type)
colnames(dat)[4] <- "Type"

## 7.3 组免疫细胞的差异###################

box=dat
box$Cell_type <- factor(box$Cell_type, levels = colnames(re1)[-1])

Controlnumber <- table(re1$Type)[1]
d <- c()
e <- c()
for(i in colnames(re1)[-1]){
  a = mean(re1[c(1:Controlnumber),i])
  b = mean(re1[-c(1:Controlnumber),i])
  pa <-  wilcox.test(re1[c(1:Controlnumber),i],re1[-c(1:Controlnumber),i])
  p = pa$p.value
  c = if_else(p>0.05,"black",if_else(a>b,"#68A180","#8C549C"))
  d <- c(d,c)
  e <- c(e,c,c)
}

pdf(file="06_Immune/01_ssGSEAbox.pdf",width=14,height=7,onefile=FALSE)
ggplot(box,aes( x = Cell_type,y = Proportion, fill = Type)) + #fill按照分组区分颜色
  geom_boxplot(alpha=0.7, col = e) + #绘制箱线图
  scale_fill_manual(values=c("#53A85F","#E95C59"))+ #自定义分组颜色
  #scale_x_discrete()+
  labs(x = "Cell Type", y = "Immune cell Score")+
  theme_bw() + #主题
  theme(#plot.margin=unit(rep(3,4),'lines'), #画布边界
    legend.position = 'top',#图例在上'top','bottom','right','left'
    text = element_text(size = 20), #文本字体
    axis.line = element_line(color = "black"),
    axis.title = element_text(face="bold",size = 22), #xy轴标题
    axis.text.x=element_text(size = 16, vjust = 1, hjust = 1, angle = 45,colour = d),#x轴文本字体大小，角度，下移0.5
    axis.text.y=element_text(size = 12),
    panel.border = element_blank(),
    panel.background = element_blank(),
    panel.grid.major =element_blank(),
    panel.grid.minor = element_blank()) + #去边框，去背景
  stat_compare_means(label = "p.signif", method = "wilcox.test", hide.ns = T, size = 6)
dev.off()

## 7.4 免疫细胞相关性----------------

cor <- corr.test(re2, method = "spearman")

m = par(no.readonly = T)
pdf(file="06_Immune//02_cor_imm.pdf",width = 10,height = 10)
# corrplot(corr = cor$r,
#          p.mat = cor$p,
#          diag = F,
#          method = "number",
#          type = "lower",
#          cl.pos = "r",
#          tl.pos = "l",
#          insig="blank",
#          col = colorRampPalette(c("#476D87", "pink", "#E95C59"))(100)
#          # col = "black"
# )
corrplot(corr = cor$r,
         p.mat = cor$p,
         add = F,
         diag = T,
         method = "square",
         type = "upper",
         sig.level = c(0.001, 0.01, 0.05),
         insig = 'label_sig',
         # cl.pos = "n",
         tl.pos = "td",
         pch.cex = 1,
         col = colorRampPalette(c("#476D87", "pink", "#E95C59"))(100))
dev.off()



## 7.5 免疫细胞和hub基因----------------

library(ggcorrplot)

rownames(re2) == risk.train.group$id

cor_hub_imm <- corr.test(re2[risk.train.group$id,d != "black"],
                         risk.train.group[,4:(ncol(risk.train.group)-1)], 
                         method = "spearman", adjust="BH")
write.csv(cor_hub_imm$r, file = "06_Immune/03_hub_imm_cor.csv")
write.csv(cor_hub_imm$p, file = "06_Immune/03_hub_imm_pvalue.csv")


max(cor_hub_imm$r) # 0.5941305
min(cor_hub_imm$r) # -0.4489545

exp_imm <- re2[risk.train.group$id,d != "black"]
exp_hub <- risk.train.group[,4:(ncol(risk.train.group)-1)]

pdf('06_Immune/04_cor_hub_imm.pdf',height = 8,width = 18)
quickcor(exp_hub,exp_imm,method="spearman",cor.test = T)+ 
  #geom_circle2()+ 
  geom_star(n = 4)+
  theme(text = element_text(size = 13),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        #legend.position=c(0.9,0.9),
        legend.position="right",
        legend.text=element_text(size = 13))+
  scale_fill_gradient2(low = "#6D9EC1", high = "#FF7F00")+ 
  # geom_mark(r = NA,size = 5) + #框内显著性
  geom_mark(size = 5) + #框内显著性
  #geom_cross()+ 
  scale_size_manual(values = c(2, 0.5, 2)) +
  scale_colour_manual(values = c("#FF9933", "#6D9EC1", "white"))
dev.off()


