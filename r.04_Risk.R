# 4. Prognostic model-train ----------------------------------------------------------------------------------------------------------

pacman::p_load(survival, UpSetR, glmnet, survivalROC, timeROC, survminer, pheatmap, rms, regplot, kableExtra)

file_name <- "04_Risk"
dir.create(file_name)
setwd(file_name)

GSE_accession = "TCGA-LUAD"

## 4.1 data---------------------------------

exp_xl_fpkm <- read.csv("../00_cleandata/expression_fpkm_TCGA-LUAD.csv", row.names = 1, check.names = F)
group_xl <- read.csv("../00_cleandata/group_TCGA-LUAD.csv")
rownames(group_xl) <- group_xl$sample
group_xl$group <- factor(group_xl$group, levels = c("Control", "Case"))

cox_gene <- gene_enrich
sur_xl <- as.data.frame(sur_xl)
rownames(sur_xl) <- sur_xl$sample
cox_train <- sur_xl[,c(2,4)]
colnames(cox_train) <- c("fustat", "futime") 
cox_train$futime <- cox_train$futime/365
km_sample <- Reduce(intersect, list(group_xl$sample[group_xl$group == "Case"], rownames(sur_xl)))
cox_train <- data.frame(cox_train[km_sample,], t(exp_xl_fpkm[cox_gene, km_sample] %>% na.omit()), check.names = F)
write.csv(cox_train, file = "00.cox_train.csv")

## 4.2 single cox ----------------------------------------------------------

pFilter = 0.01
outTab = data.frame()
for (i in colnames(cox_train[, 3:ncol(cox_train)])) {
  cox <- coxph(Surv(futime, fustat) ~ cox_train[,i], data = cox_train)
  coxSummary = summary(cox)
  coxP = coxSummary$coefficients[, "Pr(>|z|)"]
  outTab = rbind(outTab, cbind(id = i, z = coxSummary$coefficients[, "z"], 
                               HR = coxSummary$conf.int[,"exp(coef)"], 
                               HR.95L = coxSummary$conf.int[, "lower .95"], 
                               HR.95H = coxSummary$conf.int[,"upper .95"], 
                               pvalue = coxSummary$coefficients[, "Pr(>|z|)"]))}
outTab = outTab[is.na(outTab$pvalue) == FALSE, ]
outTab = outTab[order(as.numeric(as.vector(outTab$pvalue))), ]
write.table(outTab, file = "01.uniCoxResult.txt", sep = "\t", row.names = F, quote = F)
sigTab = outTab[as.numeric(as.vector(outTab$pvalue)) < pFilter, ] # 22个
write.table(sigTab, file = "01.uniCoxResult.Sig.txt", sep = "\t", row.names = F, quote = F)
sigGenes = c("futime", "fustat")
sigGenes = c(sigGenes, as.vector(sigTab[, 1]))
uniSigExp = cox_train[, sigGenes]
uniSigExp = cbind(id = row.names(uniSigExp), uniSigExp)
write.table(uniSigExp, file = "01.uniSigExp.txt", sep = "\t", row.names = F, quote = F)

## 4.2 Forest---

univariateCox_Result=read.table("01.uniCoxResult.Sig.txt",header=T,sep="\t",row.names=1,check.names=F)
# univariateCox_Result <- univariateCox_Result[sigPH$id,]
p.value<-sprintf("%.3f", univariateCox_Result[,5])
#wald.test<-signif(x$wald["test"], digits=2)
Coefficient<-sprintf("%.2f", univariateCox_Result[,1]);#coeficient beta
HR <-sprintf("%.2f", univariateCox_Result[,2]);#exp(beta)
HR.confint.lower <- sprintf("%.2f", univariateCox_Result[,3])
HR.confint.upper <- sprintf("%.2f", univariateCox_Result[,4])
HR.combine <- paste0(HR, " (",
                     HR.confint.lower, "-", HR.confint.upper, ")")
rescox.temp.1<-cbind(HR, HR.confint.lower,HR.confint.upper,HR.combine,p.value)
names(rescox.temp.1)<-c("HR", "HR.confint.lower", "HR.confint.upper",'HR.combine',
                        "p.value")
rownames(rescox.temp.1) <- rownames(univariateCox_Result)

univOut_sig.plot.univar <- rescox.temp.1
gene <- rownames(univOut_sig.plot.univar)
hr <- univOut_sig.plot.univar[,1]
hrLow <- univOut_sig.plot.univar[,2]
hrHigh <- univOut_sig.plot.univar[,3]
Hazard.ratio <- univOut_sig.plot.univar[,4]
pVal <- univOut_sig.plot.univar[,5]

pdf(file = '01.Forest_singlecox.pdf',height = 40,width = 9)
n <- nrow(univOut_sig.plot.univar)
nRow <- n+1
ylim <- c(1,nRow)
layout(matrix(c(1,2,3),nc=3),width=c(3,2.5,1))
xlim = c(0,3)
par(mar=c(4,2.5,2,1))
layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
text.cex=1.8
text(0,n:1,gene,adj=0,cex=text.cex)
text(1.5,n:1,pVal,adj=1,cex=text.cex);text(1.5,n+1,'pvalue',cex=text.cex,font=2,adj=1)
text(3.1,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,font=2,adj=1,)
highlim <- max(as.numeric(hrHigh)) %>% ceiling()
par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
# xlim = c(max(c(0,min(as.numeric(hrLow))))-0.1,highlim)
xlim = c(0,highlim)
plot(0,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio",cex.lab=2)
arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="black",lwd=2.5)
abline(v=1,col="black",lty=2,lwd=2)
boxcolor = ifelse(as.numeric(hr) > 1, '#E95C59', '#6D9EC1')
points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=3)
axis(1, lwd = 1.5,cex.axis=text.cex,cex.lab=1.5)
dev.off()  

## 4.3 PH--------------------------------------------------------------------

dat <- read.table("01.uniSigExp.txt",header=T,row.names=1,check.names = F)
outPH=data.frame()
#i <- "RAC2"
for(i in colnames(dat[,3:ncol(dat)])){
  cox <- coxph(Surv(futime, fustat) ~ dat[,i], data = dat)
  test.ph <- cox.zph(cox)
  #coxP=test.ph$coefficients[,"Pr(>|z|)"]
  outPH=rbind(outPH,
              cbind(id=i,
                    p=test.ph$table[1,"p"])
  )
}

sigPH=outPH[as.numeric(as.vector(outPH$p))>0.05,]  # 46
write.table(sigPH,file="02.PH.Sig.txt",sep="\t",row.names=F,quote=F)

sigGenes=c("futime","fustat")
sigGenes=c(sigGenes,as.vector(sigPH[,1]))
PHSigExp=dat[,sigGenes]
PHSigExp=cbind(id=row.names(PHSigExp),PHSigExp)
write.table(PHSigExp,file="02.PHSigExp.txt",sep="\t",row.names=F,quote=F)

## 4.4 LASSO------

cox.data <- read.table("02.PHSigExp.txt", header = T, row.names = 1, check.names = F)
x = as.matrix(cox.data[, colnames(cox.data)[-(1:2)]])
y = data.matrix(Surv(cox.data$futime, cox.data$fustat))
set.seed(1) # 1
cvfit <- cv.glmnet(x, y, family = "cox", maxit = 1000);cvfit
fit.train <- cvfit$glmnet.fit
coef <- coef(cvfit, s = cvfit$lambda.min)
pdf(file = '03.lasso.Binomial.Deviance.pdf',height = 6,width = 6)
# par(mgp = c(4, 1, 0), mai = c(1.5, 1.5, 1, 1))
par(mgp = c(2.5, 1, 0), mar = c(4, 5, 3, 3))
plot(cvfit, xlab = "Log Lambda", cex.lab = 1.8) + 
  text(x = log(cvfit$lambda.min), y = 12.4, paste("Lambda.min\n", round(cvfit$lambda.min, 3)), cex = 1, adj = 0.5) 
# text(x = log(cvfit$lambda.1se), y = 12.2, paste("Lambda.lse\n", round(cvfit$lambda.1se, 3)), cex = 2)
dev.off() 
pdf(file = '03.lasso.coefficients.venalty.pdf',height = 6,width = 6)
par(mgp = c(2.5, 1, 0), mar = c(4, 5, 3, 3))
plot(fit.train, xvar = "lambda", cex.lab = 1.8) + 
  abline(v = c(log(cvfit$lambda.min),log(cvfit$lambda.1se)), lty = 2) + 
  text(x = log(cvfit$lambda.min), y = 0.3, paste("Lambda.min\n",round(cvfit$lambda.min, 3)), cex = 1, adj = 0.5) 
# text(x = log(cvfit$lambda.1se), y = 11.9, paste("Lambda.lse\n", round(cvfit$lambda.1se, 4)), cex = 1.6, adj = 0.9)
dev.off()

index <- which(as.numeric(coef) != 0)
actCoef <- coef[index]
lassogene = row.names(coef)[index]
lassoGene = c("fustat", "futime", lassogene)
rt <- cox_train[,lassoGene]
write.table(rt, file = "03.lassoSigExp.txt", sep = "\t", row.names = T, quote = F)

## 4.5 Multifactor cox--------------------

# rt <- read.table("02.PHSigExp.txt", header = T, row.names = 1, check.names = F)
rt = read.table("03.lassoSigExp.txt", header = T, sep = "\t", check.names = F, row.names = 1)

multiCox = coxph(Surv(futime, fustat) ~ ., data = rt)

# step

multiCox = step(multiCox, direction = "both")
multiCoxSum = summary(multiCox)

outTab = data.frame()
outTab = cbind(coef = multiCoxSum$coefficients[, "coef"],
               HR = multiCoxSum$conf.int[,"exp(coef)"],
               HR.95L = multiCoxSum$conf.int[, "lower .95"],
               HR.95H = multiCoxSum$conf.int[,"upper .95"],
               pvalue = multiCoxSum$coefficients[, "Pr(>|z|)"])
outTab = cbind(id = row.names(outTab), outTab)
outTab = gsub("`", "", outTab)
write.table(outTab, file = "03.multiCox.xls", sep = "\t", row.names = F, quote = F)

coxGene = row.names(multiCoxSum$coefficients)
coxgene = c("fustat", "futime", coxGene)
multiCoxexp <- cox_train[,coxgene]
write.table(multiCoxexp, file = "03.multiCoxExp.txt", sep = "\t", row.names = T, quote = F)

# result---

outTab %>%
  knitr::kable(format = "html", pad = 0) %>%
  kable_styling(bootstrap_options = "striped", full_width = F)

## output riskscore

dt <- multiCoxexp
coef <- coef(multiCox)
for (i in 3:ncol(dt)) {
  dt[,i] <- dt[,i] * coef[i-2]
}
multiCoxexp$riskScore <- rowSums(dt[,3:ncol(dt)])
write.table(cbind(id = rownames(multiCoxexp), multiCoxexp),
            file = "03.risk.train.txt", sep = "\t", quote = F, row.names = F)

# Forest plot---

p.value<-sprintf("%.3f", multiCoxSum$coefficients[,5])
#wald.test<-signif(x$wald["test"], digits=2)
Coefficient<-sprintf("%.2f", multiCoxSum$coefficients[,1]);#coeficient beta
HR <-sprintf("%.2f", multiCoxSum$coefficients[,2]);#exp(beta)
HR.confint.lower <- sprintf("%.2f", multiCoxSum$conf.int[,"lower .95"])
HR.confint.upper <- sprintf("%.2f", multiCoxSum$conf.int[,"upper .95"])
z<-sprintf("%.2f", multiCoxSum$coefficients[,4])
HR.combine <- paste0(HR, " (",
                     HR.confint.lower, "-", HR.confint.upper, ")")
rescox.temp<-cbind(HR, HR.confint.lower,HR.confint.upper,HR.combine,p.value)
names(rescox.temp)<-c("HR", "HR.confint.lower", "HR.confint.upper",'HR.combine',
                      "p.value")
rownames(rescox.temp) <- rownames(multiCoxSum$coefficients)

univOut_sig.plot <- univOut_sig.plot.univar
univOut_sig.plot[rownames(univOut_sig.plot) %in% rownames(rescox.temp),] <- rescox.temp
univOut_sig.plot[!rownames(univOut_sig.plot) %in% rownames(rescox.temp),] <- c("","","","","")

univOut_sig.plot <- rescox.temp

gene <- rownames(univOut_sig.plot)
hr <- univOut_sig.plot[,1]
hrLow <- univOut_sig.plot[,2]
hrHigh <- univOut_sig.plot[,3][univOut_sig.plot[,3] != ""]
Hazard.ratio <- univOut_sig.plot[,4]
pVal <- univOut_sig.plot[,5]

pdf(file = '03.Forest_multicox.pdf',height = 5,width =9)
n <- nrow(univOut_sig.plot)
nRow <- n+1
ylim <- c(1,nRow)
layout(matrix(c(1,2,3),nc=3),width=c(3,2.5,1))
xlim = c(0,3)
par(mar=c(4,2.5,2,1))
layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
text.cex=1.8
text(0,n:1,gene,adj=0,cex=text.cex)
text(1.5,n:1,pVal,adj=1,cex=text.cex);text(1.5,n+1,'pvalue',cex=text.cex,font=2,adj=1)
text(3+0.1,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3,n+1,'Hazard ratio',cex=text.cex,font=2,adj=1,)
highlim <- max(as.numeric(hrHigh)) %>% ceiling()
par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
# xlim = c(max(c(0,min(as.numeric(hrLow))))-0.1,highlim)
xlim = c(0,highlim)
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Hazard ratio",cex.lab=2)
hrHigh <- univOut_sig.plot[,3]
arrows(as.numeric(hrLow),n:1,as.numeric(hrHigh),n:1,angle=90,code=3,length=0.05,col="black",lwd=2.5)
abline(v=1,col="black",lty=2,lwd=2)
boxcolor = ifelse(as.numeric(hr) > 1, '#E95C59', '#6D9EC1')
points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex=3)
axis(1, lwd = 1.5,cex.axis=text.cex,cex.lab=1.5)
dev.off()

## 4.6 ROC-------

heatmap_train = read.table("03.risk.train.txt",header=T,sep="\t",
                           check.names=F,row.names=1)

pdf(file="06.survivalROC.train.pdf",height = 5,width = 5)
par(mgp = c(2.5, 1, 0), mar = c(4, 4, 1.5, 1))
roc=survivalROC(Stime=heatmap_train$futime, status=heatmap_train$fustat,
                marker = heatmap_train$riskScore,predict.time =2, method="KM")

plot(roc$FP, roc$TP, type="l", xlim=c(0,1), ylim=c(0,1),col='#FA8072',
     xlab="False positive rate", ylab="True positive rate",
     #main=paste("ROC curve (", "AUC = ",round(roc$AUC,3),")"),
     main=GSE_accession,
     lwd = 2, cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
abline(0,1)
aucText=c()
rocCol <- c('#E95C59','#63B8FF','#FF7F00','#FFC1C1','#FFFF00')
aucText=c(aucText,paste0("2 years"," (AUC=",sprintf("%.3f",roc$AUC),")"))
j =0
for (i in c(4,6)){
  roc1=survivalROC(Stime=heatmap_train$futime, status=heatmap_train$fustat,
                   marker = heatmap_train$riskScore,predict.time =i, method="KM")
  j=j+1
  aucText=c(aucText,paste0(i," years"," (AUC=",sprintf("%.3f",roc1$AUC),")"))
  lines(roc1$FP, roc1$TP, type="l", xlim=c(0,1), ylim=c(0,1),col=rocCol[j+1],lwd = 2)
}
legend("bottomright", aucText,lwd=2,bty="n",col=rocCol,cex = 1)
abline(0,1)
dev.off()

# pdf(file="06.timeROC.train.pdf",height = 5,width = 5)
# par(mgp = c(2.5, 1, 0), mar = c(4, 4, 1, 1))
# ROC <- timeROC(T = heatmap_train$futime,
#                delta = heatmap_train$fustat,
#                marker = heatmap_train$riskScore,
#                cause = 1,
#                weighting = "marginal",
#                times = c(1:5),
#                iid = TRUE)
# plot(ROC,
#      time=1, col="#E95C59", lwd=2, title = "")  
# plot(ROC,
#      time=2, col="#63B8FF", add=TRUE, lwd=2)    
# plot(ROC,
#      time=3, col="#FF7F00", add=TRUE, lwd=2)
# legend("bottomright",
#        c(paste0("AUC at 1 year: ",sprintf("%.2f",ROC[["AUC"]][1])),
#          paste0("AUC at 2 year: ",sprintf("%.2f",ROC[["AUC"]][2])),
#          paste0("AUC at 3 year: ",sprintf("%.2f",ROC[["AUC"]][3]))),
#        col=c('#E95C59','#63B8FF','#FF7F00','#FFC1C1','#FFFF00'),
#        lty=1, lwd=2,bty = "n")
# dev.off()

## 4.7 KM-----

risk.train = read.table("03.risk.train.txt",header=T,sep="\t",row.names=1, check.names = F)
sur_cut <- surv_cutpoint(risk.train, time = "futime",
                         event = "fustat", 
                         variables = "riskScore",
                         minprop = 0.3)
sur_cat <- surv_categorize(sur_cut)
diff_train=survdiff(Surv(futime, fustat) ~ sur_cat[,3], data = sur_cat)
pValue=1-pchisq(diff_train$chisq,df=1)
pValue=round(pValue,5)
fit_train <- survfit(Surv(futime, fustat) ~ sur_cat[,3], data = sur_cat)
summary(fit_train)

risk.train.group <- data.frame(risk.train,group = sur_cat[,3], check.names = F)
risk.train.group <- data.frame(id=row.names(risk.train.group),risk.train.group,check.names = F)
write.table(risk.train.group,file="04.risk.train.group.txt",
            sep="\t",quote=F,row.names=F)

pdf(file="05.KM.train.pdf",height = 9,width = 9)
ggsurvplot(fit_train,
           # conf.int=TRUE,
           pval=T,
           pval.size = 8,
           risk.table=TRUE,
           xlab="Time (years)",
           legend.labs=c("high", "low"),
           legend.title="Risk",
           # surv.median.line = "hv",
           palette = c( "#E95C59", "#295599"),
           title=paste0("Kaplan-Meier Curve for Survival——", GSE_accession),
           xlim = c(0,10),
           break.x.by = 1,
           font.title = c(20),
           font.x = c(25),
           font.y = c(25),
           font.tickslab = c(20),
           font.legend = c(20),
           risk.table.col = "strata", 
           risk.table.height = 0.25,
           risk.table.title="Number",
           fontsize=6,
           ggtheme = theme_classic2(base_size=22)
)  
dev.off()


## 4.8 riskscore ----

loc_train = match(c("futime", "fustat", "riskScore"), colnames(heatmap_train))
datalast_train = heatmap_train[, loc_train]
datalast_train = data.frame(datalast_train)

pdf(file='04.riskscore.train.pdf',height = 12,width = 12)
par(mfrow = c(2, 1))
par(mar = c(0.5, 4.5, 3, 1))
col = c()
col[sort(datalast_train$riskScore) <= sur_cut$cutpoint[[1]]] = "#295599"
col[sort(datalast_train$riskScore) > sur_cut$cutpoint[[1]]] = "#E95C59"
plot(sort(datalast_train$riskScore), axes = F, xlab = NA, ylab = "Risk Score", col = col, 
     main = GSE_accession, mgp = c(2.5, 1, 0), cex.lab = 2, cex.main = 3)
box(lwd = 2)
abline(v = length(which(sort(datalast_train$riskScore) <= sur_cut$cutpoint[[1]])) +
         0.5, lty = "dashed")
abline(h = sur_cut$cutpoint[[1]], lty = "dashed")
text(nrow(cox_train)/2, sur_cut$cutpoint %>% ceiling(), 
     paste0("Threshold = ", round(sur_cut$cutpoint, 2)), cex = 2, font = 1)
axis(2, seq(-50, 50, 1), cex.axis = 2)
# axis(1, seq(0, nrow(datalast_train), 50), cex.axis = 2)
legend("topleft", c("High risk", "Low risk"), pch = 16:16, col = c("#E95C59", "#295599"),
       cex = 1.5)

# 图2
datalastSORT = datalast_train[order(datalast_train[, "riskScore"]), ]
col = c()
col[datalastSORT[, "fustat"] == 1] = "#E95C59"
col[datalastSORT[, "fustat"] == 0] = "#295599"
par(mar = c(2, 4.5, 0, 1))
plot(datalastSORT[, "futime"], col = col, pch = 16, axes = F, xlab = NA, 
     mgp = c(2.5,1, 0), cex.lab = 1.8, ylab = "Following up (years)")
box(lwd = 2)
abline(v = length(which(sort(datalast_train$riskScore) <= sur_cut$cutpoint[[1]])) +
         0.5, lty = "dashed")
axis(2, seq(0, max(datalastSORT[, "futime"]), 2), cex.axis = 2)
axis(1, seq(0, nrow(datalast_train), 10), cex.axis = 2)
legend("topleft", c("Death", "Alive"), pch = 16:16, col = c("#E95C59", "#295599"),
       cex = 1.5)
dev.off()

## 4.9 heatmap-----

# exp_yh <- risk.train.group[,c(lassogene, "group")]
exp_yh <- risk.train.group[,c(coxGene, "group")]
exp_yh$group <- factor(exp_yh$group, levels = c("low", "high"))
exp_yh <- exp_yh[order(exp_yh$group),]
table(exp_yh$group)

exp_pheat <- exp_yh[,coxGene] %>% t() %>% as.data.frame()
annotation_col <- exp_yh$group %>% as.data.frame()
colnames(annotation_col) <- "Risk"
rownames(annotation_col) <- colnames(exp_pheat)
colcolor <- list(Risk = c("low" = "#00A087FF", "high" = "#FF3030"))

pdf(file = "04.pheatmap.train.pdf", width = 10, height = 5, onefile = FALSE)
pheatmap::pheatmap(exp_pheat,
                   annotation_col = annotation_col,
                   # annotation_row = annotation_row,
                   annotation_legend = T,
                   annotation_colors = c(colcolor),
                   annotation_names_col = T,
                   annotation_names_row = F,
                   labels_row = rownames(exp_pheat),
                   color = colorRampPalette(c("#295599", "white", "#E95C59"))(100),
                   border_color = FALSE,
                   clustering_method = "average", 
                   clustering_distance_rows = "euclidean",
                   cluster_rows = F,
                   cluster_cols = F,
                   # cluster_cols = hclust_mat,
                   treeheight_row = 50, 
                   treeheight_col = 50,
                   show_rownames = T,
                   show_colnames = FALSE,
                   display_numbers = FALSE, 
                   number_color = "blue", 
                   fontsize_row = 12,
                   scale = "row", 
                   legend = T,
                   main = GSE_accession)
dev.off()

# 4. Prognostic model-test ------------------------------------------------------------

setwd("..")
file_name <- "04_Risk"
dir.create(file_name)
setwd(file_name)

## 4.10 output riskscore-----

exp_yz <- read.csv("../00_cleandata/expression_GSE31210.csv", row.names = 1)
sur_yz <- read.csv("../00_cleandata/survival_GSE31210.csv", row.names = 1)
GSE_accession = "GSE31210"

(colnames(exp_yz) == sur_yz$sample) %>% table()
rt <- data.frame(sur_yz[,-1], t(exp_yz[coxGene,] %>% na.omit()), check.names = F)

coef <- coef[which(as.numeric(coef) != 0)]
dt <- rt
for (i in 3:ncol(dt)) {
  dt[,i] <- dt[,i] * coef[i-2]
}
rt$riskScore <- rowSums(dt[,3:ncol(dt)])

# outCol = lassoGene
# outCol = c("fustat", "futime", coxGene[-2])
write.table(cbind(id = rownames(rt), rt), 
            file = "03.risk.test.txt", sep = "\t", quote = F, row.names = F)

## 4.11 ROC-------

heatmap_train = read.table("03.risk.test.txt",header=T,sep="\t",
                           check.names=F,row.names=1)
pdf(file="06.survivalROC.test.pdf",height = 5,width = 5)
par(mgp = c(2.5, 1, 0), mar = c(4, 4, 1.5, 1))
roc=survivalROC(Stime=heatmap_train$futime, status=heatmap_train$fustat,
                marker = heatmap_train$riskScore,predict.time =2, method="KM")
plot(roc$FP, roc$TP, type="l", xlim=c(0,1), ylim=c(0,1),col='#FA8072',
     xlab="False positive rate", ylab="True positive rate",
     #main=paste("ROC curve (", "AUC = ",round(roc$AUC,3),")"),
     main=GSE_accession,
     lwd = 2, cex.main=1.3, cex.lab=1.2, cex.axis=1.2, font=1.2)
abline(0,1)
aucText=c()
rocCol <- c('#FA8072','#63B8FF','#FF7F00','#FFC1C1','#FFFF00')
aucText=c(aucText,paste0("2 years"," (AUC=",sprintf("%.3f",roc$AUC),")"))
j =0
for (i in c(4,6)){
  roc1=survivalROC(Stime=heatmap_train$futime, status=heatmap_train$fustat,
                   marker = heatmap_train$riskScore,predict.time =i, method="KM")
  j=j+1
  aucText=c(aucText,paste0(i," years"," (AUC=",sprintf("%.3f",roc1$AUC),")"))
  lines(roc1$FP, roc1$TP, type="l", xlim=c(0,1), ylim=c(0,1),col=rocCol[j+1],lwd = 2)
}
legend("bottomright", aucText,lwd=2,bty="n",col=rocCol,cex = 1)
abline(0,1)
dev.off()

# pdf(file="06.timeROC.test.pdf",height = 5,width = 5)
# par(mgp = c(2.5, 1, 0), mar = c(4, 4, 1, 1))
# ROC <- timeROC(T = heatmap_train$futime,
#                delta = heatmap_train$fustat,
#                marker = heatmap_train$riskScore,
#                cause = 1,
#                weighting = "marginal",
#                times = c(1:5),
#                iid = TRUE)
# plot(ROC,
#      time=1, col="#E95C59", lwd=2, title = "")
# plot(ROC,
#      time=2, col="#63B8FF", add=TRUE, lwd=2)
# plot(ROC,
#      time=3, col="#FF7F00", add=TRUE, lwd=2)
# legend("bottomright",
#        c(paste0("AUC at 1 year: ",sprintf("%.2f",ROC[["AUC"]][1])),
#          paste0("AUC at 2 year: ",sprintf("%.2f",ROC[["AUC"]][2])),
#          paste0("AUC at 3 year: ",sprintf("%.2f",ROC[["AUC"]][3]))),
#        col=c('#E95C59','#63B8FF','#FF7F00','#FFC1C1','#FFFF00'),
#        lty=1, lwd=2,bty = "n")
# dev.off()

## 4.12 KM------

risk.train = read.table("03.risk.test.txt",header=T,sep="\t",row.names=1, check.names = F)
sur_cut <- surv_cutpoint(risk.train, time = "futime",
                         event = "fustat", 
                         variables = "riskScore",
                         minprop = 0.3
)
sur_cat <- surv_categorize(sur_cut)
diff_train=survdiff(Surv(futime, fustat) ~ sur_cat[,3], data = sur_cat)
pValue=1-pchisq(diff_train$chisq,df=1)
pValue=round(pValue,5)
fit_train <- survfit(Surv(futime, fustat) ~ sur_cat[,3], data = sur_cat)
summary(fit_train)

risk.train.group <- cbind(risk.train,group = sur_cat[,3])
risk.train.group <- data.frame(id=row.names(risk.train.group),risk.train.group,check.names = F)
write.table(risk.train.group,file="04.risk.test.group.txt",
            sep="\t",quote=F,row.names=F)

pdf(file="05.KM.test.pdf",height = 9,width = 9)
ggsurvplot(fit_train,
           # conf.int=TRUE,
           pval=T,
           pval.size = 8,
           risk.table=TRUE,
           xlab="Time (years)",
           legend.labs=c("high", "low"),
           legend.title="Risk",
           # linetype = lty,
           palette = c( "#E95C59", "#295599"),
           title=paste0("Kaplan-Meier Curve for Survival——", GSE_accession),
           # xlim = c(0,10),
           break.x.by = 1,
           font.title = c(20),
           font.x = c(25),
           font.y = c(25),
           font.tickslab = c(20),
           font.legend = c(20),
           risk.table.col = "strata", 
           risk.table.height = 0.25,
           risk.table.title="Number",
           fontsize=6,#风险表字体
           ggtheme = theme_classic2(base_size=22)
)  
dev.off()


## 4.13 riskscore ------

loc_train = match(c("futime", "fustat", "riskScore"), colnames(heatmap_train))
datalast_train = heatmap_train[, loc_train]
datalast_train = data.frame(datalast_train)

pdf(file='04.riskscore.test.pdf',height = 12,width = 12)
par(mfrow = c(2, 1))
par(mar = c(0.5, 4.5, 3, 1))
col = c()
col[sort(datalast_train$riskScore) <= sur_cut$cutpoint[[1]]] = "#295599"
col[sort(datalast_train$riskScore) > sur_cut$cutpoint[[1]]] = "#E95C59"
plot(sort(datalast_train$riskScore), axes = F, xlab = NA, ylab = "Risk Score", col = col,
     mgp = c(2.5, 1, 0), cex.lab = 2, main = GSE_accession, cex.main = 3)
box(lwd = 2)
abline(v = length(which(sort(datalast_train$riskScore) <= sur_cut$cutpoint[[1]])) +
         0.5, lty = "dashed")
abline(h = sur_cut$cutpoint[[1]], lty = "dashed")
text(nrow(datalast_train)/2, sur_cut$cutpoint %>% ceiling(), 
     paste0("Threshold = ", round(sur_cut$cutpoint, 2)), cex = 2, font = 1)
axis(2, seq(-50, 50, 1), cex.axis = 2)
# axis(1, seq(0, nrow(datalast_train), 50), cex.axis = 2)
legend("topleft", c("High risk", "Low risk"), pch = 16:16, col = c("#E95C59", "#295599"),
       cex = 1.5)

# fig.2
datalastSORT = datalast_train[order(datalast_train[, "riskScore"]), ]
col = c()
col[datalastSORT[, "fustat"] == 1] = "#E95C59"
col[datalastSORT[, "fustat"] == 0] = "#295599"
par(mar = c(2, 4.5, 0, 1))
plot(datalastSORT[, "futime"], col = col, pch = 16, axes = F, xlab = NA, 
     mgp = c(2.5,1, 0), cex.lab = 1.8, ylab = "Following up (years)")
box(lwd = 2)
abline(v = length(which(sort(datalast_train$riskScore) <= sur_cut$cutpoint[[1]])) +
         0.5, lty = "dashed")
axis(2, seq(0, max(datalastSORT[, "futime"]), 2), cex.axis = 2)
axis(1, seq(0, nrow(datalast_train), 10), cex.axis = 2)
legend("topleft", c("Death", "Alive"), pch = 16:16, col = c("#E95C59", "#295599"),
       cex = 1.5)
dev.off()

## 4.14 heatmap------

# exp_yh <- risk.train.group[,c(lassogene, "group")]
exp_yh <- risk.train.group[,c(coxGene, "group")]
exp_yh$group <- factor(exp_yh$group, levels = c("low", "high"))
exp_yh <- exp_yh[order(exp_yh$group),]
table(exp_yh$group)

# exp_pheat <- exp_yh[,lassogene] %>% t() %>% as.data.frame()
exp_pheat <- exp_yh[,coxGene] %>% t() %>% as.data.frame()
annotation_col <- exp_yh$group %>% as.data.frame()
colnames(annotation_col) <- "Risk"
rownames(annotation_col) <- colnames(exp_pheat)
colcolor <- list(Risk = c("low" = "#00A087FF", "high" = "#FF3030"))

pdf(file = "04.pheatmap_test.pdf", width = 10, height = 5, onefile = FALSE)
pheatmap::pheatmap(exp_pheat,
                   annotation_col = annotation_col,
                   # annotation_row = annotation_row,
                   annotation_legend = T,
                   annotation_colors = c(colcolor),
                   annotation_names_col = T,
                   annotation_names_row = F,
                   labels_row = rownames(exp_pheat),
                   color = colorRampPalette(c("#295599", "white", "#E95C59"))(100),
                   border_color = FALSE,
                   clustering_method = "average", 
                   clustering_distance_rows = "euclidean", 
                   cluster_rows = F,
                   cluster_cols = F,
                   # cluster_cols = hclust_mat,
                   treeheight_row = 50, 
                   treeheight_col = 50,
                   show_rownames = T,
                   show_colnames = FALSE,
                   display_numbers = FALSE, 
                   number_color = "blue", 
                   fontsize_row = 12,
                   scale = "row", 
                   legend = T,
                   main = GSE_accession)
dev.off()

## 4.15 coxgene box------

coxGene <- c("GJB3",	"RGS20",	"PTPRH",	"GPR37",	"STK32A",	"CNTNAP2")

GSE_accession = "TCGA-LUAD"
exp_norm <- exp_xl_norm
roc_data <- data.frame(group = group_xl[,3], t(exp_xl_fpkm[coxGene,]), check.names = F)
# roc_data <- data.frame(group = group_xl[,2], t(log2(exp_xl_count[coxGene,group_xl$sample] + 1)), check.names = F)
roc_data <- data.frame(group = group_xl[,3], t(log2(exp_norm[coxGene,group_xl$sample] + 1)), check.names = F)

box1 <- roc_data %>% gather(gene, exp, -group)
box1$gene <- factor(box1$gene, levels = coxGene)

Controlnumber <- table(roc_data$group)[1]
d <- c()
e <- c()
for(i in colnames(roc_data)[-1]){
  a = mean(roc_data[c(1:Controlnumber),i])
  b = mean(roc_data[-c(1:Controlnumber),i])
  pa <- t.test(roc_data[c(1:Controlnumber),i],roc_data[-c(1:Controlnumber),i])
  p = pa$p.value
  c = if_else(p>0.05,"black",if_else(a>b,"#68A180","#8C549C"))
  d <- c(d,c)
  e <- c(e,c,c)
}

pdf('07.hub.box.train.pdf',height = 5,width = 10)
ggplot(box1,aes( x = gene,y = exp, fill = group)) + 
  geom_boxplot(alpha=0.7, col = e) + 
  scale_fill_manual(values=c("#53A85F","#E95C59"))+ 
  #scale_x_discrete()+
  labs(x="",y="Expression level", title = GSE_accession)+
  theme_bw() + 
  theme(#plot.margin=unit(rep(3,4),'lines'), 
    legend.position = 'top',
    legend.title=element_blank(),
    text = element_text(size = 20), 
    axis.line = element_line(color = "black"),
    axis.title = element_text(face="bold",size = 22), 
    axis.text.x=element_text(face="bold",size = 18,angle=0,vjust = 0.5,colour = d),
    axis.text.y=element_text(size = 12),
    panel.border = element_blank(),
    panel.background = element_blank(),
    panel.grid.major =element_blank(),
    panel.grid.minor = element_blank()) + 
  stat_compare_means(label = "p.signif", method = "t.test", size = 10,
                     hide.ns = T, label.y = (max(box1$exp)*0.95)) 
dev.off()

setwd("..")
