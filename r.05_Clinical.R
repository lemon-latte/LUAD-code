
# 5.Nomogram --------------------------------------------------------------

if(! dir.exists("05_Clinical")){
  dir.create("05_Clinical")
}
setwd("05_Clinical")

## 5.1表型信息------
phe_xl <- fread("../../01_rawdata/01_data/TCGA-LUAD/TCGA-LUAD.GDC_phenotype.tsv.gz")
head(phe_xl)
phe_risk0 <- phe_xl %>% select(sample = submitter_id.samples,
                               Age = age_at_diagnosis.diagnoses,
                               Gender = gender.demographic,
                               # Grade = neoplasm_histologic_grade,
                               pathologic_M,
                               pathologic_N,
                               pathologic_T,
                               Stage = tumor_stage.diagnoses
                               # Status = person_neoplasm_cancer_status,
                               # Venous_invasion = venous_invasion,
                               # Lymphatic_invasion = lymphatic_invasion,
                               # Residual = tumor_residual_disease
                               # Race = race.demographic
) %>% as.data.frame()

rownames(phe_risk0) <- phe_risk0$sample
phe_risk0$Age <- phe_risk0$Age/365
colnames(phe_risk0)
table(phe_risk0$Stage)
phe_risk <- phe_risk0 %>% mutate(Age = case_when(Age > 60 ~ ">60",
                                                 Age <= 60 ~ "<=60",
                                                 TRUE ~ NA_character_),
                                 Gender = case_when(Gender == "male" ~ 'Male',
                                                    Gender == "female" ~ 'Female',
                                                    Gender == "" ~ '',
                                                    TRUE ~ NA_character_),
                                 pathologic_M = case_when(pathologic_M == "M0" ~ 'M0',
                                                          pathologic_M == "M1" ~ 'M1',
                                                          pathologic_M == "M1a" ~ 'M1',
                                                          pathologic_M == "M1b" ~ 'M1',
                                                          pathologic_M == "MX" ~ '',
                                                          pathologic_M == "" ~ '',
                                                          TRUE ~ NA_character_),
                                 pathologic_N = case_when(pathologic_N == "N0" ~ 'N0',
                                                          pathologic_N == "N1" ~ 'N1',
                                                          pathologic_N == "N2" ~ 'N2',
                                                          pathologic_N == "N3" ~ '',
                                                          pathologic_N == "NX" ~ '',
                                                          pathologic_N == "" ~ '',
                                                          TRUE ~ NA_character_),
                                 pathologic_T = case_when(pathologic_T == "T1" ~ 'T1',
                                                          pathologic_T == "T1a" ~ 'T1',
                                                          pathologic_T == "T1b" ~ 'T1',
                                                          pathologic_T == "T2" ~ 'T2',
                                                          pathologic_T == "T2a" ~ 'T2',
                                                          pathologic_T == "T2b" ~ 'T2',
                                                          pathologic_T == "T3" ~ 'T3',
                                                          pathologic_T == "T4" ~ 'T4',
                                                          pathologic_T == "TX" ~ '',
                                                          pathologic_T == "" ~ '',
                                                          TRUE ~ NA_character_),
                                 Stage = case_when(Stage == "stage i" ~ 'I',
                                                   Stage == "stage ia" ~ 'I',
                                                   Stage == "stage ib" ~ 'I',
                                                   Stage == "stage ii" ~ 'II',
                                                   Stage == "stage iia" ~ 'II',
                                                   Stage == "stage iib" ~ 'II',
                                                   Stage == "stage iiia" ~ 'III',
                                                   Stage == "stage iiib" ~ 'III',
                                                   Stage == "stage iv" ~ 'IV',
                                                   Stage == "not reported" ~ '',
                                                   Stage == "" ~ '',
                                                   TRUE ~ NA_character_)
)
write.csv(phe_risk, "00_phe_risk_raw.csv", row.names = T)

risk.train.group = read.table("../04_Risk/04.risk.train.group.txt",header=T,sep="\t", check.names = F)
phe_risk <- data.frame(risk.train.group[,c(2,3,ncol(risk.train.group)-1, ncol(risk.train.group))], phe_risk[risk.train.group$id,])
write.csv(phe_risk, "01_phe_risk_combine.csv", row.names = T)


## 2.2箱线图------

theme_box <- theme(
  plot.title = element_text(color="black", size=20, hjust = 0.5),
  # axis.line = element_line(size = 1, colour = "black"),
  axis.ticks = element_line(colour = "black", size = 1),
  axis.title = element_text(size = 15, hjust = 0.5, colour = "black"),
  # axis.text.x = element_text(size = 15, hjust = 1, angle = 45,vjust = 1, colour = "black"),
  axis.text = element_text(size = 15, color = "black"),
  panel.background = element_rect(fill = NA),
  legend.position = "NA",
  panel.border = element_rect(color = "black", fill = NA,size =1.5)
)

sur_box_pic <- function(cha2){
  dt_pic <- phe_risk[,c("riskScore", cha2)]
  dt_pic <- dt_pic[dt_pic[,cha2] != "",] %>% na.omit()
  ggplot(dt_pic, aes(x = dt_pic[,cha2], y = riskScore, fill = dt_pic[,cha2])) +
    geom_boxplot()+
    # ylim(-2,1.2)+
    stat_compare_means(
      # method = "wilcox.test",
      method = "kruskal.test",
      label = "p.format",
      bracket.size = 0.8,
      size = 6,
      label.x = 1.5,
      label.y = 2.3
    ) +
    labs(x = "", y = "riskScore", title = cha2) +
    theme_box
}

cha_box_pic <- lapply(colnames(phe_risk)[6:ncol(phe_risk)], sur_box_pic)

# pdf(file='Macrophages_stage_box.pdf',height = 5,width = 5)
# print(cha_box_pic)
# dev.off()

pdf(file='02_cha_box_all_in_one.pdf',height = 8,width = 19)
cowplot::plot_grid(cha_box_pic[[1]], cha_box_pic[[2]], cha_box_pic[[3]], cha_box_pic[[4]], 
                   cha_box_pic[[5]], cha_box_pic[[6]],  
                   labels = "AUTO", ncol = 3, label_size = 19)
dev.off()

pdf(file='02_cha_box_all.pdf',height = 5,width = 5)
print(cha_box_pic)
dev.off()


table(phe_risk$pathologic_T)

nom_dt <- phe_risk[,-c(4,5)]
nom_dt[nom_dt == ""] <- NA
nom_dt <- nom_dt %>% na.omit()
colnames(nom_dt)
table(nom_dt$Stage)

cox_train_line <- nom_dt %>% mutate(Age = case_when(Age == "<=60" ~ "0",
                                                    Age == ">60" ~ "1",
                                                    TRUE ~ NA_character_),
                                    Gender = case_when(Gender == "Female" ~ "0",
                                                       Gender == "Male" ~ "1",
                                                       TRUE ~ NA_character_),
                                    pathologic_M = case_when(pathologic_M == "M0" ~ '0',
                                                             pathologic_M == "M1" ~ '1',
                                                             TRUE ~ NA_character_),
                                    pathologic_N = case_when(pathologic_N == "N0" ~ '0',
                                                             pathologic_N == "N1" ~ '1',
                                                             pathologic_N == "N2" ~ '2',
                                                             TRUE ~ NA_character_),
                                    pathologic_T = case_when(pathologic_T == "T1" ~ '1',
                                                             pathologic_T == "T2" ~ '2',
                                                             pathologic_T == "T3" ~ '3',
                                                             pathologic_T == "T4" ~ '4',
                                                             TRUE ~ NA_character_),
                                    Stage = case_when(Stage == "I" ~ '1',
                                                      Stage == "II" ~ '2',
                                                      Stage == "III" ~ '3',
                                                      Stage == "IV" ~ '4',
                                                      TRUE ~ NA_character_)
)
cox_train_line$Age <- phe_risk0[rownames(cox_train_line), "Age"]
str(cox_train_line)
cox_train_line[,4:ncol(cox_train_line)] <- lapply(cox_train_line[,4:ncol(cox_train_line)],as.numeric)
write.csv(cox_train_line, file = "03_cox_train.csv")

## 5.3 单因素cox-----

# cox_train_line$riskScore <- ifelse(cox_train_line$riskScore < median(cox_train_line$riskScore), 0, 1)

pFilter = 0.05  #定义单因素显著性
outTab = data.frame()
for (i in colnames(cox_train_line[, 3:ncol(cox_train_line)])) {
  cox <- coxph(Surv(futime, fustat) ~ cox_train_line[,i], data = cox_train_line)
  coxSummary = summary(cox)
  coxP = coxSummary$coefficients[, "Pr(>|z|)"]
  outTab = rbind(outTab, cbind(id = i, z = coxSummary$coefficients[, "z"], 
                               HR = coxSummary$conf.int[,"exp(coef)"], 
                               HR.95L = coxSummary$conf.int[, "lower .95"], 
                               HR.95H = coxSummary$conf.int[,"upper .95"], 
                               pvalue = coxSummary$coefficients[, "Pr(>|z|)"]))}
outTab = outTab[is.na(outTab$pvalue) == FALSE, ]
outTab = outTab[order(as.numeric(as.vector(outTab$pvalue))), ]
write.table(outTab, file = "04_uniCoxResult.txt", sep = "\t", row.names = F, quote = F)
sigTab = outTab[as.numeric(as.vector(outTab$pvalue)) < pFilter, ] # 2个
write.table(sigTab, file = "04_uniCoxResult.Sig.txt", sep = "\t", row.names = F, quote = F)
sigGenes = c("futime", "fustat")
sigGenes = c(sigGenes, as.vector(sigTab[, 1]))
uniSigExp = cox_train_line[, sigGenes]
uniSigExp = cbind(id = row.names(uniSigExp), uniSigExp)
write.table(uniSigExp, file = "04_uniSigExp.txt", sep = "\t", row.names = F, quote = F)

# 单因素森林图

univariateCox_Result=read.table("04_uniCoxResult.txt",header=T,sep="\t",row.names=1,check.names=F)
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

pdf(file = '04_Forest_sigcox.pdf',height = 4,width = 9)
n <- nrow(univOut_sig.plot.univar)
nRow <- n+1
ylim <- c(1,nRow)
layout(matrix(c(1,2,3),nc=3),width=c(3,2.5,1))
xlim = c(0,3)
par(mar=c(4,2.5,2,1))
layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
text.cex=1.6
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

## 5.3 PH检验------

dat <- read.table("04_uniSigExp.txt",header=T,row.names=1,check.names = F)
outPH=data.frame()
for(i in colnames(dat[,3:ncol(dat)])){
  cox <- coxph(Surv(futime, fustat) ~ dat[,i], data = dat)
  test.ph <- cox.zph(cox)
  #coxP=test.ph$coefficients[,"Pr(>|z|)"]
  outPH=rbind(outPH,
              cbind(id=i,
                    p=test.ph$table[1,"p"])
  )
}

sigPH=outPH[as.numeric(as.vector(outPH$p))>0.05,]
write.table(sigPH,file="05_PH.Sig.txt",sep="\t",row.names=F,quote=F)

sigGenes=c("futime","fustat")
sigGenes=c(sigGenes,as.vector(sigPH[,1]))
PHSigExp=dat[,sigGenes]
PHSigExp=cbind(id=row.names(PHSigExp),PHSigExp)
write.table(PHSigExp,file="05_PHSigExp.txt",sep="\t",row.names=F,quote=F)

## 多因素cox
multi_rt = read.table("05_PHSigExp.txt", header = T, sep = "\t", row.names = 1, check.names = F)
cox <- coxph(Surv(futime, fustat) ~ ., data = multi_rt)
cox = step(cox, direction = "both")

coxSum_multi = summary(cox)
outTab = data.frame()
outTab = cbind(coef = coxSum_multi$coefficients[, "coef"],
               HR = coxSum_multi$conf.int[,"exp(coef)"], 
               HR.95L = coxSum_multi$conf.int[, "lower .95"], 
               HR.95H = coxSum_multi$conf.int[, "upper .95"], 
               pvalue = coxSum_multi$coefficients[, "Pr(>|z|)"])
outTab = cbind(id = row.names(outTab), outTab)
write.table(outTab, file = "06_multiCox.Result.xls", sep = "\t", row.names = F, quote = F)

library(dplyr, warn.conflicts = F)
library(kableExtra, warn.conflicts = F)
outTab %>%
  knitr::kable(format = "html", pad = 0) %>%
  kable_styling(bootstrap_options = "striped", full_width = F)


# 多因素森林图

p.value<-sprintf("%.3f", coxSum_multi$coefficients[,5])
#wald.test<-signif(x$wald["test"], digits=2)
Coefficient<-sprintf("%.2f", coxSum_multi$coefficients[,1]);#coeficient beta
HR <-sprintf("%.2f", coxSum_multi$coefficients[,2]);#exp(beta)
HR.confint.lower <- sprintf("%.2f", coxSum_multi$conf.int[,"lower .95"])
HR.confint.upper <- sprintf("%.2f", coxSum_multi$conf.int[,"upper .95"])
z<-sprintf("%.2f", coxSum_multi$coefficients[,4])
HR.combine <- paste0(HR, " (",
                     HR.confint.lower, "-", HR.confint.upper, ")")
rescox.temp<-cbind(HR, HR.confint.lower,HR.confint.upper,HR.combine,p.value)
names(rescox.temp)<-c("HR", "HR.confint.lower", "HR.confint.upper",'HR.combine',
                      "p.value")
rownames(rescox.temp) <- rownames(coxSum_multi$coefficients)

univOut_sig.plot <- univOut_sig.plot.univar
univOut_sig.plot[rownames(univOut_sig.plot) %in% rownames(rescox.temp),] <- rescox.temp
univOut_sig.plot[!rownames(univOut_sig.plot) %in% rownames(rescox.temp),] <- c("","","","","")

# univOut_sig.plot <- rescox.temp
gene <- rownames(univOut_sig.plot)
hr <- univOut_sig.plot[,1]
hrLow <- univOut_sig.plot[,2]
hrHigh <- univOut_sig.plot[,3][univOut_sig.plot[,3] != ""]
Hazard.ratio <- univOut_sig.plot[,4]
pVal <- univOut_sig.plot[,5]

pdf(file = '06_Forest_multicox.pdf',height = 4,width =9)
n <- nrow(univOut_sig.plot)
nRow <- n+1
ylim <- c(1,nRow)
layout(matrix(c(1,2,3),nc=3),width=c(3,2.5,1))
xlim = c(0,3)
par(mar=c(4,2.5,2,1))
layout(matrix(c(1,1,1,2,2,2), 1, 6, byrow = TRUE))
plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
text.cex=1.6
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

## 5.4 列线图------------------------

# pbc = read.table("uniSigExp.txt", header = T, sep = "\t", row.names = 1, check.names = F)
pbc = read.table("05_PHSigExp.txt", header = T, sep = "\t", row.names = 1, check.names = F)
# pbc = nom_dt
pbc$futime <- pbc$futime * 365
colnames(pbc)

str(pbc)

#列线图绘制
dd <- datadist(pbc)
options(datadist="dd")
coxpbc <- cph(Surv(futime, fustat) ~ riskScore + pathologic_T, 
              data = pbc, x = T, y = T, surv = T, na.action = na.delete)

surv <- Survival(coxpbc)
surv1 <- function(x) surv(2 * 365, x)
surv3 <- function(x) surv(4 * 365, x)
surv5 <- function(x) surv(6 * 365, x)

x <- nomogram(coxpbc, fun = list(surv1, surv3, surv5), lp = T, 
              funlabel = c("2-year survival Probability",
                           "4-year survival Probability", 
                           "6-year survival Probability"), 
              maxscale = 100,
              fun.at = c(0.9, 0.7, 0.5, 0.3, 0.1))

pdf(file = "07_Nomogram.pdf", height = 10, width = 14, onefile = FALSE)
plot(x, lplabel = "Linear Predictor", xfrac = 0.45, varname.label = TRUE, varname.label.sep = "=",
     ia.space = 0.2, tck = NA, tcl = -0.2, lmgp = 0.3, points.label = "Points", total.points.label = "Total Points",
     total.sep.page = FALSE, cap.labels = FALSE, cex.var = 1.6, cex.axis = 1.6, lwd = 5,
     label.every = 1, col.grid = gray(c(0.8, 0.95)))
dev.off()


## 校准曲线

set.seed(438)

m = 100

f1<-cph(formula = Surv(futime,fustat) ~  riskScore + pathologic_T ,data=pbc,x=T,y=T,surv = T,
        na.action=na.delete, time.inc = 2*365)
#参数m=30表示每组30个样本进行重复计算

cal1<-calibrate(f1, cmethod="KM",method="boot",u=2*365,m=m,B=100)

f3<-cph(formula = Surv(futime,fustat) ~ riskScore + pathologic_T ,data=pbc,x=T,y=T,surv = T,
        na.action=na.delete, time.inc = 4*365)
cal3<-calibrate(f3, cmethod="KM",method="boot",u=4*365,m=m,B=100)

f5<-cph(formula = Surv(futime,fustat) ~ riskScore + pathologic_T,data=pbc,x=T,y=T,surv = T,
        na.action=na.delete,time.inc = 6*365)
cal5<-calibrate(f5, cmethod="KM", method="boot",u=6*365,m=m,B=100)

pdf(file = "08_Calibration.pdf", height = 7, width = 7, onefile = FALSE)
par(mgp = c(2.5, 1, 0), mar = c(5, 4, 1.5, 2))
plot(cal1,lwd = 2,lty = 1,errbar.col = c("#2166AC"),
     bty = "l", #只画左边和下边框
     xlim = c(0,1),ylim= c(0,1),
     xlab = "Nomogram-prediced OS (%)",ylab = "Observed OS (%)",
     col = c("#2166AC"),
     cex.lab=1.2,cex.axis=1, cex.main=1.2, cex.sub=0.6)
lines(cal1[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#2166AC"), pch = 16)
mtext("")

plot(cal3,lwd = 2,lty = 1,errbar.col = c("#B2182B"),
     xlim = c(0,1),ylim= c(0,1),col = c("#B2182B"),add = T)
lines(cal3[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#B2182B"), pch = 16)
mtext("")

plot(cal5,lwd = 2,lty = 1,errbar.col = c("#00A000"),
     xlim = c(0,1),ylim= c(0,1),col = c("#00A000"),add = T)
lines(cal5[,c('mean.predicted',"KM")],
      type = 'b', lwd = 1, col = c("#00A000"), pch = 16)
mtext("")

abline(0,1, lwd = 2, lty = 3, col = c("#224444"))

legend("topleft", #图例的位置
       legend = c("2-year","4-year","6-year"), #图例文字
       col =c("#2166AC","#B2182B","#00A000"), #图例线的颜色，与文字对应
       lwd = 2,#图例中线的粗细
       cex = 1.2,#图例字体大小
       bty = "n")#不显示图例边框
dev.off()


#DCA决策曲线（所有性状）
library(ggDCA)
#devtools::install_github("yikeshu0611/ggDCA")
library(ggsci)

# coef <- coef(coxpbc)
# exp <- as.data.frame(pbc[,colnames(pbc)[-(1:2)]])
# #exp <- as.numeric(unlist(exp))
# x <- data.frame(exp[,1]*coef[1],exp[,2]*coef[2])
# colnames(x) <- names(coef)
# pbc$Nomogram <- apply(x,1,sum)
# write.table(pbc,file="norm_riskScore.txt",sep="\t",quote=F,row.names=T,col.names=T)

o <- LETTERS
l = 0
for (i in c(2,4,6)) {
  y <- i*365
  l <- l+1
  Nomogram <- coxph(Surv(futime, fustat) ~ riskScore + pathologic_T, data = pbc)
  riskScore <- coxph(Surv(futime, fustat) ~ riskScore, data = pbc)
  pathologic_T <- coxph(Surv(futime, fustat) ~ pathologic_T, data = pbc)
  df <- ggDCA::dca(Nomogram,riskScore,pathologic_T,times=y)
  
  p <- ggplot(df,linetype = F)+
    scale_color_jama(name="Model Type")+
    theme_bw()+
    #facet_wrap(~time)+ # 分面展示，因为不同时间点净获益是不一样的
    ggtitle(paste0(i,"-Years DCA"))+
    theme(plot.title=element_text(hjust=0.5))
  pdf(file=paste0("09_",i,"-Years_DCA.pdf"),width=6,height=5)
  print(p)
  dev.off() 
}
setwd("..")
