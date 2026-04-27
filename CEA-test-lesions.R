#----------------------------------------------------------
# Testing for CEA lesions data
# jck, 2025/10/07
#----------------------------------------------------------
rm(list =ls())

library(forcats)
library(ggplot2)
library(scales)
library(gplots)
library(survival)
library(survminer)
library(cowplot)
#library(survtools)
library(fmsb)
library(forcats)
library(MASS)
library(rstatix)

# http://www.cookbook-r.com/Graphs/Colors_(ggplot2)/
# The palette with grey:
cbPalette <- c("#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

# The palette with black:
cbbPalette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

#------------------------------------------------------------------
# read raw data 
#------------------------------------------------------------------
dir <- "~/imodel/cearats" # project root directory
source(paste(dir, "/stats/subscripts/subdir.R", sep = ""))
statdir 
datdir 
setwd(datdir)
load(file = "CEA-lesions-20251014.Rdata")
setwd(statdir)

# Full dataset, use all cohorts
#df <- myDF
dim(df.neo) # 1549   36
names(df.neo)
#[1] "IDRat"         "IDCase"        "SUBGRP"        "SUBGRPC"       "drate"         "Ndose"         "aboexp"        "aeoexp"       
#[9] "aeofup"        "T"             "P"             "N"             "M"             "tum"           "adeno"         "epid"         
#[17] "adsq"          "otherLC"       "Tsize"         "Treg"          "patch"         "node"          "Hreg"          "dde"          
#[25] "dae"           "clsEER"        "exposed"       "hasLesion"     "hasLesionSize" "preneo"        "sizemm"        "isMultiple"   
#[33] "mon"           "aeh"           "pbt"           "mal"   
str(df.neo)

#df.neo <- df.neo[df.neo$tum < 1,]
#dim(df.neo) # 1498   37
# use only cases (neglect info on multiple lesions)
df <- df.neo[df.neo$isMultiple == F,]
#df <- df.neo[df.neo$tum < 1,]
dim(df)
table(df$exposed)

# remove 12 rats with no size info
df.red <- subset(df, !(mal == 1 & is.na(sizemm)))
dim(df.red)
df.miss <- subset(df, (mal == 1 & is.na(sizemm)))

#-------------------------------------------
# fisher.test exposed vs. unexposed
#-------------------------------------------
# All lesions
sum(df$preneo) # 318
table(df$preneo,df$exposed)
fisher.test(df$preneo,df$exposed) # p-value = 0.001743

# fisher test including multiple counts
sum(df.neo$preneo) # 333
table(df.neo$preneo,df.neo$exposed)
n.rat <- aggregate(df$preneo,list(df$exposed),length)$x
n.all <- aggregate(df.neo$preneo,list(df.neo$exposed),sum)$x
tf <- data.frame("rats" = n.rat, "preneos" = n.all, row.names = c("no","yes"))
tf
fisher.test(tf) # p-value = 0.003581
fisher.test(df.neo$preneo,df.neo$exposed) # not used: p-value = 0.0006027

# Monchaux & Morlier lesions
sum(df$mon) # 232
table(df$mon,df$exposed)
fisher.test(df$mon,df$exposed) # p-value = 0.007969

# fisher test including multiple counts
sum(df.neo$mon) # 247
table(df.neo$mon,df.neo$exposed)
n.rat <- aggregate(df$mon,list(df$exposed),length)$x
n.all <- aggregate(df.neo$mon,list(df.neo$exposed),sum)$x
tf <- data.frame("rats" = n.rat, "mons" = n.all, row.names = c("no","yes"))
tf
fisher.test(tf) # p-value = 0.008848
fisher.test(df.neo$mon,df.neo$exposed) # not used: p-value = 0.002839

# AEH
sum(df$aeh) # 189
table(df$aeh,df$exposed)
fisher.test(df$aeh,df$exposed) # not used: p-value = 0.007888

# fisher test including multiple counts
sum(df.neo$aeh) # 203
table(df.neo$aeh,df.neo$exposed)
n.rat <- aggregate(df$aeh,list(df$exposed),length)$x
n.all <- aggregate(df.neo$aeh,list(df.neo$exposed),sum)$x
tf <- data.frame("rats" = n.rat, "aehs" = n.all, row.names = c("no","yes"))
tf
fisher.test(tf) # p-value = 0.008632

# MAL
sum(df$mal) # 86
table(df$mal,df$exposed)
fisher.test(df$mal,df$exposed) # not used: p-value = 0.2208

# fisher test including multiple counts
sum(df.neo$mal) # 86
n.rat <- aggregate(df$mal,list(df$exposed),length)$x
n.all <- aggregate(df.neo$mal,list(df.neo$exposed),sum)$x
tf <- data.frame("rats" = n.rat, "mal" = n.all, row.names = c("no","yes"))
tf
fisher.test(tf) # p-value = 0.2212

# without size information
sum(df.red$mal) # 74
table(df.red$mal,df.red$exposed)
fisher.test(df.red$mal,df.red$exposed) # p-value = 0.00844

sum(df$adenohyper) # 29
fisher.test(df$adenohyper,df$exposed) # p-value = 0.009289

#----------------------------------------------------------
# test number distribution: case-based, excluding multiple counts
#----------------------------------------------------------
n.rat <- aggregate(df$tum,list(df$SUBGRPC),length)$x
n.tum <- aggregate(df$tum,list(df$SUBGRPC),sum)$x
n.all <- aggregate(df$preneo,list(df$SUBGRPC),sum)$x
n.aeh <- aggregate(df$aeh,list(df$SUBGRPC),sum)$x
n.mal <- aggregate(df$mal,list(df$SUBGRPC),sum)$x
#n.mal <- aggregate(df$mal[!is.na(df$sizemm)],list(df$SUBGRPC[!is.na(df$sizemm)]),sum)$x

#chisq.test(n.tum, n.rat, correct=FALSE)
#chisq.test(n.tum, n.rat-n.tum, correct=FALSE)
chisq.test(n.all, n.rat, correct=FALSE)
chisq.test(n.all, n.rat-n.all, correct=FALSE)
chisq.test(n.aeh, n.rat, correct=FALSE) 
chisq.test(n.aeh, n.rat-n.aeh, correct=FALSE)
chisq.test(n.mal, n.rat, correct=FALSE) 
chisq.test(n.mal, n.rat-n.mal, correct=FALSE) 
table(df$adenohyper,df$exposed)

#pairwise.fisher.test(n.tum, n.rat-n.tum, p.adjust.method="bonferroni") # two-sided
#pairwise.fisher.test(n.tum, n.rat-n.tum, p.adjust.method="bonferroni",alternative="greater") # enrichment
pairwise.fisher.test(n.all, n.rat-n.all, p.adjust.method="bonferroni") # two-sided
pairwise.fisher.test(n.all, n.rat-n.all, p.adjust.method="bonferroni",alternative="greater")
pairwise.fisher.test(n.aeh, n.rat-n.aeh, p.adjust.method="bonferroni") # two-sided
pairwise.fisher.test(n.aeh, n.rat-n.aeh, p.adjust.method="bonferroni",alternative="greater")
pairwise.fisher.test(n.mal, n.rat-n.mal, p.adjust.method="bonferroni") # two-sided
pairwise.fisher.test(n.mal, n.rat-n.mal, p.adjust.method="bonferroni",alternative="greater")

#----------------------------------------------------------
# test number distribution: actual number-based, including multiple counts
#----------------------------------------------------------
n.rat <- aggregate(df$tum,list(df$SUBGRPC),length)$x
n.tum <- aggregate(df.neo$tum,list(df.neo$SUBGRPC),sum)$x
n.all <- aggregate(df.neo$preneo,list(df.neo$SUBGRPC),sum)$x
n.aeh <- aggregate(df.neo$aeh,list(df.neo$SUBGRPC),sum)$x
n.mal <- aggregate(df.neo$mal,list(df.neo$SUBGRPC),sum)$x
#n.mal <- aggregate(df$mal[!is.na(df$sizemm)],list(df$SUBGRPC[!is.na(df$sizemm)]),sum)$x

chisq.test(n.tum, n.rat, correct=FALSE)
chisq.test(n.all, n.rat, correct=FALSE)
chisq.test(n.aeh, n.rat, correct=FALSE) 
chisq.test(n.mal, n.rat, correct=FALSE) 
table(df$adenohyper,df$exposed)

pairwise.fisher.test(n.tum, n.rat, p.adjust.method="bonferroni") # two-sided
pairwise.fisher.test(n.tum, n.rat, p.adjust.method="bonferroni",alternative="greater") # enrichment
pairwise.fisher.test(n.all, n.rat, p.adjust.method="bonferroni") # two-sided
pairwise.fisher.test(n.all, n.rat, p.adjust.method="bonferroni",alternative="greater")
pairwise.fisher.test(n.aeh, n.rat, p.adjust.method="bonferroni") # two-sided
pairwise.fisher.test(n.aeh, n.rat, p.adjust.method="bonferroni",alternative="greater")
pairwise.fisher.test(n.mal, n.rat, p.adjust.method="bonferroni") # two-sided
pairwise.fisher.test(n.mal, n.rat, p.adjust.method="bonferroni",alternative="greater")

#----------------------------------------------------------
# test number distribution: actual number-based, including multiple counts
# compare only to controls
#----------------------------------------------------------
subgrp <- c("RnD6","RnD12","RnPr","RnD3","RnD1","RnAg")
nTest <- length(subgrp)
n.rat.c <- vector()
n.rat.e <- vector()
n.pre.c <- vector()
n.pre.e <- vector()
or.raw <- vector()
or.mle <- vector()
or.lo <- vector()
or.hi <- vector()
pval <- vector()
pvalBF <- vector()

# All lesions
for(i in 1:nTest){
  rf <- subset(df, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.rat <- aggregate(rf$preneo,list(rf$exposed),length)$x
  pf <- subset(df.neo, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.pre <- aggregate(pf$preneo,list(pf$exposed),sum)$x
  tf <- data.frame("rats" = n.rat, "pres" = n.pre, row.names = c("no","yes"))
  ft <- fisher.test(tf) # p-value = 0.1319

  n.rat.c[i] <- n.rat[1]
  n.rat.e[i] <- n.rat[2]
  n.pre.c[i] <- n.pre[1]
  n.pre.e[i] <- n.pre[2]
  or.raw[i] <- (n.pre[2]/n.rat[2])/(n.pre[1]/n.rat[1])
  
  or.mle[i] <- as.numeric(ft$estimate)
  or.lo[i] <- ft$conf.int[1]
  or.hi[i] <- ft$conf.int[2]
  pval[i] <- as.numeric(ft$p.value)
  pvalBF[i] <- ifelse(as.numeric(ft$p.value)*nTest < 1, as.numeric(ft$p.value)*nTest, 1)
}
or.raw
or.mle
headline <- c("Lesion type","ExpGrp","OR","2.5%","97.5%","pval","pvalBF")
rf.all <- data.frame("All",subgrp,or.mle,or.lo,or.hi,pval,pvalBF)
names(rf.all) <- headline

# Monchaux & Morlier lesions
for(i in 1:nTest){
  rf <- subset(df, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.rat <- aggregate(rf$mon,list(rf$exposed),length)$x
  pf <- subset(df.neo, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.pre <- aggregate(pf$mon,list(pf$exposed),sum)$x
  tf <- data.frame("rats" = n.rat, "pres" = n.pre, row.names = c("no","yes"))
  ft <- fisher.test(tf) # p-value = 0.1319
  
  n.rat.c[i] <- n.rat[1]
  n.rat.e[i] <- n.rat[2]
  n.pre.c[i] <- n.pre[1]
  n.pre.e[i] <- n.pre[2]
  or.raw[i] <- (n.pre[2]/n.rat[2])/(n.pre[1]/n.rat[1])
  
  or.mle[i] <- as.numeric(ft$estimate)
  or.lo[i] <- ft$conf.int[1]
  or.hi[i] <- ft$conf.int[2]
  pval[i] <- as.numeric(ft$p.value)
  pvalBF[i] <- ifelse(as.numeric(ft$p.value)*nTest < 1, as.numeric(ft$p.value)*nTest, 1)
}
or.raw
or.mle
headline <- c("Lesion type","ExpGrp","OR","2.5%","97.5%","pval","pvalBF")
rf.mon <- data.frame("NNPL&PBT",subgrp,or.mle,or.lo,or.hi,pval,pvalBF)
names(rf.mon) <- headline

# AEH
for(i in 1:nTest){
  rf <- subset(df, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.rat <- aggregate(rf$aeh,list(rf$exposed),length)$x
  pf <- subset(df.neo, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.pre <- aggregate(pf$aeh,list(pf$exposed),sum)$x
  tf <- data.frame("rats" = n.rat, "pres" = n.pre, row.names = c("no","yes"))
  ft <- fisher.test(tf) # p-value = 0.1319
 
  n.rat.c[i] <- n.rat[1]
  n.rat.e[i] <- n.rat[2]
  n.pre.c[i] <- n.pre[1]
  n.pre.e[i] <- n.pre[2]
  or.raw[i] <- (n.pre[2]/n.rat[2])/(n.pre[1]/n.rat[1])
  
  or.mle[i] <- as.numeric(ft$estimate)
  or.lo[i] <- ft$conf.int[1]
  or.hi[i] <- ft$conf.int[2]
  pval[i] <- as.numeric(ft$p.value)
  pvalBF[i] <- ifelse(as.numeric(ft$p.value)*nTest < 1, as.numeric(ft$p.value)*nTest, 1)
}
or.raw
or.mle
headline <- c("Lesion type","ExpGrp","OR","2.5%","97.5%","pval","pvalBF")
rf.aeh <- data.frame("AEH",subgrp,or.mle,or.lo,or.hi,pval,pvalBF)
names(rf.aeh) <- headline

# MAL
for(i in 1:nTest){
  rf <- subset(df, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.rat <- aggregate(rf$mal,list(rf$exposed),length)$x
  pf <- subset(df.neo, SUBGRPC == "Ctrl" | SUBGRPC == subgrp[i])
  n.pre <- aggregate(pf$mal,list(pf$exposed),sum)$x
  tf <- data.frame("rats" = n.rat, "pres" = n.pre, row.names = c("no","yes"))
  ft <- fisher.test(tf) 
  
  n.rat.c[i] <- n.rat[1]
  n.rat.e[i] <- n.rat[2]
  n.pre.c[i] <- n.pre[1]
  n.pre.e[i] <- n.pre[2]
  or.raw[i] <- (n.pre[2]/n.rat[2])/(n.pre[1]/n.rat[1])
  
  or.mle[i] <- as.numeric(ft$estimate)
  or.lo[i] <- ft$conf.int[1]
  or.hi[i] <- ft$conf.int[2]
  pval[i] <- as.numeric(ft$p.value)
  pvalBF[i] <- ifelse(as.numeric(ft$p.value)*nTest < 1, as.numeric(ft$p.value)*nTest, 1)
}
or.raw
or.mle
headline <- c("Lesion type","ExpGrp","OR","2.5%","97.5%","pval","pvalBF")
rf.mal <- data.frame("MAL",subgrp,or.mle,or.lo,or.hi,pval,pvalBF)
names(rf.mal) <- headline

df.number <- rbind(rf.all,rf.aeh,rf.mal,rf.mon)
df.number
setwd(curvdir)
save(df.number, file = "CEApreneo-number-test.Rdata")
write.csv(df.number, file = "CEApreneo-number-test.csv")

#--------------------------------------------------------
# explorative plots: case-based, excluding multiple counts
#--------------------------------------------------------
setwd(plotdir)
sv.tum <- survfit(Surv(aeofup/7,tum) ~ SUBGRPC, data = df)
sv.hyp <- survfit(Surv(aeofup/7,aeh) ~ SUBGRPC, data = df) 
sv.alv <- survfit(Surv(aeofup/7,mal) ~ SUBGRPC, data = df) 

ggsurvplot(sv.alv, data = df,
           combine = TRUE, # Combine curves
           title = "mal",
           legend.title = "Exp. groups",
           #palette = cbPalette,
           pval = TRUE,
           ylab = "Surviving fraction",
           ylim = c(0,1),
           xlab = "Age at end of follow-up (months)",
           #palette = c(cbPalette[3], cbPalette[2]),
           #surv.median.line = "hv",
           #font.legend = 14,
           #ncensor.plot = TRUE, 
           #risk.table = TRUE
)

pairwise_survdiff(Surv(aeofup/7,tum) ~ SUBGRPC, data = df)
pairwise_survdiff(Surv(aeofup/7,aeh) ~ SUBGRPC, data = df)
pairwise_survdiff(Surv(aeofup/7,mal) ~ SUBGRPC, data = df)

mdl.0 <- coxph(Surv(aeofup/7,preneo) ~ SUBGRPC, data = df) 
summary(mdl.0)
AIC(mdl.0) 

gf.0 <- ggforest(mdl.0, main = "All lesions", fontsize = 0.65, noDigits = 3, data = df)
gf.0

mdl.1 <- coxph(Surv(aeofup/7,aeh) ~ SUBGRPC, data = df) 
summary(mdl.1)
AIC(mdl.1) 

gf.1 <- ggforest(mdl.1, main = "AEH", fontsize = 0.65, noDigits = 3, data = df)
gf.1

#cowplot::plot_grid(gf.0, gf.1, ncol = 1, scale = 0.9)

mdl.2 <- coxph(Surv(aeofup/7,mal) ~ SUBGRPC, data = df) 
summary(mdl.2)
AIC(mdl.2)

gf.2 <- ggforest(mdl.2, main = "MAL", fontsize = 0.65, noDigits = 3, data = df)
gf.2

mdl.3 <- coxph(Surv(aeofup/7,preneo) ~ clsEER, data = df) 
summary(mdl.3)
AIC(mdl.3) 

gf.3 <- ggforest(mdl.3, main = "All lesions", fontsize = 0.65, noDigits = 3, data = df)
gf.3

#ggsave("cox-all.eps", device=cairo_ps, fallback_resolution = 600)

mdl.5 <- coxph(Surv(aeofup/7,aeh) ~ clsEER, data = df) 
summary(mdl.5)
AIC(mdl.5) 

gf.5 <- ggforest(mdl.5, main = "AEH", fontsize = 0.65, noDigits = 3, data = df)
gf.5

mdl.6 <- coxph(Surv(aeofup/7,mal) ~ clsEER, data = df) 
summary(mdl.6)
AIC(mdl.6) 

gf.6 <- ggforest(mdl.6, main = "MAL", fontsize = 0.65, noDigits = 3, data = df)
gf.6

cowplot::plot_grid(gf.2, gf.3, ncol = 1, scale = 0.9)

#------------------------------------------------
# data frame with size information for hyperplasia
#------------------------------------------------
df.h <- df.neo[!is.na(df.neo$sizemm),] # extract size info
dim(df.h) # 321 37

df.mon <- subset(df.h,aeh == 1 | adenohyper == 1 | meta == 1)
dim(df.mon)[1] # 236
table(df.mon$SUBGRPC,df.mon$mon)
table(df.mon$clsEER,df.mon$mon)
mean(df.mon$sizemm)
sd(df.mon$sizemm)
median(df.mon$sizemm)
boxplot(df.mon$sizemm)

# alveolar epithelial hyperplasia
df.aeh <- subset(df.h,aeh == 1)
dim(df.aeh)[1] # 203
table(df.aeh$SUBGRPC,df.aeh$aeh)
table(df.aeh$clsEER,df.aeh$aeh)
mean(df.aeh$sizemm)
sd(df.aeh$sizemm)
median(df.aeh$sizemm)
boxplot(df.aeh$sizemm)

# benign adenoma
df.pbt <- subset(df.h,adenohyper == 1)
dim(df.pbt)[1] # 30
table(df.pbt$SUBGRPC,df.pbt$adenohyper)
table(df.pbt$clsEER,df.pbt$adenohyper)
mean(df.pbt$sizemm)
sd(df.pbt$sizemm)
median(df.pbt$sizemm)
boxplot(df.pbt$sizemm)

# macrophage mal
df.mal <- subset(df.h,mal == 1)
dim(df.mal)[1] # 74
table(df.mal$SUBGRPC,df.mal$mal)
table(df.mal$clsEER,df.mal$mal)
mean(df.mal$sizemm)
sd(df.mal$sizemm)
median(df.mal$sizemm)
boxplot(df.mal$sizemm)

#-------------------------------------------------------------------
# linear regression on size: all neoplasia
#------------------------------------------------------------------
table(df.h$SUBGRPC,df.h$sizemm)
mean(df.h$sizemm)
sd(df.h$sizemm)
aggregate(df.h$sizemm,list(df.h$exposed),median)
aggregate(df.h$sizemm,list(df.h$exposed),mean)
aggregate(df.h$sizemm,list(df.h$exposed),sd)
wilcox.test(df.h$sizemm ~ df.h$exposed)

# aeofup
mean(df.h$aeofup)
sd(df.h$aeofup)
aggregate(df.h$aeofup,list(df.h$exposed),median)
aggregate(df.h$aeofup,list(df.h$exposed),mean)
aggregate(df.h$aeofup,list(df.h$exposed),sd)
wilcox.test(df.h$aeofup ~ df.h$exposed)

md.0 <- glm(sizemm ~ Hreg, data = df.h)
summary(md.0)

md.1 <- glm(sizemm ~ aeofup, data = df.h)
summary(md.1)

md.2 <- glm(sizemm ~ Ndose, data = df.h)
summary(md.2)
confint(md.2)

md.4 <- glm(sizemm ~ drate, data = df.h)
summary(md.4)

md.5 <- glm(sizemm ~ clsEER, data = df.h)
summary(md.5)

aggregate(df.h$sizemm,list(df.h$SUBGRPC),mean)

md.6 <- glm(sizemm ~ SUBGRPC, data = df.h)
summary(md.6)

# retrieve result in data.frame
subgrpi <- c("Ctrl","RnD6","RnD12","RnPr","RnD3","RnD1","RnAg")
icpt <- md.6$coefficients[1]
ci.6 <- confint(md.6)

size.mle <- vector()
size.lo <- vector()
size.hi <- vector()
size.pval <- vector()

size.mle[1] <- summary(md.6)$coefficients[1,1]
size.lo[1] <- as.numeric(ci.6[1,1])
size.hi[1] <- as.numeric(ci.6[1,2])
size.pval[1] <- summary(md.6)$coefficients[1,4]

size.mle[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,1]) + icpt
size.lo[2:7] <- as.numeric(ci.6[2:7,1]) + icpt
size.hi[2:7] <- as.numeric(ci.6[2:7,2]) + icpt
size.pval[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,4])

headline <- c("Lesion type","ExpGrp","Size","2.5%","97.5%","pval")
sf.all <- data.frame("All",subgrpi,size.mle,size.lo,size.hi,size.pval)
names(sf.all) <- headline
sf.all

#-------------------------------------------------------------------
# linear regression on monchaux group size
#------------------------------------------------------------------
table(df.mon$sizemm)
mean(df.mon$sizemm)
sd(df.mon$sizemm)
aggregate(df.mon$sizemm,list(df.mon$exposed),median)
aggregate(df.mon$sizemm,list(df.mon$exposed),mean)
aggregate(df.mon$sizemm,list(df.mon$exposed),sd)
wilcox.test(df.mon$sizemm ~ df.mon$exposed)

md.1 <- glm(sizemm ~ aeofup, data = df.mon)
summary(md.1)

md.2 <- glm(sizemm ~ Ndose, data = df.mon)
summary(md.2)
confint(md.2)

md.3 <- glm(sizemm ~ I(Ndose*Ndose), data = df.mon)
summary(md.3)

md.4 <- glm(sizemm ~ drate, data = df.mon)
summary(md.4)

md.5 <- glm(sizemm ~ clsEER, data = df.mon)
summary(md.5)

aggregate(df.mon$sizemm,list(df.mon$SUBGRPC),mean)

md.6 <- glm(sizemm ~ SUBGRPC, data = df.mon)
summary(md.6)

confint(md.6)

# retrieve result in data.frame
subgrpi <- c("Ctrl","RnD6","RnD12","RnPr","RnD3","RnD1","RnAg")
icpt <- md.6$coefficients[1]
ci.6 <- confint(md.6)

size.mle <- vector()
size.lo <- vector()
size.hi <- vector()
size.pval <- vector()

size.mle[1] <- summary(md.6)$coefficients[1,1]
size.lo[1] <- as.numeric(ci.6[1,1])
size.hi[1] <- as.numeric(ci.6[1,2])
size.pval[1] <- summary(md.6)$coefficients[1,4]

size.mle[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,1]) + icpt
size.lo[2:7] <- as.numeric(ci.6[2:7,1]) + icpt
size.hi[2:7] <- as.numeric(ci.6[2:7,2]) + icpt
size.pval[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,4])

headline <- c("Lesion type","ExpGrp","Size","2.5%","97.5%","pval")
sf.mon <- data.frame("NNPL&PBT",subgrpi,size.mle,size.lo,size.hi,size.pval)
names(sf.mon) <- headline
sf.mon

#-------------------------------------------------------------------
# linear regression on size: aeh
#------------------------------------------------------------------
table(df.aeh$sizemm)
mean(df.aeh$sizemm)
sd(df.aeh$sizemm)
aggregate(df.aeh$sizemm,list(df.aeh$exposed),median)
aggregate(df.aeh$sizemm,list(df.aeh$exposed),mean)
aggregate(df.aeh$sizemm,list(df.aeh$exposed),sd)
wilcox.test(df.aeh$sizemm ~ df.aeh$exposed)

md.0 <- glm(sizemm ~ Hreg, data = df.aeh)
summary(md.0)

md.1 <- glm(sizemm ~ aeofup, data = df.aeh)
summary(md.1)

md.2 <- glm(sizemm ~ Ndose, data = df.aeh)
summary(md.2)
confint(md.2)

md.4 <- glm(sizemm ~ drate, data = df.aeh)
summary(md.4)

md.5 <- glm(sizemm ~ clsEER, data = df.aeh)
summary(md.5)

aggregate(df.aeh$sizemm,list(df.aeh$SUBGRPC),mean)

md.6 <- glm(sizemm ~ SUBGRPC, data = df.aeh)
summary(md.6)

confint(md.6)

# retrieve result in data.frame
subgrpi <- c("Ctrl","RnD6","RnD12","RnPr","RnD3","RnD1","RnAg")
icpt <- md.6$coefficients[1]
ci.6 <- confint(md.6)

size.mle <- vector()
size.lo <- vector()
size.hi <- vector()
size.pval <- vector()

size.mle[1] <- summary(md.6)$coefficients[1,1]
size.lo[1] <- as.numeric(ci.6[1,1])
size.hi[1] <- as.numeric(ci.6[1,2])
size.pval[1] <- summary(md.6)$coefficients[1,4]

size.mle[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,1]) + icpt
size.lo[2:7] <- as.numeric(ci.6[2:7,1]) + icpt
size.hi[2:7] <- as.numeric(ci.6[2:7,2]) + icpt
size.pval[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,4])

headline <- c("Lesion type","ExpGrp","Size","2.5%","97.5%","pval")
sf.aeh <- data.frame("AEH",subgrpi,size.mle,size.lo,size.hi,size.pval)
names(sf.aeh) <- headline
sf.aeh

#-------------------------------------------------------------------
# linear regression on mal size
#------------------------------------------------------------------
table(df.mal$sizemm)
mean(df.mal$sizemm)
sd(df.mal$sizemm)
aggregate(df.mal$sizemm,list(df.mal$exposed),median)
aggregate(df.mal$sizemm,list(df.mal$exposed),mean)
aggregate(df.mal$sizemm,list(df.mal$exposed),sd)
wilcox.test(df.mal$sizemm ~ df.mal$exposed)

md.1 <- glm(sizemm ~ aeofup, data = df.mal)
summary(md.1)

md.2 <- glm(sizemm ~ Ndose, data = df.mal)
summary(md.2)
confint(md.2)

md.3 <- glm(sizemm ~ I(Ndose*Ndose), data = df.mal)
summary(md.3)

md.4 <- glm(sizemm ~ drate, data = df.mal)
summary(md.4)

md.5 <- glm(sizemm ~ clsEER, data = df.mal)
summary(md.5)

aggregate(df.mal$sizemm,list(df.mal$SUBGRPC),mean)
aggregate(df.mal$Ndose,list(df.mal$SUBGRPC),mean)
aggregate(df.mal$drate,list(df.mal$SUBGRPC),mean)

md.6 <- glm(sizemm ~ SUBGRPC, data = df.mal)
summary(md.6)

confint(md.6)

# retrieve result in data.frame
subgrpi <- c("Ctrl","RnD6","RnD12","RnPr","RnD3","RnD1","RnAg")
icpt <- md.6$coefficients[1]
ci.6 <- confint(md.6)

size.mle <- vector()
size.lo <- vector()
size.hi <- vector()
size.pval <- vector()

size.mle[1] <- summary(md.6)$coefficients[1,1]
size.lo[1] <- as.numeric(ci.6[1,1])
size.hi[1] <- as.numeric(ci.6[1,2])
size.pval[1] <- summary(md.6)$coefficients[1,4]

size.mle[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,1]) + icpt
size.lo[2:7] <- as.numeric(ci.6[2:7,1]) + icpt
size.hi[2:7] <- as.numeric(ci.6[2:7,2]) + icpt
size.pval[2:7] <- as.numeric(summary(md.6)$coefficients[2:7,4])

headline <- c("Lesion type","ExpGrp","Size","2.5%","97.5%","pval")
sf.mal <- data.frame("MAL",subgrpi,size.mle,size.lo,size.hi,size.pval)
names(sf.mal) <- headline
sf.mal

df.size <- rbind(sf.all,sf.mon,sf.aeh,sf.mal)
df.size
setwd(curvdir)
save(df.size,file = "CEApreneo-size-test.Rdata")
write.csv(df.size,file = "CEApreneo-size-test.csv")

#-------------------------------------------------------------------
# linear regression on benign adenoma size
#------------------------------------------------------------------
table(df.pbt$SUBGRPC,df.pbt$sizemm)

md.1 <- glm(sizemm ~ aeofup, data = df.pbt)
summary(md.1)

md.2 <- glm(sizemm ~ Ndose, data = df.pbt)
summary(md.2)

md.4 <- glm(sizemm ~ drate, data = df.pbt)
summary(md.4)

md.5 <- glm(sizemm ~ clsEER, data = df.pbt)
summary(md.5)

aggregate(df.pbt$sizemm,list(df.pbt$SUBGRPC),mean)

md.6 <- glm(sizemm ~ SUBGRPC, data = df.pbt)
summary(md.6)

#-------------------------------------------------------------------
# linear regression on benign adenoma size
#------------------------------------------------------------------
table(df.pbt$SUBGRPC,df.pbt$sizemm)

md.1 <- glm(sizemm ~ aeofup, data = df.pbt)
summary(md.1)

md.2 <- glm(sizemm ~ Ndose, data = df.pbt)
summary(md.2)

md.4 <- glm(sizemm ~ drate, data = df.pbt)
summary(md.4)

md.5 <- glm(sizemm ~ clsEER, data = df.pbt)
summary(md.5)

aggregate(df.pbt$sizemm,list(df.pbt$SUBGRPC),mean)

md.6 <- glm(sizemm ~ SUBGRPC, data = df.pbt)
summary(md.6)

confint(md.6)

#-------------------------------------------------------------------
# linear regression on tumor size
#------------------------------------------------------------------
df.tum <- subset(df.neo, Tsize > 0)
dim(df.tum)
table(df.tum$SUBGRPC,df.tum$Tsize)

md.1 <- glm(Tsize ~ aeofup, data = df.tum)
summary(md.1)

md.2 <- glm(Tsize ~ Ndose, data = df.tum)
summary(md.2)

md.4 <- glm(Tsize ~ drate, data = df.tum)
summary(md.4)

md.5 <- glm(Tsize ~ clsEER, data = df.tum)
summary(md.5)

aggregate(df.tum$Tsize,list(df.tum$SUBGRPC),mean)

md.6 <- glm(Tsize ~ SUBGRPC, data = df.tum)
summary(md.6)

confint(md.6)














