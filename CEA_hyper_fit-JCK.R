#------------------------------
# Fitting biological parameters 
# for hyperplasia
# ST ottobre 2024
#------------------------------
#------------------------------
# Import dataset and format it
#------------------------------

#source("G:/WR_intern/WR3/01_Projekte/Radon/RadoNorm/CEA_hyperplasia/CEA_prepare.R")
setwd("/home/kristian/imodel/cearats/CEA_hyperplasia")
source("CEA_prepare.R")

library(bbmle)
library(msce)
library(MASS)
library(ggplot2)

#select the dataset with information on hyperplasia size
haveinfo<- c(251, 252, 253, 254, 255, 256 , 257, 258)

df <- df[df$SUBGRP %in% haveinfo, ]
nRats <- dim(df)[1]
nRats

#----------------------------------
# import functions for likelihood
#----------------------------------
#source("G:/WR_intern/WR3/01_Projekte/Radon/RadoNorm/CEA_hyperplasia/CEA_protocolwriting.R")
#source("G:/WR_intern/WR3/01_Projekte/Radon/RadoNorm/CEA_hyperplasia/CEA_likelihood_functions.R")
source("CEA_protocolwriting.R")
source("CEA_likelihood_functions.R")

snloglik <- nlm_loglik
smloglik <- mle2_loglik
sdeviance <- deviance_hyp
#---------------------------
# time matrix in MSCE format, 
# everything in weeks
#---------------------------
df$aboexp <- df$aboexp/7 
df$aeoexp <- df$aeoexp/7
df$aeofup <- df$aeofup/7

t <- matrix(0, nrow = nRats, ncol = 3)

# death after exposure
t[, 1] <- df$aboexp
t[, 2] <- df$aeoexp
t[, 3] <- df$aeofup

# death during exposure: end of exposure is set to one day before death
t[df$dde == 1 , 2] <- df$aeofup[df$dde == 1 ] - 1/7 # last column is always end of follow up


#Exposure index is [0,1,0] for all rats after the correction for death during exposure
expInd <- matrix(0, nrow = nRats, ncol = 3)
expInd[, 2] <- 1
summary(expInd)

gb.nRats <- dim(df)[1]
gb.nTimesteps <- 3


dim(df)
sum(df$hyper == 1)

#--------------------------------------
# convert size in mm to number of TICs

yref # number of cells in 1 mm hyperplasia, can be changed in CEA-likeli
df$y <- compute_cells(yref, df$Hsize, dim = 2) # 2D model

df$yl<- compute_cells(yref, df$Hsize -0.5, dim = 2)
df$yl[df$Hsize == 1] <- 0 
df$yh <- compute_cells(yref, df$Hsize +0.5, dim = 2)

# partition dataset in age classes of eight weeks
df$fineAge <- 0
# finer age groups of 8 weeks 
for (iter in 1:21) {
	df$fineAge[df$aeofup >= iter*8] <- iter
}

# and of 12 weeks
df$clsAge <- 0
# 12 weeks groups
for (iter in 1:12) {
	df$clsAge[df$aeofup >= iter*12] <- iter
}


#-----------------------------
# Starting parameters
#-----------------------------

# ST parameter
#wpar <- c(-5.6259, exp(-1.9740e+1), -5.7027e-1, 6.0460e-2, 1e-3, 2.7865e-2, 1.595716e-1, 1.96e-4)
# ST from manuscript
#wpar <- c(-5.6259, exp(-1.9740e+1), -5.7027e-1, 6.0460e-2, 8.2807e-3, 2.7865e-2, 1.595716e-1, 1.96e-4)
# JCK parameter for fit with last four parameter fixed
#wpar <- c(-5.633827, exp(-1.9740e+1), -5.7027e-1, 6.0460e-2, 8.2807e-3, 2.7865e-2, 1.595716e-1, 1.96e-4)
wpar <- c(-5.638918e+00, 2.672513e-09, -5.686119e-01, 6.133464e-02, 8.280700e-03, 2.786500e-02, 1.595716e-1, 1.96e-4)
#wpar <- c(-5.64895171370505, exp(-19.7030546351021),-0.555260253694636,0.064495344172697,0.001,0.027865,0.1595716,0.000282033172797284)
names(wpar) <- c("X0", "Y1", "Y2", "gam0", "gam1", "gam2", "alpha", "mu" )

# total expected number of cases, should match the actual number after fitting
sum(compute_number_stochastic(wpar[1:7], mu = wpar[8], t, df$drate , expInd)) 

sdeviance(wpar)

# First fit with nlmibb
par <- vector()
par <- wpar


mmcall <- 0
for (iter in 1:2)
{
  nlm.mdl <- nlminb(start = par, objective = snloglik, 
                    lower = c(X0 = -10, Y1 = 1e-10, Y2 = -6e-1, gam0 = 1e-3, gam1 = 1e-3, gam2 = 1e-3,  alpha = 0.1, mu = 1e-10), #  
                    upper = c(X0 = 1, Y1 = 1e-8, Y2 = -1e-1, gam0 = 0.1, gam1 = 1e-2,  gam2 = 3e-2,  alpha = 1, mu = 1e-1), #
                     
  )
  par <- nlm.mdl$par
  nlm <- nlm.mdl
}

2*nlm.mdl$objective
nlm.mdl$par
sum(compute_number_stochastic(nlm.mdl$par[1:7], mu = nlm.mdl$par[8], t, df$drate , expInd)) # Check expected total matches observed total
wpar <- nlm.mdl$par
wpar
sdeviance(wpar)

#--------------------------------
# Fit with mle, log-transform Y1

#wpar[2] <- log(wpar[2])

mmcall = 0
durat<- system.time(
  mle.3IP <- mle2(minuslog = smloglik,
                  start=list(X0 = wpar[1], Y1 = wpar[2], Y2= wpar[3], gam0 = wpar[4], 
                             gam1 = wpar[5], gam2 = wpar[6], alpha = wpar[7], mu = wpar[8]), 
                  parameters=list(X0~1, Y1~1, Y2~1, gam0~1, gam1~1, gam2~1, alpha~1, mu~1), 
                  fixed=list(
                    #X0 = wpar[1],
                    Y1 = wpar[2],
                    #Y2 = wpar[3],
                    #gam0 = wpar[4],
                    gam1 = wpar[5],
                    gam2 = wpar[6],
                    alpha = wpar[7],
			              mu = wpar[8]
                  ),
			            lower = c(X0 = -6, Y2 = -1, gam0 = 0.01), #  
                  upper = c(X0 = -4, Y2 = -0.1, gam0 = 0.08), #
			            #lower = c(alpha = 0.1),
			            #upper = c(alpha = 0.2),
                  method = "L-BFGS-B",
                  #method = "CG",
                  #method = "Brent",
                  data = df)
) # system.time
durat

cat(sprintf("Total calls: %d", mmcall))

summary(mle.3IP)

sign(eigen(vcov(mle.3IP))$value)
cov2cor(vcov(mle.3IP))


wpar <- coef(mle.3IP)
#wpar[2] <- exp(wpar[2])

names(wpar) <- c("X0", "Y1", "Y2", "gam0", "gam1", "gam2", "alpha", "mu" )
sdeviance(wpar)
sum(compute_number_stochastic(wpar[1:7], mu = wpar[8], t, df$drate , expInd)) 


# last check with profiles
mmcall = 0
pl <- profile(mle.3IP)
plot(pl)
coef(pl)
#upar <- coef(pl)
lp.CI <- round(confint(pl),5)
lp.CI
#length(lp.CI)
#has.profile <- TRUE

#-----------------------------------
# Write to file
#-----------------------------------
setwd("./fits")
dataSet <- "CEA-250:256-258"
nRats <- length(df$URATID)
nHyp <- length(df$URATID[df$EASTFLG == "Y"])
stoc <- "mu"
age_correct <- "PFixed"

fname <- "hyperplasia-X0Y2gam0"
fname <- paste(fname, stoc, age_correct, sep = "-")
fname

mmname <- "JCK"
write_protocol(mle.3IP, fname, mmname = mmname)

getwd()


#------------------------------------------
# Expected and Observed
#------------------------------------------
cbPalette<- c("#999999",  "#009E73", "#56B4E9", "#0072B2", "#D55E00", "#CC79A7", "#F0E442")

test1 <- poisson_expobs(wpar, class = 1)
test1$poisDev
#dataframe for plotting
toplot <- data.frame( x = rep(c(1: length(test1$Classes)), 1), 
			    y = c(test1$Exp, test1$Obs) , 
			    EO = rep(c("Expected" , "Observed"  ), each = length(test1$Classes) ),
			    Ciup = test1$CIup,
			    Cilow = test1$CIlow)

ggplot(toplot, aes(x=x, y=y, colour=EO)) + 
    geom_errorbar(aes(ymin=Cilow, ymax=Ciup), width=.1) +
    scale_x_continuous(breaks = c(1:12)) +
    xlab("Age class") +
    ylab("Hyperplasia cases") +
    scale_color_manual(values=cbPalette[c(4, 1)], name = " ") +
    geom_point(size = 2) +
    theme(legend.position=c(.1, .5))

test1
#ggsave("eo_age.eps", device=cairo_ps)




# by exposure group
test3 <- poisson_expobs(wpar, class = 3)
test3$poisDev

#dataframe for plotting
toplot <- data.frame( x = rep(c(1: length(test3$Classes)), 1), 
			    y = c(test3$Exp, test3$Obs) , 
			    EO = rep(c("Expected" , "Observed"  ), each = length(test3$Classes) ),
			    Ciup = test3$CIup,
			    Cilow = test3$CIlow)

ggplot(toplot, aes(x=x, y=y, colour=EO)) + 
    geom_errorbar(aes(ymin=Cilow, ymax=Ciup), width=.1) +
    scale_x_continuous(breaks = c(1:8), labels = c("RnC", "RnSE", "RnD1", "RnPr", "RnD3", "RnD12", "RnAge", "RnD6")) +
    xlab("Cohort") +
    ylab("Hyperplasia cases") +
    scale_color_manual(values=cbPalette[c(4, 1)], name = " ") +
    geom_point(size = 2) +
    theme(legend.position=c(.1, .5))

#ggsave("eo_coh.eps", device=cairo_ps)

test3

# by finer age class
test5 <- poisson_expobs(wpar, class = 5)
test5$poisDev
test5
#dataframe for plotting
toplot <- data.frame( x = rep(c(1: length(test5$Classes)), 1), 
			    y = c(test5$Exp, test5$Obs) , 
			    EO = rep(c("Expected" , "Observed"  ), each = length(test5$Classes) ),
			    Ciup = test5$CIup,
			    Cilow = test5$CIlow)

ggplot(toplot, aes(x=x, y=y, colour=EO)) + 
    geom_errorbar(aes(ymin=Cilow, ymax=Ciup), width=.1) +
    scale_x_continuous(breaks = c(1:22), labels = 7*c(1:22)) +
    xlab("Age (weeks)") +
    ylab("Hyperplasia cases") +
    geom_point(size = 2) +
    scale_color_manual(values=cbPalette[c(4, 1)], name = " ") +
    theme(legend.position=c(.1, .5))

#ggsave("eo_fineAge.eps", device=cairo_ps)

# by finer age class
test4 <- poisson_expobs(wpar, class = 4)
test4$poisDev
test4
#dataframe for plotting
toplot <- data.frame( x = rep(c(1: length(test4$Classes)), 1), 
                      y = c(test4$Exp, test4$Obs) , 
                      EO = rep(c("Expected" , "Observed"  ), each = length(test4$Classes) ),
                      Ciup = test4$CIup,
                      Cilow = test4$CIlow)

ggplot(toplot, aes(x=x, y=y, colour=EO)) + 
  geom_errorbar(aes(ymin=Cilow, ymax=Ciup), width=.1) +
  scale_x_continuous(breaks = c(1:6), labels = c(1:6)) +
  xlab("Size (mm)") +
  ylab("Hyperplasia cases") +
  geom_point(size = 2) +
  scale_color_manual(values=cbPalette[c(4, 1)], name = " ") +
  theme(legend.position=c(.1, .5))

#ggsave("eo_fineAge.eps", device=cairo_ps)



