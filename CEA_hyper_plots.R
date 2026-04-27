#----------------------------
# Plots for paper
# ST gennaio 2025
#----------------------------

# read dataset
setwd("~/imodel/cearats/CEA_hyperplasia/")
source("CEA_prepare.R")

# Import functions
source("CEA_likelihood_functions.R")

library(bbmle)
library(msce)
library(MASS)
library(ggplot2)
library(forcats)
library(scales)
library(gplots)
library(survival)
library(survminer)
library(cowplot)
library("gridExtra")
library(rstatix)
library("coin")
library(msce)
library(gnm) # generalized non-linear models
library(bbmle) # mle2 fitting with functions similar to glm fitting
#library(splines)
library(numDeriv) # for hessian(.)
library(matrixcalc) # for testing if hessian is positive definite
library(MASS)
library(Formula)

cbPalette<- c("#999999",  "#009E73", "#56B4E9", "#0072B2", "#D55E00", "#CC79A7", "#F0E442")
#-------------------------------------------------
# Prepare dataset
#--------------------------------------------------
#Information on region is only in low dose dataset
haveinfo<- c(251, 252, 253, 254, 255, 256 , 257, 258)
df <- df[df$SUBGRP %in% haveinfo, ]

nRats <- dim(df)[1]

#----------------------
# time matrix in MSCE format, 
# everything in weeks
#----------------------

df$aboexp <- df$aboexp/7 # age begin of exposure
df$aeoexp <- df$aeoexp/7
df$aeofup <- df$aeofup/7


t <- matrix(0, nrow = nRats, ncol = 3)
# death after exposure
t[, 1] <- df$aboexp
t[, 2] <- df$aeoexp
t[, 3] <- df$aeofup
# death during exposure: end of exposure is one day before death
t[df$dde == 1 , 2] <- df$aeofup[df$dde == 1 ] - 1/7 # last column is always end of follow up

# For numerical stability introduce intervals for non-exposed too
t[df$SUBGRP == 251, 1] <- mean(df$aboexp)
t[df$SUBGRP == 251, 2] <- mean(df$aeoexp)
# death during exposure
t[df$SUBGRP == 251 & df$aeofup <=  mean(df$aeoexp), 2] <- df$aeofup[df$SUBGRP == 251 & df$aeofup <=  mean(df$aeoexp) ] - 1/7 # last column is always end of follow up


t[df$SUBGRP == 252, 1] <- mean(df$aboexp)
t[df$SUBGRP == 252, 2] <- mean(df$aeoexp)
# death during exposure
t[df$SUBGRP == 252 & df$aeofup <=  mean(df$aeoexp), 2] <- df$aeofup[df$SUBGRP == 252 & df$aeofup <=  mean(df$aeoexp) ] - 1/7 # last column is always end of follow up



#Exposure index
expInd <- matrix(0, nrow = nRats, ncol = 3)
expInd[, 2] <- 1
summary(expInd)

names(df)
summary(df$drate)

gb.nRats <- dim(df)[1]
gb.nTimesteps <- 3

#------------------------------------
# Plots for Paper
#------------------------------------

#---------------------------------------------
# Poisson deviance and Expected/Observed cases
#---------------------------------------------

# Age groups of 8 weeks

df$fineAge <- 0
# finer age groups of 8 weeks 
for (iter in 1:21) {
	df$fineAge[df$aeofup >= iter*8] <- iter
}

table(df$fineAge[df$hyper == 1])

# Convert size from mm to number of TICs, best model is 2D
yref # number of cells in 1 mm hyperplasia
df$y <- compute_cells(yref, df$Hsize, dim = 2)
df$yl<- compute_cells(yref, df$Hsize -0.5, dim = 2)
df$yl[df$Hsize == 1] <- 0 
df$yh <- compute_cells(yref, df$Hsize +0.5, dim = 2)

sdeviance <- deviance_hyp

# Import parameters for best model
wpar <- c( -5.865048, 0.000000002676436, -0.570822, 0.06073024, 0.0827865, 0.027865, 0.1595716, 0.0005679979)
sdeviance(wpar)

#--------------------
# Fine age classes
#--------------------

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
    scale_x_continuous(breaks = c(1:20), labels = 8*c(1:20)) +
    xlab("Rat age (weeks)") +
    ylab("Number of hyperplasia") +
    geom_point(size = 2) +
    scale_color_manual(values=cbPalette[c(4, 1)], name = " ") +
    #guides(color = FALSE)+

    theme(legend.position=c(.1, .5))


#ggsave("eo_fineAge_withleg.eps", device=cairo_ps)

#-----------------
# Exposure groups
#-----------------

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
    xlab("Exposure group") +
    ylab("Number of hyperplasia") +
    scale_color_manual(values=cbPalette[c(4, 1)], name = " ") +
    geom_point(size = 2) +
    #guides(color = FALSE)
    theme(legend.position=c(.1, .5))

#ggsave("eo_coh_withleg.eps", device=cairo_ps)


#-------------------
# Hyperplasia size
#-------------------

test4 <- poisson_expobs(wpar, class = 4)
test4$poisDev

#dataframe for plotting
toplot <- data.frame( x = rep(c(1: length(test4$Classes)), 1), 
			    y = c(test4$Exp, test4$Obs) , 
			    EO = rep(c("Expected" , "Observed"  ), each = length(test4$Classes) ),
			    Ciup = test4$CIup,
			    Cilow = test4$CIlow)

ggplot(toplot, aes(x=x, y=y, colour=EO)) + 
    geom_errorbar(aes(ymin=Cilow, ymax=Ciup), width=.1) +
    scale_x_continuous(breaks = c(1:6), labels = c(1:6)) +
    xlab("Size class (mm)") +
    ylab("Number of hyperplasia") +
    scale_color_manual(values=cbPalette[c(4, 1)], name = " ") +
    geom_point(size = 2) +
    #guides(color = FALSE)+

    geom_point(size = 2) +
    theme(legend.position=c(.8, .5))


#ggsave("EO_size_withleg.eps", device=cairo_ps)



#------------------------------------------------------
# Simulate parameters for ribbon plot
#------------------------------------------------------
# Ribbons

library(MASS)
# simulate multivariate normal distribution

sigma <- read.csv("hyperplasia-gam15-mu-PFixed_vcov.csv", header = T)# this matrix is already the covariance matrix
sigma_matrix <- sigma[,2:6]
sigma_matrix <- as.matrix(sigma_matrix)
sigma_matrix

sigma <- sigma_matrix


npar <- dim(sigma)[1]

pr1 <- read.csv("hyperplasia-gam15-mu-PFixed_parms.csv", header = T)
pr <- pr1[,2]
names(pr) <- pr1[,1]
pr
wpar <- pr
wpar[2] <- exp(pr[2])
wpar

pr_red1 <- read.csv("hyperplasia-gam15-mu-PFixed_stdErr.csv", header = T)
pr_red <- pr_red1[,2]
names(pr_red) <- pr_red1[,1]



nsim = 10000

Z <- mvrnorm(n=nsim,mu=pr_red,Sigma=sigma)
dim(Z)

if (all(1 == sign(eigen(sigma)$values)) == TRUE)
  #if (is.positive.definite(sigma) == TRUE)
{Z.1 <- mvrnorm(n=nsim,mu=pr_red,Sigma=sigma)}

apply(Z.1,2,mean)
apply(Z.1,2,sd)


has.cov <- pr %in% pr_red
has.cov

is.complete <- all(pr %in% pr_red) # check if dcov parameter set is complete
{ # if statement
  if(is.complete) {
    
    df.par <- data.frame(Z)
    colnames(df.par) <- names(pr_red)
    
  } else {
    
    nmpar <- length(pr[!has.cov]) # no. of fixed parameters (not present in dcov)
    Y <- matrix(ncol = nmpar, nrow = nsim) # define matrix with NAs
    for(i in 1:nmpar)
    {
      Y[1:nsim,i] <- pr[!has.cov][i] # assign fixed parameter estimates to nsim rows
    }
    df.par <- data.frame(cbind(Z,Y)) # combine simulated and fixed parameters and convert to data frame
    colnames(df.par) <- c(names(pr)[has.cov], names(pr)[!has.cov]) # assign parameter names to columns
    df.par <- df.par[,names(pr)] # sort columns to original order
    
  }
} # end of if statement

df.par[1:10,]
df.par[,2] <- exp(df.par[,2])

df.par[1:10, ]


#------------------------------------------------------
# Probability of diagnosed hyperplasia per rat 
#------------------------------------------------------

prob_hyp <- function(upar, tb, te, td, drate){

	# build time matrix
	te <- (te*(td > te)+ (td -1/7)*(td <= te))*(td > tb)
	tb <- tb*(td > tb)
	time.matrix <- cbind(tb, te, td)
	
	expInd <- matrix(0, nrow = length(td), ncol = 3)
	expInd[,2] <- 1
	
	retval <- exp(-compute_number_stochastic(upar[1:7], upar[8], time.matrix, drate, expInd))
	return(1-retval)

}


weeks <- seq(from = 13, to = 164, by = 1)

sum(compute_number_stochastic(wpar[1:7], wpar[8], time.matrix = t, df$drate, expInd))

median_haz_0 <- prob_hyp(wpar, tb = 15, te = 16, td = weeks, drate = 0)

median_haz_Ll <- prob_hyp(wpar, tb = 15, te = 15 + 42/2.44, td = weeks, drate = 2.44)

median_haz_Hl <- prob_hyp(wpar, tb = 15, te = 15 + 105/33.2, td = weeks, drate = 33.2)



hDd <- data.frame(
  x = rep(weeks, 1),
  y = c(median_haz_0, median_haz_Ll, median_haz_Hl),
  Exposure = rep( c("Unexposed", "RnD6", "RnD1"), each = length(weeks))
)

hDd$Exposure <- factor(hDd$Exposure, levels = c("Unexposed", "RnD6", "RnD1"))


ggplot( data =hDd) + 
  geom_line(aes(x=x, y=y, colour = Exposure, group= Exposure),linetype = 1, size =1) +
  coord_cartesian(xlim = c(10, 164), expand = FALSE)+
  #scale_y_log10(labels = label_log()) +
  scale_fill_manual(name = "Exposure", breaks =c("Unexposed", "RnD6", "RnD1") , values= cbPalette[1:3], aesthetics = c("color", "fill"))+
  xlab("Age (weeks)") + ylab("Probability of hyperplasia diagnosis")



#ggsave("prob_hyper.eps", device=cairo_ps)




#--------------------------------------------------
# Expected number of detected hyperplasia per rat 
#--------------------------------------------------

expected_number <- function(upar, tb, te, td, drate){
	
	# build time matrix
	te <- (te*(td > te)+ (td -1/7)*(td <= te))*(td > tb)
	tb <- tb*(td > tb)
	time.matrix <- cbind(tb, te, td)
	
	expInd <- matrix(0, nrow = length(td), ncol = 3)
	expInd[,2] <- 1
	
	return(compute_number_stochastic(upar[1:7], upar[8], time.matrix, drate, expInd))


}



sum(compute_number_stochastic(wpar[1:7], wpar[8], time.matrix = t, df$drate, expInd))



weeks <- seq(from = 13, to = 164, by = 1)

h0 <- matrix(0, nrow = 1000, ncol = length(weeks))  # Unexp
hLl <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnPr
hHl <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD12
hHm <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD3
hHh <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD1
hHAg <- matrix(0, nrow = 1000, ncol = length(weeks))# RnAge



for (iter in 1:1000){
tryCatch({
  		h0[iter, ] <- expected_number(as.matrix(df.par)[iter,], tb = 0, te = 1, td = weeks, drate = 0)
    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hLl[iter, ] <- expected_number(as.matrix(df.par)[iter,], tb = 15, te = 15 + 107/10.31, td = weeks, drate = 10.31)
#
 #  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

tryCatch({
		hHl[iter, ] <-  expected_number(as.matrix(df.par)[iter,], tb = 10, te = 10 + 100/2.25, td = weeks, drate = 2.25)

    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hHm[iter, ] <-  expected_number(as.matrix(df.par)[iter,], tb = 20, te = 20 + 100/10.12, td = weeks, drate = 10.12)
#
#    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

tryCatch({
		hHh[iter, ] <-  expected_number(as.matrix(df.par)[iter,], tb = 16, te = 16 + 100/33.2, td = weeks, drate = 33.2)

    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hHAg[iter, ] <- expected_number(as.matrix(df.par)[iter,], tb = 59, te = 59 + 100/26.62, td = weeks, drate = 26.62)
#
#    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})


}



lower95_0 <- apply(h0, 2, quantile, probs = 0.95)
median_haz_0 <- expected_number(wpar, tb = mean(df$aboexp), te = mean(df$aeoexp), td = weeks, drate = 0)
upper95_0 <- apply(h0, 2, quantile, probs = 0.05)

lower95_Ll <- apply(hLl, 2, quantile, probs = 0.95, na.rm = TRUE)
median_haz_Ll <- expected_number(wpar, tb = 15, te = 15 + 42/2.44, td = weeks, drate = 2.44)
upper95_Ll <- apply(hLl, 2, quantile, probs = 0.05, na.rm = TRUE)

lower95_Hl <- apply(hHl, 2, quantile, probs = 0.95)
median_haz_Hl <- expected_number(wpar, tb = 10, te = 10 + 100/2.25, td = weeks, drate = 2.25)
upper95_Hl <- apply(hHl, 2, quantile, probs = 0.05)

lower95_Hm <- apply(hHm, 2, quantile, probs = 0.95)
median_haz_Hm <- expected_number(wpar, tb = 20, te = 20 + 100/10.12, td = weeks, drate = 10.12)
upper95_Hm <- apply(hHm, 2, quantile, probs = 0.05)

lower95_Hh <- apply(hHh, 2, quantile, probs = 0.95)
median_haz_Hh <- expected_number(wpar, tb = 16, te = 16 + 100/33.2, td = weeks, drate = 33.2)
upper95_Hh <- apply(hHh, 2, quantile, probs = 0.05)

lower95_HAg <- apply(hHAg, 2, quantile, probs = 0.95)
median_haz_HAg <- expected_number(wpar, tb = 59, te = 59 + 100/26.62, td = weeks, drate = 26.62)
upper95_HAg <- apply(hHAg, 2, quantile, probs = 0.05)


hDd <- data.frame(
  x = rep(weeks, 1),
  y = c(median_haz_0, median_haz_Hl, median_haz_Hh),
  Exposure = rep( c("Unexposed", "RnD12", "RnD1"), each = length(weeks)),
  lower95 = c(lower95_0, lower95_Hl, lower95_Hh),
  upper95 = c(upper95_0, upper95_Hl, upper95_Hh)
)

hDd$Exposure <- factor(hDd$Exposure, levels = c("Unexposed", "RnD12", "RnD1"))



ggplot( data =hDd) + 
  geom_line(aes(x=x, y=y, colour = Exposure, group= Exposure),linetype = 1, size =1) +
  coord_cartesian(xlim = c(13, 164), expand = FALSE)+
  #scale_y_log10(labels = label_log()) +
  geom_ribbon(data = hDd, aes(x = x, ymin = lower95, ymax = upper95, fill = Exposure), alpha = 0.2, color = NA) +
  scale_fill_manual(name = "Exposure group", breaks =c("Unexposed", "RnD12", "RnD1") , values= cbPalette[c(1,3,5)], aesthetics = c("color", "fill"))+
    theme(text = element_text(size=15),legend.position = c(0.2,0.9)) +
   xlab("Rat age (weeks)") + ylab("Mean number of detected hyperplasia per rat")



#ggsave("expected_hyper_fixedP_3ribbon2.eps", device=cairo_ps)




#---------------------------------------------------------
# Expected size of hyperplasia uncoditioned on detection
#---------------------------------------------------------

# conversion from number of cells to mm

from_cells_to_mm <- function(y, yref_tum, dim ){

	size <- (y/yref)^(1/dim)
}


expected_size_cell <- function(upar, tb, te, td, drate){

	# build time matrix
	te <- (te*(td > te)+ (td -1/7)*(td <= te))*(td > tb)
	tb <- tb*(td > tb)
	time.matrix <- cbind(tb, te, td)
	
	expInd <- matrix(0, nrow = length(td), ncol = 3)
	expInd[,2] <- 1
	
	expected_cells <- compute_Ey(upar[1:7], mu = 0, time.matrix, drate, expInd)

	return(expected_cells)

}



weeks <- seq(from = 13, to = 164, by = 1)

h0 <- matrix(0, nrow = 1000, ncol = length(weeks))  # Unexp
hLl <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnPr
hHl <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD12
hHm <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD3
hHh <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD1
hHAg <- matrix(0, nrow = 1000, ncol = length(weeks))# RnAge



for (iter in 1:1000){
tryCatch({
  		h0[iter, ] <- expected_size_cell(as.matrix(df.par)[iter,], tb = 0, te = 1, td = weeks, drate = 0)
    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hLl[iter, ] <- expected_size_cell(as.matrix(df.par)[iter,], tb = 13, te = 13 + 107/10.31, td = weeks, drate = 10.31)
#
 #  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

tryCatch({
		hHl[iter, ] <-  expected_size_cell(as.matrix(df.par)[iter,], tb = 10, te = 10 + 100/2.25, td = weeks, drate = 2.25)

    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hHm[iter, ] <-  expected_size_cell(as.matrix(df.par)[iter,], tb = 20, te = 20 + 100/10.12, td = weeks, drate = 10.12)
#
 #   }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

tryCatch({
		hHh[iter, ] <-  expected_size_cell(as.matrix(df.par)[iter,], tb = 16, te = 16 + 100/33.2, td = weeks, drate = 33.2)

    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hHAg[iter, ] <- expected_size_cell(as.matrix(df.par)[iter,], tb = 59, te = 59 + 100/26.62, td = weeks, drate = 26.62)
#
 #   }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})


}



lower95_0 <- apply(h0, 2, quantile, probs = 0.95)
median_haz_0 <- expected_size_cell(wpar, tb = mean(df$aboexp), te = mean(df$aeoexp), td = weeks, drate = 0)
upper95_0 <- apply(h0, 2, quantile, probs = 0.05)

lower95_Ll <- apply(hLl, 2, quantile, probs = 0.95, na.rm = TRUE)
median_haz_Ll <- expected_size_cell(wpar, tb = 15, te = 15 + 42/2.44, td = weeks, drate = 2.44)
upper95_Ll <- apply(hLl, 2, quantile, probs = 0.05, na.rm = TRUE)

lower95_Hl <- apply(hHl, 2, quantile, probs = 0.95)
median_haz_Hl <- expected_size_cell(wpar, tb = 10, te = 10 + 100/2.25, td = weeks, drate = 2.25)
upper95_Hl <- apply(hHl, 2, quantile, probs = 0.05)

lower95_Hm <- apply(hHm, 2, quantile, probs = 0.95)
median_haz_Hm <- expected_size_cell(wpar, tb = 20, te = 20 + 100/10.12, td = weeks, drate = 10.12)
upper95_Hm <- apply(hHm, 2, quantile, probs = 0.05)

lower95_Hh <- apply(hHh, 2, quantile, probs = 0.95)
median_haz_Hh <- expected_size_cell(wpar, tb = 16, te = 16 + 100/33.2, td = weeks, drate = 33.2)
upper95_Hh <- apply(hHh, 2, quantile, probs = 0.05)

lower95_HAg <- apply(hHAg, 2, quantile, probs = 0.95)
median_haz_HAg <- expected_size_cell(wpar, tb = 59, te = 59 + 100/26.62, td = weeks, drate = 26.62)
upper95_HAg <- apply(hHAg, 2, quantile, probs = 0.05)





hDd_cells <- data.frame(
  x = rep(weeks, 1),
  y = c(median_haz_0, median_haz_Hl, median_haz_Hh),
  lower95 = c(lower95_0, lower95_Hl, lower95_Hh),
  upper95 = c(upper95_0, upper95_Hl, upper95_Hh),
  Exposure = rep( c("Unexposed", "RnD12", "RnD1"), each = length(weeks)),
  mdl = rep( "Mean number of TICs per hyperplasia ", 3*length(weeks))
)

hDd_cells$Exposure <- factor(hDd$Exposure, levels = c("Unexposed", "RnD12", "RnD1") )


# dataset for plot with mm

hDd_mm <- hDd_cells
hDd_mm$y <- from_cells_to_mm(hDd_cells$y, 100, 2 )
hDd_mm$lower95 <- from_cells_to_mm(hDd_cells$lower95, 100, 2 )
hDd_mm$upper95 <- from_cells_to_mm(hDd_cells$upper95, 100, 2 )
#hDd_mm$Exposure <- factor(hDd$Exposure, levels = c("Unexposed", "RnD6", "RnD1") )
hDd_mm$mdl <- "Mean hyperplasia size (mm)"



pf.md <- rbind(hDd_cells, hDd_mm)

fp.1 <- ggplot() + 
  geom_line(data = pf.md, aes(x=x, y=y, colour = Exposure, group= Exposure), linewidth = 0.9) +
  coord_cartesian(xlim = c(120, 164), expand = FALSE)+
  geom_ribbon(data = pf.md, aes(x = x, ymin = lower95, ymax = upper95, fill = Exposure), alpha = 0.2, color = NA)+
  scale_fill_manual(name = "Exposure Group", breaks =c("Unexposed", "RnD12", "RnD1") , values= cbPalette[c(1,3,5)], aesthetics = c("color", "fill"))+
  facet_grid(mdl~.,   scales = "free_y") +
  ylab("") +
  scale_x_continuous(name = "Rat age (weeks)", limits = c(13, 164), expand = c(0,0)) +
  theme(text = element_text(size=15),legend.position = c(0.2,0.9)) 

print(fp.1)


#--------------------------------------------
# Expected size conditioned
#--------------------------------------------

expected_size_cells_conditioned <- function(upar, tb, te, td, drate){

	# build time matrix
	te <- (te*(td > te)+ (td -1/7)*(td <= te))*(td > tb)
	tb <- tb*(td > tb)
	time.matrix <- cbind(tb, te, td)
	
	expInd <- matrix(0, nrow = length(td), ncol = 3)
	expInd[,2] <- 1
	
	expected_cells <- compute_Ey_stochastic(upar[1:7], wpar[8], time.matrix, drate, expInd)

	return(expected_cells)

}



weeks <- seq(from = 13, to = 164, by = 1)

h0 <- matrix(0, nrow = 1000, ncol = length(weeks))  # Unexp
hLl <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnPr
hHl <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD12
hHm <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD3
hHh <- matrix(0, nrow = 1000, ncol = length(weeks)) # RnD1
hHAg <- matrix(0, nrow = 1000, ncol = length(weeks))# RnAge



for (iter in 1:1000){
tryCatch({
  		h0[iter, ] <- expected_size_cells_conditioned(as.matrix(df.par)[iter,], tb = 0, te = 1, td = weeks, drate = 0)
    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hLl[iter, ] <- expected_size_cells_conditioned(as.matrix(df.par)[iter,], tb = 13, te = 13 + 107/10.31, td = weeks, drate = 10.31)
#
#  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

tryCatch({
		hHl[iter, ] <- expected_size_cells_conditioned(as.matrix(df.par)[iter,], tb = 10, te = 10 + 100/2.25, td = weeks, drate = 2.25)

   }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hHm[iter, ] <- expected_size_cells_conditioned(as.matrix(df.par)[iter,], tb = 20, te = 20 + 100/10.12, td = weeks, drate = 10.12)
#
#    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

tryCatch({
		hHh[iter, ] <- expected_size_cells_conditioned(as.matrix(df.par)[iter,], tb = 16, te = 16 + 100/33.2, td = weeks, drate = 33.2)

    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})

#tryCatch({
#		hHAg[iter, ] <- expected_size_cells_conditioned(as.matrix(df.par)[iter,], tb = 59, te = 59 + 100/26.62, td = weeks, drate = 26.62)
#
#    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})


}



lower95_0 <- apply(h0, 2, quantile, probs = 0.95)
median_haz_0 <- expected_size_cells_conditioned(wpar, tb = mean(df$aboexp), te = mean(df$aeoexp), td = weeks, drate = 0)
upper95_0 <- apply(h0, 2, quantile, probs = 0.05)

lower95_Ll <- apply(hLl, 2, quantile, probs = 0.95, na.rm = TRUE)
median_haz_Ll <- expected_size_cells_conditioned(wpar, tb = 12.57, te = 12.57 + 107/10.31*7.08/7, td = weeks, drate = 10.31)
upper95_Ll <- apply(hLl, 2, quantile, probs = 0.05, na.rm = TRUE)

lower95_Hl <- apply(hHl, 2, quantile, probs = 0.95)
median_haz_Hl <- expected_size_cells_conditioned(wpar, tb = 10, te = 10 + 100/2.25, td = weeks, drate = 2.25)
upper95_Hl <- apply(hHl, 2, quantile, probs = 0.05)

lower95_Hm <- apply(hHm, 2, quantile, probs = 0.95)
median_haz_Hm <- expected_size_cells_conditioned(wpar, tb = 20, te = 20 + 100/10.12, td = weeks, drate = 10.12)
upper95_Hm <- apply(hHm, 2, quantile, probs = 0.05)

lower95_Hh <- apply(hHh, 2, quantile, probs = 0.95)
median_haz_Hh <- expected_size_cells_conditioned(wpar, tb = 16, te = 16 + 100/33.2, td = weeks, drate = 33.2)
upper95_Hh <- apply(hHh, 2, quantile, probs = 0.05)

lower95_HAg <- apply(hHAg, 2, quantile, probs = 0.95)
median_haz_HAg <- expected_size_cells_conditioned(wpar, tb = 59, te = 59 + 100/26.62, td = weeks, drate = 26.62)
upper95_HAg <- apply(hHAg, 2, quantile, probs = 0.05)





hDd_cells <- data.frame(
  x = rep(weeks, 1),
  y = c(median_haz_0, median_haz_Hl, median_haz_Hh),
  lower95 = c(lower95_0, lower95_Hl, lower95_Hh),
  upper95 = c(upper95_0, upper95_Hl, upper95_Hh),
  Exposure = rep( c("Unexposed", "RnD12", "RnD1"), each = length(weeks)),
  mdl = rep( "Mean number of TICs per hyperplasia ", 3*length(weeks))
)

#hDd_cells$Exposure <- factor(hDd$Exposure, levels = c("Unexposed", "RnD12", "RnD1"))


# dataset for plot with mm

hDd_mm <- hDd_cells
hDd_mm$y <- from_cells_to_mm(hDd_cells$y, 100, 2 )
hDd_mm$lower95 <- from_cells_to_mm(hDd_cells$lower95, 100, 2 )
hDd_mm$upper95 <- from_cells_to_mm(hDd_cells$upper95, 100, 2 )
#hDd_mm$Exposure <- factor(hDd$Exposure, levels = c("Unexposed", "RnD12", "RnD1"))
hDd_mm$mdl <- "Mean hyperplasia size (mm)"



pf.md <- rbind(hDd_cells, hDd_mm)

fp.1 <- ggplot() + 
  geom_line(data = pf.md, aes(x=x, y=y, colour = Exposure, group= Exposure), linewidth = 0.9) +
  coord_cartesian(xlim = c(13, 164), expand = FALSE)+
  geom_ribbon(data = pf.md, aes(x = x, ymin = lower95, ymax = upper95, fill = Exposure), alpha = 0.2, color = NA)+
  scale_fill_manual(name = "Exposure Group", breaks =c("Unexposed", "RnD12", "RnD1") , values= cbPalette[c(1,3,5)], aesthetics = c("color", "fill"))+
  facet_grid(mdl~.,   scales = "free_y") +
  ylab("") +
  scale_x_continuous(name = "Rat age (weeks)", limits = c(13, 164), expand = c(0,0)) +
  theme(text = element_text(size=15),legend.position = c(0.2,0.9)) 

print(fp.1)


#ggsave("expected_size_cond_oneribbon.eps", device=cairo_ps)


#---------------------------------
# Extinction probability
#---------------------------------

# probability of extinction by time s+t with n TICs at time s, in percent
# without exposure
compute_prob0 <- function(alpha, gamma, t, n){

	beta <- alpha-gamma
	F0 <- beta/alpha

	numerator <- F0*exp(gamma*t)-F0
	denominator <- exp(gamma*t)-F0
	p_infty <- 1- F0^n
	retval <- (numerator/denominator)^n*100
	#return( 1- (1-retval)/p_infty )


}



p <- ggplot(data.frame(x = c(0,100)), aes(x = x))+ 
  geom_path(aes(colour= cbPalette[1]), stat="function", fun = compute_prob0, args = list(alpha =wpar[7], gamma = wpar[4], n = 1), size = 1)+
  geom_path(aes(colour= cbPalette[2]), stat="function", fun = compute_prob0, args = list(alpha =wpar[7], gamma = wpar[4], n = 2), size = 1)+
  geom_path(aes(colour= cbPalette[5]), stat="function", fun = compute_prob0, args = list(alpha =wpar[7], gamma = wpar[4], n = 100), size = 1)+
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 65), expand = FALSE)+
  scale_colour_identity("Size at detection (TICs)", guide="legend", 
                        labels = c("0.1 mm (1)", "0.5 mm (25)", "1 mm (100)"), 
                        breaks = cbPalette[c(1,2,5)]) +
  

  xlab("Time since detection (weeks)") +
  ylab("Extinction probability (%)") +
  theme(legend.text = element_text(
    #face = "bold",
    size = 14), legend.title = element_text(
    #face = "bold",
    size = 14)
  ) +
  theme(axis.title.x = element_text( size = 14)) +
  theme(axis.title.y = element_text( size = 14),legend.position=c(.79,.3))
p

#ggsave("extinction_prob.eps", device=cairo_ps)

#-----------------------------------
#Plot gamma and Y as function of WL
#-----------------------------------


gamma_func <- function(drate){

	gam0 <- wpar[4]
	gam1 <- wpar[5]
	gam2 <- wpar[6]

	gamma <- gam0 + gam2*(1-exp(-gam1/gam2*drate))

	return(gamma)



}



Y_func <- function(drate){

	X0 <- exp(wpar[1])
	Y1 <- wpar[2]
	Y2 <- wpar[3]

	Nnu0 <- X0 + X0*Y1*drate*exp(-Y2*drate)


}


cbPalette <- c("#999999",  "#009E73", "#56B4E9", "#0072B2", "#D55E00", "#CC79A7", "#000000")
p <- ggplot(data.frame(x = c(0,33.2)), aes(x = x))+ 
  geom_path( stat="function", fun = gamma_func, size = 1)+
  coord_cartesian(xlim = c(0, 33.2), ylim = c(0.06, 0.09), expand = FALSE)+
  xlab("Exposure rate (WL)") +
  ylab("Net hyperplasia growth rate (1/weeks)") +
  theme(axis.title.x = element_text( size = 14)) +
  theme(axis.title.y = element_text( size = 14),legend.position=c(.79,.3))
p


cbPalette <- c("#999999",  "#009E73", "#56B4E9", "#0072B2", "#D55E00", "#CC79A7", "#000000")
p <- ggplot(data.frame(x = c(0,33.2)), aes(x = x))+ 
  geom_path( stat="function", fun = Y_func, size = 1)+
  coord_cartesian(xlim = c(0, 33.2), ylim = c(0.003, 0.055), expand = FALSE)+
  xlab("Exposure rate (WL)") +
  ylab("Number of new mutations (1/weeks)") +
  theme(axis.title.x = element_text( size = 14)) +
  theme(axis.title.y = element_text( size = 14),legend.position=c(.79,.3))
p

#---------------------------------------------------------------------

