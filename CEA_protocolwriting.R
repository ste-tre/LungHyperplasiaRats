#---------------------------
# write to file
#---------------------------

write_protocol <- function(model, filename, mmname, other = ""){
  #setwd("fits")
  parms <- data.frame (coef(model))
  names(parms)[c(1)] <- c("parval")
  parms_adj <- data.frame(coef(model,exclude.fixed=TRUE), stdEr(model))
  names(parms_adj)[c(1:2)] <- c("parval", "stdErr")
  is.fixed <- !row.names(parms) %in% row.names(parms_adj)
  # create vector denoting fixed parameters 
  fixpar <- data.frame (coef(model)[is.fixed]) # fixed coefficients
  names(fixpar)[c(1)] <- c("parval")
  ffname <- filename
  f1 <- paste(ffname,"_parms.csv",sep="")
  f2 <- paste(ffname,"_vcov.csv",sep="")
  f3 <- paste(ffname,"_protocol.txt",sep="")
  f4 <- paste(ffname, "_stdErr.csv", sep = "")
  all(row.names(parms) %in% row.names(parms_adj))
  # parameters
  write.csv(parms, file = f1, quote = F)
  write.csv(parms_adj, file = f4, quote = F)
  isPD <- TRUE
  # covariance matrix
  if (isPD == TRUE)
  {
    cat(sprintf("--> write covariance matrix\n"))
    write.csv(vcov(model), file = f2, quote = F)
  }

  # protocol
  # start writing to file
  sink(f3)
  

  # write items
  cat(sprintf("\n--> Model run: %s <--\n", ffname))
  cat(sprintf("                     Data set: %s\n", dataSet))
  cat(sprintf("                  No. of rats: %d\n", nRats))
  cat(sprintf("           No. of tumors: %d\n", nHyp))
  cat(sprintf("            ---->   yref: %d\n", yref))
  cat(sprintf("       ----> Stochastic coeff: %s\n", stoc))
  cat(sprintf("       ---->   Age correction: %s\n", age_correct))
  cat(sprintf("       ---->            Model: %s\n", mmname))
      

cat(sprintf("\n"))



savpar <- coef(model)
npar <- length(savpar[savpar != 0])
dev <- deviance(model)
oAIC <- dev+2*npar
cat(sprintf("deviance: %8.1f\n", dev))
cat(sprintf("     AIC: %7.1f\n", oAIC))
cat(sprintf("isPosDef: %s\n", isPD))

{ # print 95% CI if available
  has.profile <- FALSE
  if (has.profile == TRUE)
  {
    cat(sprintf("\nLikelihood profile CI\n"))
    print(lp.CI)
  }
}
cat(sprintf("\n"))

if (all(row.names(parms) %in% row.names(parms_adj)) == FALSE)
{cat(sprintf("Fixed coefficients\n"))
  print(fixpar)}
if (all(row.names(parms) %in% row.names(parms_adj)) == FALSE){cat(sprintf("\n"))}

#cat(sprintf("\n"))
cat(sprintf(" Total calls:  %4d\n", mmcall))
eltime <- as.numeric(durat[3])/60
cat(sprintf("Elapsed time: %6.2f min\n    per call: %6.2g sec\n",eltime, eltime*60/mmcall)) 
cat(sprintf("   Timestamp: %s", Sys.time()))

#cat(sprintf(as.character(summary(model))))

# stop writing to file
sink()
}
