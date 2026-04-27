#------------------------------------------------------------------------------
# directory structure
#------------------------------------------------------------------------------

# subdirectories
statdir <- paste(dir, "/stats", sep = "")
datdir <- paste(statdir,"/data", sep = "")
curvdir <- paste(statdir,"/curves",sep = "")
plotdir <- paste(statdir,"/plots",sep = "")
tmpdir <- paste(statdir,"tmp",sep = "/")
pardir <- paste(statdir, "/parms", sep = "") # fresh fit results
spardir <- paste(statdir, "/sparms", sep = "") # best fit results
tscepardir <- paste(statdir, "/sparms/tsce", sep = "") # best fit results: tsce
mscepardir <- paste(statdir, "/sparms/msce", sep = "") # best fit results: msce
resdir <- paste(statdir, "/results", sep = "")
subdir <- paste(statdir, "/subscripts", sep = "")
#figdir <- paste(dir, "/writeup/figures", sep = "")
