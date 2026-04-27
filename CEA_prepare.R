#------------------------------------
# Prepare full dataset for analysis
#------------------------------------
# The script reads in the original data and 
# prepares a dataset for analysis without modifying the original data.

# NB: it removes all variables sofar 
# NB: change the path where the file aCEARats.txt is saved.


# The dataset has the following columns

# > names(df)
# [1] "IDRat"      "IDCase"     "SUBGRP"     "SUBGRPC"    "drate"     
# [6] "Ndose"      "aboexp"     "aeoexp"     "aeofup"     "T"         
#[11] "P"          "N"          "M"          "tum"        "adeno"     
#[16] "epid"       "adsq"       "otherLC"    "Tsize"      "Treg"      
#[21] "hyper"      "alveolitis" "alvhyper"   "meta"       "adenohyper"
#[26] "otherhyper" "patch"      "node"       "Hsize"      "Hreg"      
#[31] "dde"        "dae"       

#---------------------------
# Rat and case identifiers
#---------------------------
# Every row of the dataset is a rat or a lung cancer/hyperplasia case
# IDRat is the unique rat identifier, it gets repeated if a rat has more than one cancer/hyperplasia or both

# IDCase is the unique case identifies and is given by 
#	IDRat if rat has only one diagnosis (or none)
#	IDRat-2, IDRat-3 if more than one diagnosis

#--------------------------
# Exposure information
#--------------------------
# SUBGRP: exposure group number: numbers from 250 to 258 and from 301 to 308
# SUBGRPC: name of exposure group

# drate = exposure rate in WL, from 6. Column of data french_pnnl_fatal.dat.zip
# aboexp = age in days at begin of exposure (from 7. column of french_pnnl_fatal.dat.zip)
# naeoxp = nominal age in days at end of exposure (from 8. column of french_pnnl_fatal.dat.zip) 
#	    (nomial bc some rats die before) this  variable is later deleted
# aeoexp = age in days at end of exposure (is either naeoxp or aeofup if the rats dies during exposure)
# aeofup = age in days at end of follow up
# Ndose = nominal cumulative exposure in WLM, computed with drate*(naeoexp- aboexp)/7.08,

# dde = 0,1 death during exposure, is 1 if aeofup < naeoexp
# dae = 0,1 death after exposure


# SUBGRP	SUBGRPC	NDose     	drate
# 250		HIS		0   	     	0.00
# 251 	RnC		0   	     	0.00
# 252 	RnSE		0   	     	0.00
# 253 	RnD1		105  		33.20
# 254 	RnPr		107  		10.31
# 255 	RnD3		100  		10.12
# 256 	RnD12		100   	2.25
# 257 	Rn-Ag		100  		26.62
# 258 	RnD6		42	   	2.44
# 301 	25HDR		25   		2.53
# 302 	50HDR		50   		3.79
# 303 	200/		200  		34.89
# 304 	500/		500  		72.28
# 305 	1000/		1000 		142.50
# 306 	3000/		3001 		293.30
# 307 	6000/		6002 		285.00
# 308		25LDR		25   		0.36




# Information on LC:
# tum = 0,1 presence of tumor
# Histology: adeno, epid (squamous), adsq, otherLC, 0,1 according to variables LUNGTXT1 and LUNGTXT2 of original dataset

# TPNM score: T, P, N, M, according to same variables in roginal dataset
#	T = presence of lung cancers; T0 = no lung cancer; T1= Tumour size < 2 mm; 2 mm <T2< 5 mm; 5 mm <T3< 10 mm; T4 > 10 mm 
#	P = Pleura extension ; P0 = no pleura extension; P1 = spread to the pleura				 
#	N = thoracic lymph Node involvement ; N0 = no involvement; N1 = lymph node invasion 				 
#	M = presence of metastasis ; M0 = no metastasis;M1 =extrathoracic metastasis, M2 = lung metastasis; M3 = M1 +M2		 	 	 	 	 

# 	NB: Exposure groups 301-302 and 308 had T9= unknown status: we have filled in the variable using the information in LUNGTXT1 and LUNGTXT2 of original dataset

# Tsize= tumor size in mm, only available for datasets "Rn*", 251-258, the rest have NA

# Treg = region of lung cancer, 
#	LL = left lobe, URL = upper right lobe, MRL= middle right lobe, LRL = lower right lobe, MTL= middle transverse lobe	
# region information was obtained from LUNGTXT1 and LUNGTXT2 of original dataset (typos eg RML -> MRL)

#-------------------------------------
# Information on precancerous lesions
#-------------------------------------
# hyper = 0,1 presence of precancerouus lesion (any type except for alveolitis)

# alvhyper = 0,1 Proliferative lesions (Alveolar epithelial hyperplasia
# adenohyper = 0,1 Benign neoplastic lesions (adenoma)
# meta = 0,1 Proliferative lesions (metaplasia)
# otherhyper = 0,1 other type or unspecified hyperplasia
# alveolitis = Inflammatory response (macrophage alveolitis) does not count as hyperplasia

# patch = patch, according to original dataset (?)
# node = node, according to original dataset (?)

# Hsize = hyperplasia size in mm, only available for exposure groups 251-258
# Hreg = hyperplasia region, lobes as for tumor, only available for exposure groups 251-258



#------------------------------------
# remove all variables sofar
rm(list = ls())

# import raw dataset
myDF <- read.csv("./data/aCEARats.txt", header = TRUE, sep = ";")

# Full dataset, use all cohorts
df <- myDF
names(df)

#------------------------------------------
# IDrat and IDCase
#-------------------------------------------

# IDRat uniquely identifies the rat
names(df)[5] <- "IDRat" # unique rat identifier

#IDCase identifies the row
df$IDCase <- df$IDRat  # unique case identifier
# If more than one diagnosis append 2 or 3 to the rat identifier
df$IDCase[df$URATRNO == 2] <- paste(df$IDRat[df$URATRNO == 2], "2", sep = "-")
df$IDCase[df$URATRNO == 3] <- paste(df$IDRat[df$URATRNO == 3], "3", sep = "-")

#---------------------------------------------
# Information on LC:
# Histology: adeno, squamous, adsq, other, according to LUNGTXT1 and LUNGTXT2
# TPNM score
# Size in mm for first dataset, Size class for the rest
# Unkwon status: T = 9 corrected using diagnosis text
#---------------------------------------------

# new variable 0 or 1 depending on tumor
df$tum <- 0
df$tum[df$CAFLG == "Y"] <- 1

# Histology of LC
unique(df$LUNGTXT1[df$tum == 1])

df$adeno <- 0
adenos <- c("Adenocarcinoma (papillary)", "Adenocarcinoma (alveolar)", "Adenocarcinoma - bronchogenic", "Adenocarcinoma - bronchogenic (S/pleural)",
		"Adenocarcinoma - bronchogenic (multi foci?)", "Adenocarcinoma - bronchogenic (enteroide)", 
		"Adenocarcinoma - bronchogenic (liver, heart, mediastinum metastasis)", "Adenocarcinoma - bronchogenic (under pleura!)",
		"Adenocarcinoma - bronchogenic (mucous secreting)", "Adenocarcinoma (4010)", "Adenocarcinoma (3000)", "Adenocarcinoma (2000)",
		"Adenocarcinoma (3100)", "Adenocarcinoma (4112)", "Adenocarcinoma (2002)", "Adenocarcinoma (4100)", "Adenocarcinoma (1000)"  )
df$adeno[df$LUNGTXT1 %in% adenos] <- 1

df$epid <- 0
epids <- c("Squamous cell carcinoma (non ker.)", "Squamous cell carcinoma (ker.)", "Epidermoid - non diff. keratin. carcinoma",
		"Epidermoid - low diff. Carc. mesothelioma after pleura", "Epidermoid - low diff (LSD) and well diff. (LID) carcinoma",
		"Epidermoid - low diff. keratin. carcinoma (kidney metastasis)", "Epidermoid - low diff. keratin. carcinoma" ,
		"Epidermoid - low diff. necrosed carcinoma", "Epidermoid - low diff. low keratin. carcinoma",
		"Epidermoid(?) - diff. keratin. carcinoma (adenosquamous??)", "Epidermoid - diff. non-keratin. carcinoma",
		"Epidermoid - low diff. necrosed carcinoma large (4cm)", "Epidermoid - non diff. non-keratin. carcinoma", 
		"Epidermoid - small diff. non-keratin. carcinoma", "Epidermoid - small carcinoma", 
		"Epidermoid - well diff. non-keratin. carcinoma (kidneys met.)", "Epidermoid - low diff. non-keratin. carcinoma",
		"Epidermoid - diff. keratin. carcinoma", "Epidermoid - non diff. carcinoma",
		"Epidermoid - non-keratin. carcinoma", "Epidermoid - non diff. keratin. LID non-keratin. PG carcinoma",
		"Epidermoid (2000) - carcinoma", "Epidermoid (3000) - carcinoma", "Epidermoid (4100) - carcinoma", "Epidermoid (4102) - carcinoma",
		"Epidermoid (4112) - carcinoma", "Epidermoid (3000) and met. carcinoma thyroid")
df$epid[df$LUNGTXT1 %in% epids] <- 1

df$adsq <- 0
adsqs <- c("Adenosquamous carcinoma", "Adenosquamous - mixed", "Adenosquamous - mixed carcinoma keratin.",
		"Adenosquamous - mixed carcinoma", "Adenosquamous - mixed carcinoma secreting", "Adenosquamous (3100) - carcinoma"  )
df$adsq[df$LUNGTXT1 %in% adsqs] <- 1

df$otherLC <- 0
others <- c("Bronchioloalveolar - carcinoma", "Bronchogenic - carcinoma", "Alveolar - carcinoma", "Bronchioloalveolar (dissequant) - carcinoma",
		"Bronchioloalveolar (2) - carcinoma", "Bronchioloalveolar (low diff.) - carcinoma", "Bronchioloalveolar (2000) - carcinoma", "Bronchioloalveolar (3000) - carcinoma",
		"Bronchioloalveolar (4102) - carcinoma" )
df$otherLC[df$LUNGTXT1 %in% others] <- 1

# just a check we have considered all LC cases
sum(df$tum) == sum(df$adeno + df$epid + df$adsq + df$other) 

#------------
# Tumor size
#------------

# Classification in variable T. 
# For T = 9 the diagnosis in LUNGTXT1 contains a TPNM score in parenthesis, we add this manually.

df[df$LUNGTXT1 == "Adenocarcinoma (4010)", c(23, 27, 29, 31)] <- list(4, 0, 1, 0)
df[df$LUNGTXT1 == "Epidermoid (2000) - carcinoma", c(23, 27, 29, 31)] <- list(2, 0, 0, 0)
df[df$LUNGTXT1 == "Adenocarcinoma (3000)", c(23, 27, 29, 31)] <- list(3, 0, 0, 0)
df[df$LUNGTXT1 == "Adenocarcinoma (2000)", c(23, 27, 29, 31)] <- list(2, 0, 0, 0)
df[df$LUNGTXT1 == "Bronchioloalveolar (2000) - carcinoma", c(23, 27, 29, 31)] <- list(2, 0, 0, 0)
df[df$LUNGTXT1 == "Epidermoid (3000) - carcinoma", c(23, 27, 29, 31)] <- list(3, 0, 0, 0)
df[df$LUNGTXT1 == "Bronchioloalveolar (3000) - carcinoma", c(23, 27, 29, 31)] <- list(3, 0, 0, 0)
df[df$LUNGTXT1 == "Adenocarcinoma (3100)", c(23, 27, 29, 31)] <- list(3, 1, 0, 0)
df[df$LUNGTXT1 == "Bronchioloalveolar (4102) - carcinoma", c(23, 27, 29, 31)] <- list(4, 1, 0, 2)
df[df$LUNGTXT1 == "Epidermoid (4100) - carcinoma", c(23, 27, 29, 31)] <- list(4, 1, 0, 0)
df[df$LUNGTXT1 == "Epidermoid (4102) - carcinoma", c(23, 27, 29, 31)] <- list(4, 1, 0, 2)
df[df$LUNGTXT1 == "Epidermoid (4112) - carcinoma", c(23, 27, 29, 31)] <- list(4, 1, 1, 2)
df[df$LUNGTXT1 == "Adenocarcinoma (4112)", c(23, 27, 29, 31)] <- list(4, 1, 1, 2)
df[df$LUNGTXT1 == "Epidermoid (3000) and met. carcinoma thyroid", c(23, 27, 29, 31)] <- list(3, 0, 0, 0)
df[df$LUNGTXT1 == "Adenosquamous (3100) - carcinoma", c(23, 27, 29, 31)] <- list(3, 1, 0, 0)
df[df$LUNGTXT1 == "Adenocarcinoma (2002)", c(23, 27, 29, 31)] <- list(2, 0, 0, 2)
df[df$LUNGTXT1 == "Adenocarcinoma (4100)", c(23, 27, 29, 31)] <- list(4, 1, 0, 0)
df[df$LUNGTXT1 == "Adenocarcinoma (1000)", c(23, 27, 29, 31)] <- list(1, 0, 0, 0)

# the remaining ones have then no tumor
df$T[df$T == 9] <- 0

#---------------------------------------------------
# Tumor exact size: 
# only for datasets 251-258, contained in LUNGTXT2
#---------------------------------------------------
df$Tsize <- 0
df$Tsize[df$tum == 1] <- NA

threes <- c("Node 3 mm MTL (P)")
df$Tsize[df$LUNGTXT2 %in% threes] <- 3

fours <-c("Node 4 mm LRL (P)", "Node 4 mm LL (P)", "Node 4 mm MTL (P)" )
df$Tsize[df$LUNGTXT2 %in% fours & df$tum == 1] <- 4

fives <- c("Node 5 mm LRL (C)", "Node 5 mm LL (P)", "Node 5 mm LRL (P)", "Node 5 mm MRL (P)")
df$Tsize[df$LUNGTXT2 %in% fives & df$tum == 1] <- 5

sixs <- c("Node 6 mm MTL (P)", "Node 6 mm MRL (P)", "Node 6 mm URL (P)")
df$Tsize[df$LUNGTXT2 %in% sixs & df$tum == 1] <- 6

sevens <- c("Node 7 mm LRL (P)")
df$Tsize[df$LUNGTXT2 %in% sevens & df$tum == 1] <- 7

eights <- c("Node 8 mm URL (P)", "Node 8 mm LRL (P)", "Node 8 mm LL (P)", "Node 8 mm MTL (P)")
df$Tsize[df$LUNGTXT2 %in% eights & df$tum == 1] <- 8

nines <- c("Node 9 mm MRL (P)", "Node 9 mm left lobe (P)")
df$Tsize[df$LUNGTXT2 %in% nines & df$tum == 1] <- 9

tens <- c("Node 10 mm LRL (P)", "Node 10 mm LRL (C)", "Node 10 mm URL (C)", "Node 10 mm URL (P)")
df$Tsize[df$LUNGTXT2 %in% tens & df$tum == 1] <- 10

fifteens <- c("Tumour 15 mm MRL (P)", "2 Nodes 15 mm LL (P)", "Tumour 15 mm MRL (C)", "Tumour 15 mm LL (P)", "Node 15 mm MRL (C)", "Node 15 mm LL (P)")
df$Tsize[df$LUNGTXT2 %in% fifteens & df$tum == 1] <- 15

twenties <- c("Tumour 20 mm LRL (C)", "Node 20 mm LL (C)", "Node 20 mm LL (P)")
df$Tsize[df$LUNGTXT2 %in% twenties & df$tum == 1] <- 20

twentyfives <- c("Tumour 25 mm LRL (P)", "Tumour 25 mm right lobes (C)", "Node 25 mm MRL (C)" )
df$Tsize[df$LUNGTXT2 %in% twentyfives & df$tum == 1] <- 25

thirties <- c("Node 30 mm MRL (C)", "Tumour 30 mm MRL (C)", "Tumour 30 mm LL (C)")
df$Tsize[df$LUNGTXT2 %in% thirties & df$tum == 1] <- 30

#---------------------------------------------------------------------------------
# Tumor region: 
# LL left lobe, URL: upper right lobe, 
# MRL: middle right lobe, LRL: lower right lobe, MTL: transverse lobe
# Info only available for groups 251-258
#---------------------------------------------------------------------------------
df$Treg <- 0
df$Treg[df$tum == 1] <- "n/a"


LL <- c("Node 5 mm LL (P)", "Node 4 mm LL (P)", "Node 8 mm LL (P)", "2 Nodes 15 mm LL (P)", "Node 20 mm LL (C)", "Tumour 30 mm LL (C)",
	  "Tumour 15 mm LL (P)", "Node 15 mm LL (P)", "Node 20 mm LL (P)", "Node 9 mm left lobe (P)")
df$Treg[df$LUNGTXT2 %in% LL & df$tum == 1] <- "LL"

LRL <- c("Tumour 20 mm LRL (C)", "Node 7 mm LRL (P)", "Node 5 mm LRL (C)", "Node 8 mm LRL (P)", "Node 5 mm LRL (P)", "Node 4 mm LRL (P)",
	   "Node 10 mm LRL (P)", "Node 10 mm LRL (C)", "Tumour 25 mm LRL (P)")
df$Treg[df$LUNGTXT2 %in% LRL & df$tum == 1] <- "LRL"

URL <- c("Node 8 mm URL (P)", "Node 6 mm URL (P)", "Node 10 mm URL (C)", "Node 10 mm URL (P)")
df$Treg[df$LUNGTXT2 %in% URL & df$tum == 1] <- "URL"

MTL <- c("Node 6 mm MTL (P)", "Node 8 mm MTL (P)", "Node 4 mm MTL (P)", "Node 3 mm MTL (P)") # middle transverse lobe
df$Treg[df$LUNGTXT2 %in% MTL & df$tum == 1] <- "MTL"

MRL <- c("Tumour 15 mm MRL (P)", "Node 9 mm MRL (P)", "Node 6 mm MRL (P)", "Node 30 mm MRL (C)", "Tumour 30 mm MRL (C)",
	   "Tumour 15 mm MRL (C)", "Node 15 mm MRL (C)", "Node 5 mm MRL (P)", "Tumour 25 mm right lobes (C)", "Node 25 mm MRL (C)" ) # right middle lobe
df$Treg[df$LUNGTXT2 %in% MRL & df$tum == 1] <- "MRL"


#---------------------------------------
# Hyperplasia cases and classification
#---------------------------------------

df$hyper <- 0

# Diagnosis in LUNGTXT1 which are to interpreted as hyperplasia
unique(df$LUNGTXT1[df$tum == 0])
hypdiag <- c("Alveolar epithelial hyperplasia", "Adenoma (alveolar)", "Adenoma (papillary)",
		  "Patch 1 mm RLL", "Small patches LL", "Small patches left lobes", "Small patches 2 mm LRL",
		  "Patch 1 mm LRL", "Patch 3 mm URL", "Patch 2 mm LL", "Squamous metaplasia", 
		  "Patch 1 mm LL", "Adenomatosis - bronchioloalveolar", "Adenomatosis - non diff.",
		  "Adenomatosis - bronchogenic", "Adenoma - bronchioloalveolar", 
		  "Adenomatosis (2) - bronchioloalveolar + non diff.", "Adenomatosis - bronchioloalveolar (annular)",                 
		  "Adenomatosis - squamous metaplasia", "Adenomatosis (2) - bronchioloalveolar + alveolar",
		  "Adenomatosis (2) - bronchioloalveolar + bronchogenic", "Adenoma - non diff.", "Adenoma - bronchogenic", 
		  "Adenomatosis - bronchogenic (annular)", "Adenomatosis - bronchioloalveolar (alveolar)",
		  "Adenomatosis (2) - bronchioloalveolar 2", "Squamous - metaplasia", "Adenomatosis - non diff. (annular)",
		  "Adenomatosis (3) - annular bronchioloalveolar", "Adenomatosis - annular non diff.",
		  "Adenomatosis - bronchioloalveolar keratin.?", "Adenoma (2) - bronchioloalveolar", "Adenomatosis - non diff. (fibrous)",
		  "Adenomatosis - bronchioloalveolar (dissequante)", "Adenomatosis - non diff. (histiocytosis)", 
		  "Adenomatosis - non determined ?", "Adenoma - annular bronchogenic", "Adenoma (2) - non determined (??)",
		  "Squamous (?) - metaplasia", "Adenomatosis (2) - bronchioloalveolar", "Adenomatosis - annular bronchioloalveolar", 
		  "Adenoma (metaplasia) - bronchioloalveolar keratin.?", "Adenomatosis (2) - bronchioloalveolar keratin.",
		  "Adenomatosis - bronchioloalveolar keratin.", "Adenoma - bronchioloalveolar fibrous", "Adenomatosis (2) - non diff.",
		  "Adenomatosis - bronchogenic (high cells)", "Adenomatosis - bronchogenic (mucous cells)", "Bronchopneumonia and hyperplasia", 
		  "Adenomatosis (2) - bronchioloalveolar (fibrous)", "Squamous - metaplasia (2)")

df$hyper[df$LUNGTXT1 %in% hypdiag ] <- 1

#------------------------------------
# Keep track of alveolitis
#-----------------------------------
df$alveolitis <- 0 # Macrophage alveolitis
alvs <- c("Macrophage alveolitis")
df$alveolitis[df$LUNGTXT1 %in% alvs ] <- 1

# Alveolitis size

df$Asize <- 0
df$Asize[df$alveolitis == 1] <- df$EASTSZN[df$alveolitis == 1]

#------------------------------------
#Further classification of hyperplasia

#Alveolar epithelial hyperplasia
df$alvhyper <- 0
alvhyper <- c("Alveolar epithelial hyperplasia")
df$alvhyper[df$LUNGTXT1 %in% alvhyper ] <- 1

#Metaplasia
df$meta <- 0
metas <- c("Squamous metaplasia", "Squamous - metaplasia", "Squamous (?) - metaplasia", "Squamous - metaplasia (2)")
df$meta[df$LUNGTXT1 %in% metas ] <- 1

#Adenomas
df$adenohyper <- 0
adenomas <- c("Adenoma (alveolar)", "Adenoma (papillary)", "Adenomatosis - bronchioloalveolar", "Adenomatosis - non diff.",
			"Adenomatosis - bronchogenic", "Adenoma - bronchioloalveolar", "Adenomatosis (2) - bronchioloalveolar + non diff.",
			"Adenomatosis - bronchioloalveolar (annular)", "Adenomatosis - squamous metaplasia", 
			"Adenomatosis (2) - bronchioloalveolar + alveolar", "Adenomatosis (2) - bronchioloalveolar + bronchogenic",
			"Adenoma - non diff.", "Adenoma - bronchogenic",  "Adenomatosis - bronchogenic (annular)",
			"Adenomatosis - bronchioloalveolar (alveolar)", "Adenomatosis (2) - bronchioloalveolar 2",
			"Adenomatosis - non diff. (annular)", "Adenomatosis (3) - annular bronchioloalveolar",
			"Adenomatosis - annular non diff.", "Adenomatosis - bronchioloalveolar keratin.?", "Adenoma (2) - bronchioloalveolar",
			"Adenomatosis - non diff. (fibrous)", "Adenomatosis - bronchioloalveolar (dissequante)", 
			"Adenomatosis - non diff. (histiocytosis)", "Adenomatosis - non determined ?", "Adenoma - annular bronchogenic",
			"Adenoma (2) - non determined (??)", "Adenomatosis (2) - bronchioloalveolar", "Adenomatosis - annular bronchioloalveolar",
			"Adenoma (metaplasia) - bronchioloalveolar keratin.?", "Adenomatosis (2) - bronchioloalveolar keratin.",
			"Adenomatosis - bronchioloalveolar keratin.", "Adenoma - bronchioloalveolar fibrous", "Adenomatosis (2) - non diff.",
			"Adenomatosis - bronchogenic (high cells)", "Adenomatosis - bronchogenic (mucous cells)", 
			"Adenomatosis (2) - bronchioloalveolar (fibrous)")

df$adenohyper[df$LUNGTXT1 %in% adenomas] <- 1

#Other
df$otherhyper <- 0
df$otherhyper[df$hyper + df$alvhyper + df$meta + df$adenohyper == 1] <- 1

#------------------------------------
# Nodes and patches

df$patch <- 0
patchdiag <- c("Patch 3 mm LL", "Patch 3 mm RML", "Patch 2 mm RLL", "Patch 2 mm RUL", "Patch 2 mm LL", "Patch 3 mm RLL",
			"Patch 4 mm LL", "Patch 2 mm MTL", "Patch 3 mm MTL", "Patch 2 mm LRL", "Patch 1 mm URL", "Patch 2 mm MRL",
			"Patch 2 mm URL", "Patch 3 mm URL", "Patch 2 mm left lobe", "Patch 5 mm URL", "Patch 1 mm LRL", "Patch 3 mm MRL",
			"Patch 5 mm MTL", "Patch 5 mm LL", "Patch 1 mm LL", "Patch 1 mm MRL", "Patch 3 mm LRL", "Patch 4 mm MRL", 
			"Patch 4 mm LRL", "Patch 5 mm LRL", "Patch 2 mm RML", "Patch 3 mm left LL", "Patch 4 mm URL" )

df$patch[df$LUNGTXT2 %in% patchdiag & df$hyper == 1] <- 1

patchdiag1 <- c("Patch 1 mm RLL", "Small patches LL", "Small patches left lobes", "Small patches 2 mm LRL", "Patch 1 mm LRL", 
			"Patch 3 mm URL", "Patch 2 mm LL", "Patch 1 mm LL")

df$patch[df$LUNGTXT1 %in% patchdiag1 & df$hyper == 1] <- 1



df$node <- 0
nodediag <- c("Node 2 mm LL", "Node 5 mm MRL", "Node 1 mm URL", "Node 5 mm URL",  "Node 4 mm LL", "Node 4 mm URL",
			"Node 3 mm LL", "Node 4 mm LRL", "Node 3 mm MTL", "Node 4 mm MRL", "Node 5 mm LL", "Node 2 mm MTL", 
			"Node 2 mm URL", "Node 2 mm LRL", "Node 3 mm LRL", "Node 3 mm MRL", "Node 1 mm LRL", "Node 6 mm MRL",
			"Node 2 mm MRL", "Node 1 mm MTL", "Node 3 mm URL" )
df$node[df$LUNGTXT2 %in% nodediag & df$hyper == 1] <- 1


#------------------------------------------------
# Hyperplasia size in mm is in LUNGTXT1 and LUNGTXT2
# for groups 251-258
#-------------------------------------------------
ones <- c("Patch 1 mm RLL", "Small patches LL", "Small patches left lobes", 
	    "Patch 1 mm LRL", "Patch 1 mm LL")
df$Hsize[df$LUNGTXT1 %in% ones & df$hyper == 1 ] <- 1

twos <- c("Small patches 2 mm LRL", "Patch 2 mm LL" )
df$Hsize[df$LUNGTXT1 %in% twos & df$hyper == 1 ] <- 2

threes <- c("Patch 3 mm URL")
df$Hsize[df$LUNGTXT1 %in% threes & df$hyper == 1 ] <- 3
#---------------------------------
unique(df$LUNGTXT2[df$hyper == 1])

ones <- c("Patch 1 mm URL", "Node 1 mm URL", "Patch 1 mm LRL",
		"Patch 1 mm LL", "Patch 1 mm MRL", "Node 1 mm LRL",
		"Node 1 mm MTL")
df$Hsize[df$LUNGTXT2 %in% ones & df$hyper == 1] <- 1

twos <- c("Patch 2 mm RLL", "Patch 2 mm RUL", "Patch 2 mm LL",
		"Node 2 mm LL", "Patch 2 mm MTL", "Patch 2 mm LRL",
		"Patch 2 mm MRL", "Patch 2 mm URL", "Patch 2 mm left lobe",
		"Patch 2 mm RML", "Node 2 mm MTL", "Node 2 mm URL", "Node 2 mm LRL",
		"Node 2 mm MRL")
df$Hsize[df$LUNGTXT2 %in% twos & df$hyper == 1] <- 2

threes <- c("Patch 3 mm LL", "Patch 3 mm RML", "Patch 3 mm RLL",
		"Patch 3 mm MTL", "Patch 3 mm URL", "Patch 3 mm MRL",
		"Node 3 mm LL", "Node 3 mm MTL", "Patch 3 mm LRL", 
		"Node 3 mm LRL", "Node 3 mm MRL", "Patch 3 mm left LL",
		"Node 3 mm URL")
df$Hsize[df$LUNGTXT2 %in% threes & df$hyper == 1] <- 3

fours <- c("Patch 4 mm LL", "Node 4 mm LL", "Node 4 mm URL", "Node 4 mm LRL",
		"Node 4 mm MRL", "Patch 4 mm MRL", "Patch 4 mm LRL", "Patch 4 mm URL")
df$Hsize[df$LUNGTXT2 %in% fours & df$hyper == 1] <- 4

fives <- c("Node 5 mm MRL", "Node 5 mm URL", "Patch 5 mm URL",
		"Patch 5 mm MTL", "Patch 5 mm LL", "Patch 5 mm LRL", 
		"Node 5 mm LL")
df$Hsize[df$LUNGTXT2 %in% fives & df$hyper == 1] <- 5

sixs <- c("Node 6 mm MRL")
df$Hsize[df$LUNGTXT2 %in% sixs & df$hyper == 1] <- 6


#----------------------
# Hyperplasia region
#----------------------
# info on hyperplasia region is in lUNGTXT1 and LUNGTXT2
LL <- c("Small patches LL", "Small patches left lobes", "Patch 2 mm LL", "Patch 1 mm LL")
df$Hreg[df$LUNGTXT1 %in% LL & df$hyper == 1] <- "LL"

LRL <- c("Small patches 2 mm LRL", "Patch 1 mm RLL", "Patch 1 mm LRL")
df$Hreg[df$LUNGTXT1 %in% LRL & df$hyper == 1] <- "LRL"

URL <- c("Patch 3 mm URL")
df$Hreg[df$LUNGTXT1 %in% URL & df$hyper == 1] <- "URL"

LL <- c("Patch 1 mm LL", "Patch 3 mm left LL", "Patch 3 mm LL", "Patch 4 mm LL", "Node 4 mm LL", 
	  "Patch 2 mm left lobe", "Node 3 mm LL", "Node 5 mm LL", "Patch 2 mm LL", "Node 2 mm LL", "Patch 5 mm LL")
df$Hreg[df$LUNGTXT2 %in% LL & df$hyper == 1] <- "LL"

LRL <- c("Patch 2 mm RLL", "Patch 3 mm RLL", "Patch 1 mm LRL", "Node 4 mm LRL", "Patch 5 mm LRL", "Node 3 mm LRL", "Patch 2 mm LRL",
	   "Patch 3 mm LRL", "Patch 4 mm LRL", "Node 2 mm LRL", "Node 1 mm LRL" )
df$Hreg[df$LUNGTXT2 %in% LRL & df$hyper == 1] <- "LRL"

URL <- c("Patch 1 mm URL", "Patch 3 mm URL", "Node 1 mm URL", "Node 4 mm URL", "Patch 2 mm RUL", "Node 5 mm URL", "Node 2 mm URL", "Patch 2 mm URL",
	   "Patch 5 mm URL", "Patch 4 mm URL", "Node 3 mm URL")
df$Hreg[df$LUNGTXT2 %in% URL & df$hyper == 1] <- "URL"

MTL <- c("Patch 2 mm MTL", "Node 2 mm MTL", "Patch 3 mm MTL", "Patch 5 mm MTL", "Node 3 mm MTL", "Node 1 mm MTL") # middle transverse lobe
df$Hreg[df$LUNGTXT2 %in% MTL & df$hyper == 1] <- "MTL"

MRL <- c("Node 4 mm MRL", "Node 2 mm MRL", "Patch 2 mm MRL", "Node 5 mm MRL", "Patch 4 mm MRL", "Node 3 mm MRL", "Node 6 mm MRL", "Patch 3 mm RML",
	   "Patch 3 mm MRL", "Patch 1 mm MRL", "Patch 2 mm RML") # right middle lobe
df$Hreg[df$LUNGTXT2 %in% MRL & df$hyper == 1] <- "MRL"


#---------------------------------------
# Double diagnosis cases
#---------------------------------------
# In LUNGTXT2 there are further diagnosis, also when df$tum = 1...
# Some rats have to be duplicated
unique(df$LUNGTXT2[df$tum == 1])
 
duptimes <- rep(1, nrow(df))

extras <- c("Adenomatosis - bronchogenic (+osteo.)" , "Adenomatosis - bronchioloalveolar", "Adenoma - bronchioloalveolar", 
		 "Adenoma (metaplasia) - bronchioloalveolar keratin.?", "Adenomatosis (metaplasia??) - bronchioloalveolar keratin.?",
		"Adenomatosis - bronchioloalveolar keratin.", "Adenomatosis (2) - bronchioloalveolar keratin.", "Adenomatosis (3) - non diff.", 
		"Adenomatosis (2) - bronchioloalveolar (fibrous)", "Adenomatosis (2) - bronchioloalveolar", "Adenomatosis - bronchogenic",
		"Adenomatosis (3) - bronchioloalveolar keratin.")
toRep <- which(df$LUNGTXT2 %in% extras & df$tum == 1)

duptimes[toRep] <- 2
#find which rats have to be duplicated
# Create an index of the rows you want with duplications
idx <- rep(1:nrow(df), duptimes)

# Use that index to genderate your new data frame
df <- df[idx,]

# now fix the case number and the diagnosis in duplicated cases

dupidx <- which(idx == idx[c(2:length(idx), 1)]) # find duplicated rows

#are all classified as tumors, the duplicated one has to be classified as hyperplasia,
# beacause of the text in LUNGTXT2
df$tum[dupidx + 1] <- 0
df$T[dupidx + 1] <- 0
df$P[dupidx + 1] <- 0
df$N[dupidx + 1] <- 0
df$M[dupidx + 1] <- 0

df$hyper[dupidx +1] <- 1

df$URATRNO[dupidx + 1] <-  df$URATRNO[dupidx + 1] +1
df$IDCase[dupidx + 1] <- paste(df$IDRat[dupidx +1], df$URATRNO[dupidx +1], sep = "-")


#-----------------------------------
# Exposure information
#-----------------------------------

names(df)[7] <- "drate"  # dose rate
names(df)[10] <- "Ndose" # nominal dose (same for all cohort)
names(df)[8] <- "aboexp" # age begin of exposure in days
names(df)[9] <- "aeoexp" # age end of exposure in days
names(df)[13] <- "aeofup"# age end of follow up in days

df$dde <- 0
df$dae <- 1
df$dde[df$aeoexp > df$aeofup] <- 1 # death during exposure
df$dae[df$aeoexp > df$aeofup] <- 0


#-----------------
# Subset of df 
#-----------------
names(df)
df <- df[ , c(5, 67, 3:4, 7,10, 8:9, 13, 23, 27, 29, 31, 68:87) ]
names(df)

#----------------------
# Save smaller dataset
#----------------------

write.table(df, "./data/CEAFullxxx.txt", sep="\t",row.names=FALSE)




















