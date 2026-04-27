#----------------------------------------------------------
# Plotting the exposure response relations for initiation and promotion
# jck, 2025/12/10
#----------------------------------------------------------
rm(list =ls())

# plotting
library(ggplot2)
library(ggpubr)
library(ggprism)
library(ggrepel)
library(scales)
library(gplots)
library(cowplot)
library(patchwork)
library(magrittr)
library(reshape2)
library(stringr)
library(directlabels)
library(metR)
library(RColorBrewer)
library(forcats)

# http://www.cookbook-r.com/Graphs/Colors_(ggplot2)/
# The palette with grey:
cbPalette <- c("#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

# The palette with black:
cbbPalette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

#----------------------------------------
# parameter estimates for hyperplasia
#----------------------------------------
Y_0 <- exp(-5.6389169161395) 
Y_1 <- exp(-1.9740*10) 
Y_2 <- -0.56860517542537 
g_0 <- 0.061334616624322
g_1 <- 8.2807*0.001 
g_2 <- 2.7865*0.01 
alpha <- 1.595716*0.1
delta <- 1.96*1e-4 

#----------------------------------------
# parameter estimates Kaiser et al. 2004 for CEA rats, fatal
#----------------------------------------
Y_0k <- 7.4448e-13 # week^-2
Y_1k <- 19481.6 
Y_2k <- 0.00284566
g_0k <- 0.0732086 
g_1k <- 0.0173301
g_2k <- 0.231126 

#----------------------------------------
# parameter estimates Heidenreich et al. 2000 for CEA rats, incidental
#----------------------------------------
Y_0h <- 0.15e-6 # week^-2
Y_1h <- 1.99 
Y_2h <- 1.4e-3
g_0h <- 8.2e-2 
g_1h <- 0.93e-2
g_2h <- 0.1 

#----------------------------------------------------
# exposure grid
#----------------------------------------------------

intWL <- .1
seqWL <- seq(0,34,intWL)

#groups <- c("RnD6","RnD12","RnPr","RnD3","RnD1","RnAg")
#grpWL <- c(2.44,2.25,10.31,10.12,33.2,26.62)

groups <- c("RnD12","RnD1")
grpWL <- c(2.25,33.2)

#groups <- c("RnD1")
#grpWL <- c(33.2)

#----------------------------------------------------
# initiation
#----------------------------------------------------

Y_d <- Y_0*(1+Y_1 * seqWL * exp(-Y_2*seqWL))
Y_bsl <- rep(Y_0,length(seqWL))
Y_d_grp <- Y_0*(1+Y_1 * grpWL * exp(-Y_2*grpWL))

#----------------------------------------------------
# promotion
#----------------------------------------------------

g_d <- g_0 + g_2*(1-exp(-g_1/g_2*seqWL))
g_bsl <- rep(g_0,length(seqWL))
g_d_grp <- g_0 + g_2*(1-exp(-g_1/g_2*grpWL))

#----------------------------------------------------
# promotion, Kaiser 2004
#----------------------------------------------------

g_dk <- g_0k + g_2k*(1-exp(-g_1k/g_2k*seqWL))
g_bslk <- rep(g_0k,length(seqWL))
g_d_grpk <- g_0k + g_2k*(1-exp(-g_1k/g_2k*grpWL))

#----------------------------------------------------
# promotion, Heidenreich 2000
#----------------------------------------------------

g_dh <- g_0h + g_2h*(1-exp(-g_1h/g_2h*seqWL))
g_bslh <- rep(g_0h,length(seqWL))
g_d_grph <- g_0h + g_2h*(1-exp(-g_1h/g_2h*grpWL))

#----------------------------------------------------
# data frame
#----------------------------------------------------
headline <- c("target","drate","value")
df.i <- data.frame("Initiation: new foci",seqWL,Y_d)
names(df.i) <- headline
df.p <- data.frame("Promotion: net growth",seqWL,g_d)
names(df.p) <- headline

#pf.l <- rbind(df.i,df.p)
#pf.l <- rbind(df.i)
pf.l <- rbind(df.p)

headline <- c("target","group","drate","value")
gf.i <- data.frame("Initiation: new foci",groups,grpWL,Y_d_grp)
names(gf.i) <- headline
gf.p <- data.frame("Promotion: net growth",groups,grpWL,g_d_grp)
names(gf.p) <- headline

#pf.p <- rbind(gf.i,gf.p)
#pf.p <- rbind(gf.i)
pf.p <- rbind(gf.p)

#bsl <- c(Y_0,g_0)
#tgt <- c("Initiation: new TCIs","Promotion: net growth")
#bsl <- c(Y_0)
#tgt <- c("Initiation: new foci")
bsl <- c(g_0)
tgt <- c("Promotion: net growth")
pf.vl <- data.frame(tgt,bsl)
names(pf.vl) <- c("target","bsl")

#--------------------------------------------------------
# plotting
#--------------------------------------------------------

fp.1 <- ggplot() + 
  #ggtitle("All exposure scenarios") +
  geom_hline(data = pf.vl, aes(yintercept = bsl), linetype = "dashed", color = cbPalette[1], linewidth = 1) + 
  #geom_pointrange(data = pf.1, aes(x = doseGy, y = AssignShare, ymin = AS_025, ymax = AS_975, group = scenario), size = 0.1) +
  geom_line(data = pf.l, aes(x = drate, y = value, group = target), color = "black", linewidth = 1) +
  geom_point(data = pf.p, aes(x = drate, y = value, color = group, group = target), size = 3) +
  #geom_text(data = pf.1, aes(x = doseGy, y = AssignShare, label = authoryear), hjust=0, vjust=0) +
  geom_label_repel(data = pf.p, aes(x = drate, y = value, label = group),
                   box.padding   = 0.35, 
                   point.padding = 0.5,
                   max.overlaps = Inf,
                   segment.color = 'grey50') +
  #geom_ribbon(data = pf.1, aes(x=aeofup, ymin=lo*1e4, ymax=hi*1e4, group = histo), linetype=0, alpha=0.1) +
  #geom_vline(xintercept = 1942, linetype = "dashed") + 
  #geom_text(data = pf.1, aes(x=1942, y=0.8, label = "1942"), angle = 90, vjust = -1) +
  #geom_textvline(data = pf.1, label = "1942", xintercept = 1942, vjust = -.5, linetype = 2) +
  #geom_text(aes(x=1942, y=0.8, label="1942",) angle=90, vjust = 1.2) +
  #facet_grid(Sex ~ Par, labeller = labeller(Par = label_parsed)) +
  facet_grid(target ~ ., scales="free_y") +
  scale_x_continuous(name = "Exposure rate (WL)", limits = c(0,35), breaks = seq(0,35,5)) +
  #scale_x_log10(name = "Central dose (Gy)", limits = c(0.0035,1)) +
  #scale_x_discrete(name = "Rat age (days)") +
  #scale_y_log10(name = bquote('Hazard '(yr^-1)),
  #breaks = trans_breaks("log10", function(x) 10^x),
  #              labels = trans_format("log10", math_format(10^.x))) +
  scale_y_continuous(name="Cells per week") +
  #scale_y_log10(name="Cases in 10,000 rats per day",limits=c(0.0316,10)) +
  #scale_color_manual(values=cbPalette) +
  #scale_color_manual(values=cbPalette[c(1,3,2,7)]) +
  scale_color_manual(values=cbPalette[c(7,3,4,3)]) +
  scale_shape_manual(values=c(19,15,18))+
  #scale_alpha_manual(values=c(0.2, 1)) +
  #scale_linetype_manual(values = c("solid","dashed","solid")) +
  guides(size="none",shape = "none",color="none") + 
  theme(plot.title = element_text(size=15), text = element_text(size=15), 
        legend.position = "inside", legend.position.inside = c(.2,0.8)) 
#  + theme_bw()  # use a white background
print(fp.1)

#----------------------------------------------------
# data frame
#----------------------------------------------------
headline <- c("Study","drate","value")
df.p <- data.frame("present study",seqWL,g_d)
names(df.p) <- headline

df.pk <- data.frame("Kaiser 2004",seqWL,g_dk)
names(df.pk) <- headline

df.ph <- data.frame("Heidenreich 2000",seqWL,g_dh)
names(df.ph) <- headline

pf.s <- rbind(df.p, df.pk, df.ph)

bsl.s <- c(g_0,g_0k, g_0h)
study <- c("present study","Kaiser 2004","Heidenreich 2000")
pf.vl.s <- data.frame(study,bsl.s)
names(pf.vl.s) <- c("Study","bsl")

#--------------------------------------------------------
# plotting
#--------------------------------------------------------

fp.2 <- ggplot() + 
  #ggtitle("All exposure scenarios") +
  geom_hline(data = pf.vl.s, aes(yintercept = bsl, color = Study), linetype = "dashed", linewidth = 1) + 
  #geom_pointrange(data = pf.1, aes(x = doseGy, y = AssignShare, ymin = AS_025, ymax = AS_975, group = scenario), size = 0.1) +
  geom_line(data = pf.s, aes(x = drate, y = value, group = Study, color = Study), linewidth = 1) +
  #geom_point(data = pf.p, aes(x = drate, y = value, color = target, group = target), size = 3) +
  #geom_text(data = pf.1, aes(x = doseGy, y = AssignShare, label = authoryear), hjust=0, vjust=0) +
  #geom_label_repel(data = pf.p, aes(x = drate, y = value, label = group),
  #                 box.padding   = 0.35, 
  #                 point.padding = 0.5,
  #                 max.overlaps = Inf,
  #                 segment.color = 'grey50') +
  #geom_ribbon(data = pf.1, aes(x=aeofup, ymin=lo*1e4, ymax=hi*1e4, group = histo), linetype=0, alpha=0.1) +
  #geom_vline(xintercept = 1942, linetype = "dashed") + 
  #geom_text(data = pf.1, aes(x=1942, y=0.8, label = "1942"), angle = 90, vjust = -1) +
  #geom_textvline(data = pf.1, label = "1942", xintercept = 1942, vjust = -.5, linetype = 2) +
  #geom_text(aes(x=1942, y=0.8, label="1942",) angle=90, vjust = 1.2) +
  #facet_grid(Sex ~ Par, labeller = labeller(Par = label_parsed)) +
  #facet_grid(target ~ ., scales="free_y") +
  scale_x_continuous(name = "Exposure rate (WL)", limits = c(0,35), breaks = seq(0,35,5)) +
  #scale_x_log10(name = "Central dose (Gy)", limits = c(0.0035,1)) +
  #scale_x_discrete(name = "Rat age (days)") +
  #scale_y_log10(name = bquote('Hazard '(yr^-1)),
  #breaks = trans_breaks("log10", function(x) 10^x),
  #              labels = trans_format("log10", math_format(10^.x))) +
  scale_y_continuous(name="Net hyperplasia growth (cells per week)") +
  #scale_y_log10(name="Cases in 10,000 rats per day",limits=c(0.0316,10)) +
  #scale_color_manual(values=cbPalette) +
  #scale_color_manual(values=cbPalette[c(1,3,2,7)]) +
  scale_color_manual(values=cbPalette[c(2,7,4,3)]) +
  scale_shape_manual(values=c(19,15,18))+
  #scale_alpha_manual(values=c(0.2, 1)) +
  #scale_linetype_manual(values = c("solid","dashed","solid")) +
  guides(size="none",shape = "none") + 
  theme(plot.title = element_text(size=15), text = element_text(size=15), 
        legend.position = "inside", legend.position.inside = c(.2,0.8), legend.title = element_blank()) 
#  + theme_bw()  # use a white background
print(fp.2)

ggsave("promocomp.eps", width = 8, height = 6, device=cairo_ps,fallback_resolution = 600)
