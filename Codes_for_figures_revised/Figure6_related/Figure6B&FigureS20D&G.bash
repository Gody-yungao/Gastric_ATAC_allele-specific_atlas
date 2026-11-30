#######################################
#########Figure6B&FigureS20D&G#########
#######################################
################################################
#####1.manhatton plot(coloc.abf/PWCoCo PP4)#####FigureS20G
################################################
/Public/gaoyun/software/R-4.2.0/bin/R
suppressMessages(library(data.table))
suppressMessages(library(dplyr))
suppressMessages(library(ggplot2))
library(ggplot2)
library(magrittr)
library(tidyr)
library(dplyr)
library(ggrepel)
library(data.table)
library(cowplot)
coloc_all = read.csv('/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PPH4.chr1_22.with_rsID.csv')[,-c(2:3)]
PWCoCo_all = read.csv('/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PP4.maxH4.PWCoCo.csv')[,-c(2:3)]
Peak = data.frame(fread('/data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz'))
Peak$X.Chr=substr(Peak$X.Chr,4,nchar(Peak$X.Chr))
#
coloc = coloc_all[order(coloc_all$PPH4),]
coloc = coloc[which(coloc$HitSNP >= 30),]

#
PWCoCo = PWCoCo_all[order(PWCoCo_all$H4),]
PWCoCo = PWCoCo[which(PWCoCo$nsnps >= 30),]
PWCoCo$order = 1:nrow(PWCoCo)
#
Peak = Peak[,c('X.Chr','Geneid','Start','End')]
coloc = merge(coloc,Peak,by.x='Peak',by.y='Geneid')
colnames(coloc)[2]="Coloc.PP4"
colnames(coloc)[6]="Coloc.HitSNP"
coloc = merge(coloc,PWCoCo,by.x='Peak',by.y='PeakID')
colnames(coloc)[22]="PWCoCo.PP4"
colnames(coloc)[17]="PWCoCo.HitSNP"
#
d = coloc[,c('X.Chr','Start','End','Peak',"Coloc.HitSNP",'Coloc.PP4',"PWCoCo.HitSNP",'PWCoCo.PP4')]
colnames(d)[1] = 'CHR'

#
hg19_size=fread("/data1/gy/public/genome/hg19/hg19.chrom.sizes")
hg19_autosomes <- hg19_size[
  grepl("^chr[0-9]+$", V1) 
][
  order(as.numeric(sub("chr", "", V1)))
]
#
hg19_autosomes$CHR <- as.numeric(sub("chr", "", hg19_autosomes$V1))

#
hg19_autosomes$V2 <- as.numeric(hg19_autosomes$V2)
hg19_autosomes$cumlen <- cumsum(hg19_autosomes$V2)
hg19_autosomes$offset <- c(0, head(hg19_autosomes$cumlen, -1))

#
tick_info <- hg19_autosomes %>%
  dplyr::mutate(center = offset + V2 / 2)

ticks <- tick_info$center
tick_labels <- paste0("chr", tick_info$CHR)

ticklim <- c(0, max(hg19_autosomes$cumlen))

#
d <- d %>%
  dplyr::filter(CHR %in% 1:22) %>%
  dplyr::arrange(CHR, Start)

#
d$CHR=as.numeric(d$CHR)
d <- d %>%
  dplyr::left_join(hg19_autosomes[, c("CHR","offset")], by="CHR") %>%
  dplyr::mutate(pos = Start + offset)

##
chr_labs<-as.character(unique(d$CHR))

##
ylimit=1

##
d_long <- d %>%
  pivot_longer(
    cols = c("Coloc.HitSNP", "Coloc.PP4", "PWCoCo.HitSNP", "PWCoCo.PP4"),
    names_to = c("method", ".value"),
    names_sep = "\\."
  ) %>%
  mutate(
    method = factor(method, 
                   levels = c("Coloc", "PWCoCo"),
                   labels = c("Coloc.abf", "PWCoCo"))
  )
#
d_mirror <- d_long %>%
  mutate(
    PP4_plot = ifelse(method == "Coloc.abf", PP4, -PP4)
  )
##
d_mirror_pos <- d_mirror[abs(d_mirror$PP4_plot) >= 0.5,]

###################################
p <- ggplot(d_mirror, aes(x = pos, y = PP4_plot, fill = method)) +  
  geom_point(
    aes(size = HitSNP),
    colour = "black", 
    shape = 21,
    alpha = 0.8
  ) +  
  
  #
  scale_x_continuous(
    name = "Chromosome", 
    breaks = ticks, 
    labels = c(1:22), 
    limits = ticklim,
    expand = c(0.01, 0.01)
  ) +  
  
  #
  scale_y_continuous(  
    name = "PP4",  
    limits = c(-ylimit, ylimit),   
    breaks = seq(-ylimit, ylimit, by = 0.25),
    labels = abs(seq(-ylimit, ylimit, by = 0.25)),
    expand = c(0.02, 0.02)  
  ) +   
  
  #
  geom_hline(yintercept = 0.5, colour = "gray50", linetype = "dashed", linewidth = 0.5) +  
  geom_hline(yintercept = -0.5, colour = "gray50", linetype = "dashed", linewidth = 0.5) +  
  geom_hline(yintercept = 0.75, colour = "gray50", linetype = "dashed", linewidth = 0.5) +  
  geom_hline(yintercept = -0.75, colour = "gray50", linetype = "dashed", linewidth = 0.5) +  
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.3) +
  
  #
  scale_fill_manual(
    name = "Method",
    values = c(
      "Coloc.abf" = "#E41A1C",
      "PWCoCo" = "#377EB8"
    )
  ) +
  
  #
  scale_size_continuous(
    name = "SNP hit",
    range = c(2, 6),
    breaks = c(1000, 2000, 3000),
    limits = c(0, 3000)
  )

##
p<-p+geom_text_repel(data=d_mirror_pos, aes(x=pos,y=PP4_plot, label=Peak), colour='black', nudge_y=0.03, size=2.5, force=5, segment.alpha=0.25)

##
p <- p +
  theme_cowplot() +
  theme(
    legend.position = c(1, 1),
    legend.justification = c("right", "top"),

    legend.box = "horizontal",
    legend.background = element_blank(),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8)
  ) +
  guides(
    fill = guide_legend(
      direction = "vertical",
      ncol = 1,
      order = 1
    ),
    size = guide_legend(
      direction = "vertical",
      ncol = 1,
      order = 2
    )
  )
##
dir.create("/data1/gy/ATAC_for_review/Figure6B&FigureS20D&G/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure6B&FigureS20D&G/output")
ggsave(p,filename="RWAS_sig_peaks.Coloc_PWCoCo_result.manhattan.pdf",width=7.5,height=6) ##FigureS20G
q()

########################################
#####2.manhatton plot(RWAS P-value)#####Figure6B
########################################
/Public/gaoyun/software/R-4.2.0/bin/R
setwd("/data1/gy/ATAC_for_review/Figure6B&FigureS20D&G/output")
library(data.table)
library(ggrepel)
library(ggplot2))
library(cowplot))
library(dplyr)
#RWAS result
dataframe=as.data.frame(fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/cv/RWAS.withFDR.result.txt",header=T))

#RWAS with coloc
coloc=read.csv("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PPH4.csv")
coloc=coloc[,c(1,4)]
colnames(coloc)[2]="Coloc.PP4"
PWCoCo=read.csv("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PP4.maxH4.PWCoCo.csv")
PWCoCo=PWCoCo[,c(1,11)]
colnames(PWCoCo)[2]="PWCoCo.PP4"
d=left_join(dataframe,coloc,by=c("ID"="Peak"))
d=left_join(d,PWCoCo,by=c("ID"="PeakID"))
dim(d)
#[1] 6234   23

#hg19
hg19_size=fread("/data1/gy/public/genome/hg19/hg19.chrom.sizes")
hg19_autosomes <- hg19_size[
  grepl("^chr[0-9]+$", V1)
][
  order(as.numeric(sub("chr", "", V1)))
]
#
hg19_autosomes$CHR <- as.numeric(sub("chr", "", hg19_autosomes$V1))

#
hg19_autosomes$V2 <- as.numeric(hg19_autosomes$V2)
hg19_autosomes$cumlen <- cumsum(hg19_autosomes$V2)
hg19_autosomes$offset <- c(0, head(hg19_autosomes$cumlen, -1))

#
tick_info <- hg19_autosomes %>%
  dplyr::mutate(center = offset + V2 / 2)

ticks <- tick_info$center
tick_labels <- paste0("chr", tick_info$CHR)

ticklim <- c(0, max(hg19_autosomes$cumlen))

# 
d <- d %>%
  dplyr::filter(CHR %in% 1:22) %>%
  dplyr::arrange(CHR, P0)

#
d <- d %>%
  dplyr::left_join(hg19_autosomes[, c("CHR","offset")], by="CHR") %>%
  dplyr::mutate(pos = P0 + offset)
  
#
d$TWAS.P.log10=-log10(d$TWAS.P)
d_sig<-d[which(d$TWAS.fdr < 0.1),]
d_sig<-d_sig[order(d_sig$TWAS.P.log10),]
d_sig<-d_sig[!duplicated(d_sig$ID),]
dim(d_sig)
#[1] 27 26
Sig_P_log10_Thresh=-log10(0.00045)
d$Sig_P_log10_Thresh<-Sig_P_log10_Thresh
##
mycols=rep(c("black","gray"),60)

##
d_sig_pos<-d_sig[d_sig$Coloc.PP4 >= 0.5 | d_sig$PWCoCo.PP4 >= 0.5,]

#
chr_labs<-as.character(unique(d$CHR))

#
ylimit=max(d$TWAS.P.log10,na.rm=T)+3

###################################plot
p <- ggplot(d, aes(x = pos, y = TWAS.P.log10, colour = factor(CHR))) +  
  geom_point(size = 0.5) +  
  scale_x_continuous(name = "Chromosome", breaks = ticks, labels = chr_labs, expand = c(0.01, 0.01)) +  
  scale_y_continuous(
    name = expression('-log'[10]*'(P)'),
    limits = c(0, ylimit),   
    breaks = seq(0, ylimit, by = 5),
    expand = c(0, 0)
  ) +  
  scale_colour_manual(values = mycols, guide = FALSE) +  

  geom_hline(yintercept = Sig_P_log10_Thresh, colour = "black", linetype = "dashed",linewidth=0.5) +  

  #
  geom_point(
    data = d_sig,
    aes(
      x = pos, y = TWAS.P.log10,

      #
      fill = case_when(
        PWCoCo.PP4 >= 0.75 ~ "#CB181D",  # 0.75-1
        PWCoCo.PP4 >= 0.5  ~ "#F16913",  # 0.5-0.75
        TRUE                ~ "#67A9CF"    # 0-0.5
      ),

      #
      shape = case_when(
        is.na(Coloc.PP4)      ~ NA_character_,
        Coloc.PP4 < 0.5      ~ "0-0.5",
        Coloc.PP4 < 0.75     ~ "0.5-0.75",
        TRUE                 ~ "0.75-1"
      )
    ),
    colour = "black",
    size = 1.5
  ) +
  scale_fill_identity() +
  scale_shape_manual(
    name = "Coloc.PP4",
    values = c(
      "0-0.5"     = 21,
      "0.5-0.75"  = 22,
      "0.75-1"    = 24
    ),
    breaks = c("0-0.5", "0.5-0.75", "0.75-1")
  ) +
  guides(shape = "none")

#
if (sum(d_sig$TWAS.P.log10 > 0, na.rm = TRUE) > 0) {
  p <- p + geom_text_repel(
    data = d_sig_pos,
    aes(x = pos, y = TWAS.P.log10, label = ID),
    colour = "black",
    nudge_y = 1,
    size = 2.5,
    force = 5,
    segment.alpha = 0.25,
    ylim = c(Sig_P_log10_Thresh+0.1,NA),
    max.overlaps = Inf
  )
}

#
p <- p +
  theme_cowplot() +
  theme(
    axis.text.x = element_text(size = 7, hjust = 0.5),
    axis.text.y = element_text(size = 7),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

#
x_pt  <- 0.85
x_txt <- 0.86

#
y_coloc <- seq(0.93, 0.88, length.out = 3)
legend_shape <- data.frame(
  x = x_pt,
  y = y_coloc,
  shape = c(24, 22, 21),
  label = c("0.75-1", "0.5-0.75", "0-0.5")
)

#
y_pw <- seq(0.80, 0.75, length.out = 3)
legend_color <- data.frame(
  x = x_pt,
  y = y_pw,
  fill = c("#CB181D", "#F16913", "#67A9CF"),
  label = c("0.75-1", "0.5-0.75", "0-0.5")
)

title_pad <- 0.025

p_withlegend <- ggdraw(p) +

  # ---- Coloc.PP4
  geom_point(
    data = legend_shape,
    aes(x = x, y = y, shape = shape),
    fill = "white", colour = "black", size = 1.5
  ) +
  scale_shape_identity() +
  geom_text(
    data = legend_shape,
    aes(x = x_txt, y = y, label = label),
    hjust = 0, size = 2.3
  ) +
  draw_label(
    "Coloc.abf PP4",
    x = x_pt-0.005,
    y = legend_shape$y[1] + title_pad,
    hjust = 0, size = 7
  ) +

  # ---- PWCoCo PP4
  geom_point(
    data = legend_color,
    aes(x = x, y = y, fill = fill),
    shape = 21, size = 1.5, colour = "black"
  ) +
  scale_fill_identity() +
  geom_text(
    data = legend_color,
    aes(x = x_txt, y = y, label = label),
    hjust = 0, size = 2.3
  ) +
  draw_label(
    "PWCoCo PP4",
    x = x_pt-0.005,
    y = legend_color$y[1] + title_pad,
    hjust = 0, size = 7
  )

##
ggsave(p_withlegend,filename="RWAS_result.Pvalue.with_coloc_PWCoCo_PPH4.manhattan.pdf",width=8.5,height=4) ##Figure6B
q()

########################################
#####3.manhatton plot(RWAS Z-score)#####FigureS20D
########################################
/Public/gaoyun/software/R-4.2.0/bin/R
setwd("/data1/gy/ATAC_for_review/Figure6B&FigureS20D&G/output")
library(data.table)
library(ggrepel)
library(ggplot2))
library(cowplot))
library(dplyr)
#RWAS result
dataframe=as.data.frame(fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/cv/RWAS.withFDR.result.txt",header=T))

#RWAS with coloc
coloc=read.csv("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PPH4.csv")
coloc=coloc[,c(1,4)]
colnames(coloc)[2]="Coloc.PP4"
PWCoCo=read.csv("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PP4.maxH4.PWCoCo.csv")
PWCoCo=PWCoCo[,c(1,11)]
colnames(PWCoCo)[2]="PWCoCo.PP4"
d=left_join(dataframe,coloc,by=c("ID"="Peak"))
d=left_join(d,PWCoCo,by=c("ID"="PeakID"))
dim(d)
#[1] 6234   23

#hg19
hg19_size=fread("/data1/gy/public/genome/hg19/hg19.chrom.sizes")
hg19_autosomes <- hg19_size[
  grepl("^chr[0-9]+$", V1)
][
  order(as.numeric(sub("chr", "", V1)))
]
#
hg19_autosomes$CHR <- as.numeric(sub("chr", "", hg19_autosomes$V1))

#
hg19_autosomes$V2 <- as.numeric(hg19_autosomes$V2)
hg19_autosomes$cumlen <- cumsum(hg19_autosomes$V2)
hg19_autosomes$offset <- c(0, head(hg19_autosomes$cumlen, -1))

#
tick_info <- hg19_autosomes %>%
  dplyr::mutate(center = offset + V2 / 2)

ticks <- tick_info$center
tick_labels <- paste0("chr", tick_info$CHR)

ticklim <- c(0, max(hg19_autosomes$cumlen))

#
d <- d %>%
  dplyr::filter(CHR %in% 1:22) %>%
  dplyr::arrange(CHR, P0)

#
d <- d %>%
  dplyr::left_join(hg19_autosomes[, c("CHR","offset")], by="CHR") %>%
  dplyr::mutate(pos = P0 + offset)

#
Sig_Z_Thresh=3.557
d$Sig_Z_Thresh<-Sig_Z_Thresh
d_sig<-d[which(abs(d$TWAS.Z) > d$Sig_Z_Thresh),]
d_sig<-d_sig[order(abs(d_sig$TWAS.Z)),]
d_sig<-d_sig[!duplicated(d_sig$ID),]
dim(d_sig)
#[1] 27 26

##
mycols=rep(c("gray35","gray72"),60)

##
if(sum(d_sig$TWAS.Z > 0) > 0){
	d_sig_pos <- d_sig[(d_sig$Coloc.PP4 >= 0.5 | d_sig$PWCoCo.PP4 >= 0.5) & d_sig$TWAS.Z > 0,]
}
	
if(sum(d_sig$TWAS.Z < 0) > 0){
	d_sig_neg <- d_sig[(d_sig$Coloc.PP4 >= 0.5 | d_sig$PWCoCo.PP4 >= 0.5) & d_sig$TWAS.Z < 0,]
}

##
chr_labs<-as.character(unique(d$CHR))

##
ylimit=max(abs(dataframe$'TWAS.Z'),na.rm=T)+1

############################plot
p <- ggplot(d, aes(x = pos, y = TWAS.Z, colour = factor(CHR))) +  
  geom_point(size = 0.5) +  
  scale_x_continuous(name = "Chromosome", breaks = ticks, labels = chr_labs) +  
  scale_y_continuous(
    name = "Z score",
    limits = c(-ylimit, ylimit),
    breaks = seq(0, ylimit, by = 5) %>% c(-rev(seq(0, ylimit, by = 5)), seq(0, ylimit, by = 5))
  ) +  
  scale_colour_manual(values = mycols, guide = FALSE) +  

  geom_hline(yintercept = 0, colour = "black") +  
  geom_hline(yintercept = Sig_Z_Thresh, colour = "black", linetype = "dashed", linewidth = 0.5) +  
  geom_hline(yintercept = -Sig_Z_Thresh, colour = "black", linetype = "dashed", linewidth = 0.5) +  

  #
  geom_point(
    data = d_sig,
    aes(
      x = pos, y = TWAS.Z,

      #
      fill = case_when(
        PWCoCo.PP4 >= 0.75 ~ "#CB181D",  # 0.75-1
        PWCoCo.PP4 >= 0.5  ~ "#F16913",  # 0.5-0.75
        TRUE                ~ "#67A9CF"    # 0-0.5
      ),

      #
      shape = case_when(
        is.na(Coloc.PP4)      ~ NA_character_,
        Coloc.PP4 < 0.5      ~ "0-0.5",
        Coloc.PP4 < 0.75     ~ "0.5-0.75",
        TRUE                 ~ "0.75-1"
      )
    ),
    colour = "black",
    size = 1.5
  ) +
  scale_fill_identity() +
  scale_shape_manual(
    name = "Coloc.PP4",
    values = c(
      "0-0.5"     = 21,
      "0.5-0.75"  = 22,
      "0.75-1"    = 24
    ),
    breaks = c("0-0.5", "0.5-0.75", "0.75-1")
  ) +
  guides(shape = "none")

#
if (sum(d_sig$TWAS.Z > 0, na.rm = TRUE) > 0) {
  p <- p + geom_text_repel(
    data = d_sig_pos,
    aes(x = pos, y = TWAS.Z, label = ID),
    colour = "black",
    nudge_y = 1,
    size = 2.5,
    force = 5,
    segment.alpha = 0.25,
    ylim = c(Sig_Z_Thresh + 0.1, NA)
  )
}

if (sum(d_sig$TWAS.Z < 0, na.rm = TRUE) > 0) {
  p <- p + geom_text_repel(
    data = d_sig_neg,
    aes(x = pos, y = TWAS.Z, label = ID),
    colour = "black",
    nudge_y = -1,
    size = 2.5,
    force = 5,
    segment.alpha = 0.25,
    ylim = c(NA, -Sig_Z_Thresh - 0.1)
  )
}

#
p <- p +
  theme_cowplot() +
  theme(
    axis.text.x = element_text(size = 7, hjust = 0.5),
    axis.text.y = element_text(size = 7),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

#
x_pt  <- 0.85
x_txt <- 0.86

#
y_coloc <- seq(0.93, 0.88, length.out = 3)
legend_shape <- data.frame(
  x = x_pt,
  y = y_coloc,
  shape = c(24, 22, 21),
  label = c("0.75-1", "0.5-0.75", "0-0.5")
)

#
y_pw <- seq(0.80, 0.75, length.out = 3)
legend_color <- data.frame(
  x = x_pt,
  y = y_pw,
  fill = c("#CB181D", "#F16913", "#67A9CF"),
  label = c("0.75-1", "0.5-0.75", "0-0.5")
)

title_pad <- 0.025

p_withlegend <- ggdraw(p) +

  # ---- Coloc.PP4
  geom_point(
    data = legend_shape,
    aes(x = x, y = y, shape = shape),
    fill = "white", colour = "black", size = 1.5
  ) +
  scale_shape_identity() +
  geom_text(
    data = legend_shape,
    aes(x = x_txt, y = y, label = label),
    hjust = 0, size = 2.3
  ) +
  draw_label(
    "Coloc.abf PP4",
    x = x_pt-0.005,
    y = legend_shape$y[1] + title_pad,
    hjust = 0, size = 7
  ) +

  # ---- PWCoCo PP4
  geom_point(
    data = legend_color,
    aes(x = x, y = y, fill = fill),
    shape = 21, size = 1.5, colour = "black"
  ) +
  scale_fill_identity() +
  geom_text(
    data = legend_color,
    aes(x = x_txt, y = y, label = label),
    hjust = 0, size = 2.3
  ) +
  draw_label(
    "PWCoCo PP4",
    x = x_pt-0.005,
    y = legend_color$y[1] + title_pad,
    hjust = 0, size = 7
  )
##
ggsave(p_withlegend,filename="RWAS_result.zscore.with_coloc_PWCoCo_PPH4.manhattan.pdf",width=7.5,height=4) ##FigureS20D
q()

