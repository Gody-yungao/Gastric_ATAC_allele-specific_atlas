##################################
########Figure4I&FigureS18F#######
##################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
dir.create("/data1/gy/ATAC_for_review/Figure4I&FigureS18F/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure4I&FigureS18F/output")

#########################################################caSNP
caSNP_dosage=fread("/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/input/organoid_genotype/NJGE1001.90sample_caQTL_FDR0.1.SNP.in_corresponding_peak.motifbreakR_anno.FOS::JUND.SNPlist.geno")
colnames(caSNP_dosage)[2]="NJGE1001_dosage"
caSNP_anno=fread("/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/input/SNPlist/90sample_caQTL_FDR0.1.SNP.in_corresponding_peak.motifbreakR_anno.FOS::JUND.SNPlist.txt")
caSNP_CPM=fread("/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/input/organoid.ATAC_CT.95sample_peak_exp/organoid-NJGE1001.ATAC_CT.95sample_IterativeOverlapPeakSet.final.readcount_CPM")[,c(1:4,11:14)]
caSNP=left_join(caSNP_dosage,caSNP_anno,by=c("ID"="SNP_id"))

#
caSNP_interval <- caSNP[, .(ID, chr, bp, bp, REF, ALT, Symbol, alleleDiff, NJGE1001_dosage)]
colnames(caSNP_interval)[3:4]=c("start", "end")
#
setkeyv(caSNP_CPM, c("Chr", "Start", "End"))
#
result_caSNP <- foverlaps(caSNP_interval, caSNP_CPM, 
                     by.x = c("chr", "start", "end"),
                     by.y = c("Chr", "Start", "End"),
                     type = "within",
                     nomatch = NA_integer_)

result_caSNP[, motif_disrupt_anno := fcase(
  NJGE1001_dosage == 2 & alleleDiff < 0, "motif disrupted",
  NJGE1001_dosage == 2 & alleleDiff > 0, "motif preserved",
  NJGE1001_dosage == 0 & alleleDiff < 0, "motif preserved",
  NJGE1001_dosage == 0 & alleleDiff > 0, "motif disrupted",
  NJGE1001_dosage == 1, "motif disrupted/preserved",
  default = NA
)]
table(result_caSNP$motif_disrupt_anno)
#          motif disrupted motif disrupted/preserved           motif preserved 
#                       16                        24                        22
fwrite(result_caSNP,"/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/output/NJGE1001.90sample_caQTL_FDR0.1.SNP.in_corresponding_peak.motifbreakR_anno.FOS::JUND.SNPlist.final.txt",
       col.names=T,row.names=F,quote=F,sep="\t")

##
library(ggplot2)
library(ggpubr)
result_caSNP$motif_disrupt_anno <- factor(result_caSNP$motif_disrupt_anno, levels = c("motif disrupted", "motif disrupted/preserved", "motif preserved"))

#
comparisons <- list(c("motif disrupted", "motif disrupted/preserved"),   
                   c("motif disrupted", "motif preserved"),  
                   c("motif disrupted/preserved", "motif preserved"))  

#
make_p <- function(df, y_var, y_label, ylim_scale = 1.4,
                     comparisons, motif_vals = c("#FFC359", "#4CAF50", "#5C81C9")) {

  y_sym <- sym(y_var)

  #
  y_max <- max(df[[y_var]], na.rm = TRUE)

  ggplot(df, aes(x = motif_disrupt_anno, y = !!y_sym)) +
    geom_boxplot(
      aes(color = motif_disrupt_anno),
      fill = "white",
      width = 0.6,
      outlier.shape = NA
    ) +
    geom_point(
      aes(color = motif_disrupt_anno),
      position = position_jitterdodge(
        jitter.width = 0,
        jitter.height = 0,
        dodge.width = 0.8
      ),
      size = 1.3,
      alpha = 0.6
    ) +
    stat_compare_means(
      comparisons = comparisons,
      method = "wilcox.test",
      #
      label = "p.format",
      label.sep = " ",
      step.increase = 0.15,
      size = 3.5,
      vjust = 0.5
    ) +
    scale_color_manual(values = motif_vals) +
    labs(
      y = y_label
    ) +
    ylim(NA, y_max * ylim_scale) +
    theme(
      panel.border = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.3),
      axis.ticks = element_line(color = "black", linewidth = 0.3),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      strip.background = element_rect(fill = "#F0F0F0"),
      strip.text = element_text(
        size = 8.5,
        face = "bold",
        margin = margin(2, 0, 2, 0)
      ),
      axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      legend.position = "none"
    )
}

#
p1_ATAC <- make_p(result_caSNP, "ATAC_CPM", "ATAC-seq CPM", comparisons = comparisons)
p1_IgG  <- make_p(result_caSNP, "IgG_CPM",  "CUT&Tag IgG CPM", comparisons = comparisons)
p1_FOS  <- make_p(result_caSNP, "FOS_CPM",  "CUT&Tag FOS CPM", comparisons = comparisons)
p1_JUND <- make_p(result_caSNP, "JUND_CPM", "CUT&Tag JUND CPM", comparisons = comparisons) 
##
library(cowplot)
p1 <- plot_grid(
  p1_IgG, p1_FOS, p1_JUND, p1_ATAC,
  nrow = 1,
  align = "hv"
)
ggsave(p1,filename="NJGE1001.90sample_caQTL_FDR0.1.SNP.in_corresponding_peak.motifbreakR_anno.FOS::JUND.SNPlist.final.boxplot.pdf",
       width=9,height=4)  ##Figure4I

#########################################################asSNP
asSNP_dosage=fread("/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/input/organoid_genotype/NJGE1001.90sample_ASCA_FDR0.1.SNP.motifbreakR_anno.FOS::JUND.SNPlist.geno")
colnames(asSNP_dosage)[2]="NJGE1001_dosage"
asSNP_anno=fread("/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/input/SNPlist/90sample_ASCA_FDR0.1.SNP.motifbreakR_anno.FOS::JUND.SNPlist.txt")
asSNP_CPM=fread("/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/input/organoid.ATAC_CT.95sample_peak_exp/organoid-NJGE1001.ATAC_CT.95sample_IterativeOverlapPeakSet.final.readcount_CPM")[,c(1:4,11:14)]
asSNP=left_join(asSNP_dosage,asSNP_anno,by=c("ID"="SNP_id"))

#
asSNP_interval <- asSNP[, .(ID, chr, bp, bp, REF, ALT, Symbol, alleleDiff, NJGE1001_dosage)]
colnames(asSNP_interval)[3:4]=c("start", "end")
#
setkeyv(asSNP_CPM, c("Chr", "Start", "End"))
#
result_asSNP <- foverlaps(asSNP_interval, asSNP_CPM, 
                     by.x = c("chr", "start", "end"),
                     by.y = c("Chr", "Start", "End"),
                     type = "within",
                     nomatch = NA_integer_)

result_asSNP[, motif_disrupt_anno := fcase(
  NJGE1001_dosage == 2 & alleleDiff < 0, "motif disrupted",
  NJGE1001_dosage == 2 & alleleDiff > 0, "motif preserved",
  NJGE1001_dosage == 0 & alleleDiff < 0, "motif preserved",
  NJGE1001_dosage == 0 & alleleDiff > 0, "motif disrupted",
  NJGE1001_dosage == 1, "motif disrupted/preserved",
  default = NA
)]
table(result_asSNP$motif_disrupt_anno)
#          motif disrupted motif disrupted/preserved           motif preserved 
#                       20                        22                        27
fwrite(result_asSNP,"/data1/gy/ATACseq_RWAS/caQTL_vs_ASCA_CHN100K/FOS_JUND_binding_SNP/output/NJGE1001.90sample_ASCA_FDR0.1.SNP.motifbreakR_anno.FOS::JUND.SNPlist.final.txt",
       col.names=T,row.names=F,quote=F,sep="\t")

##
library(ggplot2)
result_asSNP$motif_disrupt_anno <- factor(result_asSNP$motif_disrupt_anno, levels = c("motif disrupted", "motif disrupted/preserved", "motif preserved"))
#
comparisons <- list(c("motif disrupted", "motif disrupted/preserved"),   
                   c("motif disrupted", "motif preserved"),  
                   c("motif disrupted/preserved", "motif preserved"))  

#
p2_ATAC <- make_p(result_asSNP, "ATAC_CPM", "ATAC-seq CPM", comparisons = comparisons)
p2_IgG  <- make_p(result_asSNP, "IgG_CPM",  "CUT&Tag IgG CPM", comparisons = comparisons)
p2_FOS  <- make_p(result_asSNP, "FOS_CPM",  "CUT&Tag FOS CPM", comparisons = comparisons)
p2_JUND <- make_p(result_asSNP, "JUND_CPM", "CUT&Tag JUND CPM", comparisons = comparisons) 
##
library(cowplot)
p2 <- plot_grid(
   p2_IgG, p2_FOS, p2_JUND, p2_ATAC,
  nrow = 1,
  align = "hv"
)
ggsave(p2,filename="NJGE1001.90sample_ASCA_FDR0.1.SNP.motifbreakR_anno.FOS::JUND.SNPlist.final.boxplot.pdf",
       width=9,height=4) ##FigureS18F
q()

