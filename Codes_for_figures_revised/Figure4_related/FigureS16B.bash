################################
###########FigureS16B###########
################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
caQTL_0.1=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result_add/TMM_exp/19.sex_age_Hp_lesion_smoke_drink_teadrink_celltype-proportion_PC1_5_TSSenrich_FRiP_depth_peer1_9/200kb_nominal/89sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caQTL_0.1_inOCR=subset(caQTL_0.1, pheno_var_dist==0)
###
fdr_thresholds <- c(0.1, 0.05, 0.01, 0.005, 0.001)
fdr_stats <- data.frame(
  FDR_threshold = c("0.1", "0.05", "0.01", "0.005", "0.001"),
  n_caOCRs = sapply(fdr_thresholds, function(t) 
    length(unique(caQTL_0.1[FDR < t, pheno_id])))
)
fdr_stats_inOCR <- data.frame(
  FDR_threshold = c("0.1", "0.05", "0.01", "0.005", "0.001"),
  n_caOCRs_withcaSNPinOCR = sapply(fdr_thresholds, function(t) 
    length(unique(caQTL_0.1_inOCR[FDR < t, pheno_id])))
)
fdr_stats_forplot = merge(fdr_stats,fdr_stats_inOCR)
fdr_stats_forplot$n_caOCRs_withoutcaSNPinOCR=fdr_stats_forplot$n_caOCRs-fdr_stats_forplot$n_caOCRs_withcaSNPinOCR
fdr_stats_forplot$FDR_threshold=factor(fdr_stats_forplot$FDR_threshold, levels=c("0.1", "0.05", "0.01", "0.005", "0.001"))
fdr_stats_forplot$pct_withcaSNP <- (fdr_stats_forplot$n_caOCRs_withcaSNPinOCR / fdr_stats_forplot$n_caOCRs) * 100  
fdr_stats_forplot$pct_withoutcaSNP <- (fdr_stats_forplot$n_caOCRs_withoutcaSNPinOCR / fdr_stats_forplot$n_caOCRs) * 100  
fwrite(fdr_stats_forplot,"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result_add/TMM_exp/19.sex_age_Hp_lesion_smoke_drink_teadrink_celltype-proportion_PC1_5_TSSenrich_FRiP_depth_peer1_9/200kb_nominal/distribution_plot/89sample_caQTL_200kb_nominal_result.FDR0.1_0.05_0.01_0.005_0.001.caOCR_num.statistics",
       col.names=T,row.names=F,quote=F,sep="\t")
##
fdr_stats_forplot_long <- melt(fdr_stats_forplot[,c(1,3,4)], 
                 id.vars="FDR_threshold",
                 variable.name="Section",
                 value.name="n_caOCRs")
fdr_stats_forplot_long$Section=factor(fdr_stats_forplot_long$Section, levels=c("n_caOCRs_withoutcaSNPinOCR", "n_caOCRs_withcaSNPinOCR"))

#
library(ggplot2)
p=ggplot(fdr_stats_forplot_long, aes(x = FDR_threshold, y = n_caOCRs, fill = Section)) +  
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = c(
  "n_caOCRs_withcaSNPinOCR" = "#663399",
  "n_caOCRs_withoutcaSNPinOCR" = "#B19CD9"
  )) + 
  labs(title = "", x = "FDR threshold", y = "Number of caOCRs") +
  theme_minimal() +
  theme_minimal() +
  theme(  
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
   )+  
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.05)))

##
dir.create("/data1/gy/ATAC_for_review/FigureS16B/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS16B/output")
ggsave(p,filename="89sample_caQTL_200kb_nominal_result.FDR0.1_0.05_0.01_0.005_0.001.caOCR_num.barplot.pdf",
       width=10, height=8)  ##FigureS16B
q()