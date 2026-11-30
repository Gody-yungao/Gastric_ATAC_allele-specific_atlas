#################################
###########FigureS15H&I###########
#################################
##########################################################################################################################
###########Plot the distribution of distances to caOCR center for the top caSNPs from the 9peer model results###########
##########################################################################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
caQTL_0.1=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caQTL_0.1_top=subset(caQTL_0.1,caQTL_0.1$top_proximal_var==1)
dim(caQTL_0.1_top)
#[1] 10504    15

######
caQTL_0.1_top$dist_from_center_kb=(caQTL_0.1_top$var_start-(caQTL_0.1_top$pheno_start+caQTL_0.1_top$pheno_end)/2)/1000
######
nrow(subset(caQTL_0.1_top,abs(dist_from_center_kb)<=40))
#[1] 5128

#
dir.create("/data1/gy/ATAC_for_review/FigureS15H&I/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS15H&I/output")
#
p1 <- ggplot(caQTL_0.1_top, aes(x = dist_from_center_kb)) +  
  geom_histogram(binwidth = 20, boundary = -200, fill = "#0073C2B2", color = "#e9ecef", alpha = 0.7) + 
  labs(x = "Distance from OCRs center (kb)",
       y = "Top caQTL number") +  
  theme_minimal() +  
  theme(  
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),  
    axis.title = element_text(size = 12),  
    axis.text = element_text(size = 10),  
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )+ 
  scale_x_continuous(limits = c(-200, 200), breaks = seq(-200, 200, by = 40))
ggsave(p1,file="caQTL_top_SNP_num.dist_from_OCR_center.Histogram.pdf") ##FigureS15H

#
p2 <- ggplot(caQTL_0.1_top, aes(x = dist_from_center_kb, y = -log10(p_nominal))) +  
  geom_point(color = "#0073C2B2") +
  labs(x = "Distance from OCRs center (kb)",  
       y = expression(-log[10](P~value))) +  
  theme_minimal() +  
  theme(  
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),  
    axis.title = element_text(size = 12),  
    axis.text = element_text(size = 10),  
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +  
  scale_x_continuous(limits = c(-200, 200), breaks = seq(-200, 200, by = 40))
ggsave(p2,file="caQTL_top_SNP_Pvalve.dist_from_OCR_center.Scatterplot.pdf") ##FigureS15I
q()