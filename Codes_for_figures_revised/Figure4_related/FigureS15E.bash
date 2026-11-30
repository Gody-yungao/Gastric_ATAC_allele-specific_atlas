################################
###########FigureS15E###########
################################
mkdir /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/QQ_plot
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
caQTL=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
#
caQTL = caQTL[order(caQTL$p_nominal,decreasing = F),]
caQTL$obs=-log10(caQTL$p_nominal)
caQTL$exp=-log10(ppoints(length(caQTL$p_nominal)))
caQTL=caQTL[,c('obs','exp')]
dim(caQTL)
#[1] 79458647        2

##############QQplot
library(ggplot2)
p <- ggplot(caQTL, aes(x = exp, y = obs)) +  
   geom_point(size = 3, color = "#0073C2B2") +  
  geom_abline() +  
  scale_x_continuous(expand = c(0.01, 0.01)) +  
  labs(x = expression(paste("Expected -log"[10], "(", italic('P'), ")")),  
       y = expression(paste("Observed -log"[10], "(", italic('P'), ")"))) +  
  theme_bw() +  
  theme(panel.grid = element_blank(),  
        panel.border = element_blank(),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12, color = 'black', face = 'plain'),  
        axis.title = element_text(size = 12, color = 'black', face = 'plain'),  
        legend.text = element_text(size = 12),
        legend.title = element_blank(),
        legend.position = "none") 

##
dir.create("/data1/gy/ATAC_for_review/FigureS15E/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS15E/output")
ggsave(p,file="90sample_caQTL_200kb_nominal_result.QQplot.tiff", dpi=600) ##FigureS15E
q()