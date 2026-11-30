################################
###########FigureS16C###########
################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
##
caSNP=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caSNP_top=subset(caSNP,caSNP$top_proximal_var==1)
caSNP_top=caSNP_top[,c(1,8,13)]
caQTL_add=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result_add/TMM_exp/19.sex_age_Hp_lesion_smoke_drink_teadrink_celltype-proportion_PC1_5_TSSenrich_FRiP_depth_peer1_9/200kb_nominal/89sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL_add=caQTL_add[,c(1,8,13)]
colnames(caQTL_add)[3]="beta_add"
##
library(dplyr)
caSNP_top=left_join(caSNP_top, caQTL_add, by=c("pheno_id","var_id"))

#
p <- ggplot(caSNP_top, aes(x=beta,y=beta_add)) +  
  geom_point(color = "#0073C2B2",alpha=0.75) +
  geom_smooth(method = 'lm', se = TRUE) +
  theme_bw() +  
  theme(  
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black")
  ) +  
  labs(x = "Effect size of top caSNP in main caQTL analysis", y = "Effect size in caQTL analysis with additional covariates") +  
  stat_cor(data = caSNP_top, method = "pearson", label.sep = "\n",   
           r.digits = 3, p.digits = 3, position = "identity",   
           label.x = 0.2, label.y = 1.4)
##
dir.create("/data1/gy/ATAC_for_review/FigureS16C/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS16C/output")
ggsave(p,file="caQTL_beta.vs.beta_add.top_caSNP_in_main_analysis.corplot.pdf", height=5, width=5) ##FigureS16C
q()