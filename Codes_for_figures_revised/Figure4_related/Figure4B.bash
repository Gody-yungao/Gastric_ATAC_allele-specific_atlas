#########################
#########Figure4B########
#########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
##
ASCA_sig=fread("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/90sample_stratas_output_files_inOCR_combined_withFDR.FDR0.1.txt")
ASCA_sig=ASCA_sig[,c(1,3,4,5,6,12,13)]
caQTL=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL_inpeak=subset(caQTL,caQTL$pheno_var_dist==0)
caQTL_inpeak=caQTL_inpeak[,c(1,7,8,9,12,13)]
caQTL_sig=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caQTL_sig_inpeak=subset(caQTL_sig,caQTL_sig$pheno_var_dist==0)
caQTL_sig_inpeak=caQTL_sig_inpeak[,c(1,7,8,9,12,13)]

##############################################
m1=merge(caQTL_inpeak,ASCA_sig,by.x="var_id",by.y="RSID")
dim(m1)
#[1] 5402   12

#
res <- cor.test(m1$C0.AF, m1$beta, method = "pearson")

#
p <- ggplot(m1, aes(x=C0.AF,y=beta)) +  
  geom_point(color = "#238444",alpha=0.75) +
  geom_smooth(method = 'lm', se = TRUE) +
  theme_bw() +  
  theme(  
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black")
  ) +  
  labs(x = "asSNP allele fraction (mu)", y = "caQTL effect size (beta)") +  
  stat_cor(data = m1, method = "pearson", label.sep = "\n",   
           r.digits = 3, p.digits = 3, position = "identity",   
           label.x = 0.2, label.y = 1.4)
##
dir.create("/data1/gy/ATAC_for_review/Figure4B/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure4B/output")
ggsave(p,file="asSNP_af.vs.caQTL_beta.corplot.pdf", height=5, width=5) ##Figure4B
q()