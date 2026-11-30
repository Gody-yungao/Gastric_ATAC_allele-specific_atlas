################################
###########FigureS15G###########
################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
caQTL_FDR0.1=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caQTL_permutation_FDR0.05=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_permutation/90sample_caQTL_200kb_nominal_result.permutation-based_FDR0.05.txt")
#######
library(ggvenn)
x= list('caOCR'= unique(caQTL_FDR0.1$pheno_id),'permutaion-based FDR<0.05'= unique(caQTL_permutation_FDR0.05$pheno_id))
venn1=ggvenn(
  x, 
  show_percentage = T,
  fill_color = c("#0073C2B2", "#DC0000B2"),
  stroke_size = 0.5, set_name_size = 4,
  auto_scale = F
  )
  
##
dir.create("/data1/gy/ATAC_for_review/FigureS15G/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS15G/output")
ggsave(venn1,file="caOCR.permutation-based_FDR0.05.peak_vennplot.pdf",height=4,width=5)  ##FigureS15G
q()