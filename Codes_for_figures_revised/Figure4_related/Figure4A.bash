#########################
#########Figure4A########
#########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
caQTL_sig=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caQTL_sig_bed=unique(caQTL_sig[,c(2,3,4,1)])
caQTL_sig_bed$pheno_start=caQTL_sig_bed$pheno_start-1
write.table(caQTL_sig_bed,"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.bed",col.names=F,row.names=F,quote=F,sep="\t")
dim(caQTL_sig_bed)
#[1] 10504     4
caQTL_sig_inpeak=subset(caQTL_sig,caQTL_sig$pheno_var_dist==0)
caQTL_sig_inpeak_bed=unique(caQTL_sig_inpeak[,c(2,3,4,1)])
caQTL_sig_inpeak_bed$pheno_start=caQTL_sig_inpeak_bed$pheno_start-1
write.table(caQTL_sig_inpeak_bed,"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.inpeak.FDR0.1.bed",col.names=F,row.names=F,quote=F,sep="\t")
dim(caQTL_sig_inpeak_bed)
#[1] 2567    4
ASCA_sig=fread("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/90sample_stratas_output_files_inOCR_combined_withFDR.FDR0.1.txt")
ASCA_sig_bed=unique(ASCA_sig[,c(1,4,5,6)])
ASCA_sig_bed$P0=ASCA_sig_bed$P0-1
write.table(ASCA_sig_bed,"/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/90sample_stratas_output_files_inOCR_combined_withFDR.FDR0.1.bed",col.names=F,row.names=F,quote=F,sep="\t")
dim(ASCA_sig_bed)
#[1] 2805    4

########################
library(ggplot2)  
dir.create("/data1/gy/ATAC_for_review/Figure4A/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure4A/output")
########################barplot
##
data <- data.frame(  
  Peak = c("caPeak", "caPeak", "asPeak"),  
  Value = c(2567, 10504 - 2567, 2805),  
  Section = c("caPeak with caSNP in corrosponding peak", "caPeak without caSNP in corrosponding peak", "asPeak")  
)  

## 
data$Peak <- factor(data$Peak, levels = c("caPeak", "asPeak"))  
data$Section <- factor(data$Section, levels = c("caPeak without caSNP in corrosponding peak", "caPeak with caSNP in corrosponding peak", "asPeak")) 

#
p=ggplot(data, aes(x = Peak, y = Value, fill = Section)) +  
  geom_bar(stat = "identity", width = 0.6) +
  scale_fill_manual(values = c(
  "caPeak with caSNP in corrosponding peak" = "#08519C",
  "caPeak without caSNP in corrosponding peak" = "#6BAED6",
  "asPeak" = "#238B45"
  )) + 
  labs(title = "", x = "", y = "Peak") +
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
ggsave(p,file="significant_caQTL_ASCA_FDR0.1.peak_barplot.pdf",height=4,width=5.5) ##Figure4A(left)

########################vennplot
library(ggvenn)
y= list('caQTL significant peak'= unique(caQTL_sig_inpeak_bed$pheno_id),'ASCA significant peak'= unique(ASCA_sig_bed$NAME))
venn2=ggvenn(
  y, 
  show_percentage = F,
  fill_color = c("#08519C", "#238B45"),
  stroke_size = 0.5, set_name_size = 4,
  auto_scale = T
  )
ggsave(venn2,file="significant_caQTL_ASCA_FDR0.1.inpeak.peak_vennplot.pdf",height=4,width=7) ##Figure4A(right)
q()
