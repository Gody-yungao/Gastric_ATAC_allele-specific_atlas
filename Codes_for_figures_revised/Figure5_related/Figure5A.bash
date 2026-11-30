################################
############Figure5A############
################################
############################################
#######1.caSNP&non-caSNP eQTL signal#######
############################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
library(qqman)
################
caQTL=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL=caQTL[,c("pheno_id","var_id","FDR")]
caqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.txt")
eqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/262sample_ciseQTL_1MB_result.cis_qtl_pairs.chr1_22.with_symbol.for_caQTL_eQTL_coloc.txt")
####
filtered_caqtl <- caqtl %>%
  group_by(caqtlID) %>%
  filter(p_caqtl == min(p_caqtl, na.rm = TRUE)) %>% 
  ungroup()
filtered_caqtl=as.data.table(filtered_caqtl)
dim(filtered_caqtl)
#[1] 3937142       6
filtered_caqtl=left_join(filtered_caqtl,caQTL,by=c("caqtlID"="var_id","OCR"="pheno_id"))
filtered_caqtl=filtered_caqtl[,c("caqtlID","FDR")]
caSNP=subset(filtered_caqtl,FDR<0.1)
dim(caSNP)
#[1] 220660      2
noncaSNP=subset(filtered_caqtl,FDR>=0.1)
dim(noncaSNP)
#[1] 3716482       2
#
filtered_eqtl <- eqtl %>%
  group_by(caqtlID) %>%
  filter(p_eqtl == min(p_eqtl, na.rm = TRUE)) %>%
  ungroup()
filtered_eqtl=as.data.table(filtered_eqtl)
dim(filtered_eqtl)
#[1] 4589496       7
filtered_eqtl=filtered_eqtl[,c("caqtlID","p_eqtl")]

#############################caSNP observed eQTL P-value
caSNP=inner_join(caSNP,filtered_eqtl,by="caqtlID")
dim(caSNP)
#[1] 220660      3
noncaSNP=inner_join(noncaSNP,filtered_eqtl,by="caqtlID")
dim(noncaSNP)
#[1] 3716482       3

############################expected P-value
###caSNP
caSNP = caSNP[order(caSNP$p_eqtl,decreasing = F),]
caSNP$obs=-log10(caSNP$p_eqtl)
caSNP$exp=-log10(ppoints(length(caSNP$p_eqtl)))
caSNP=caSNP[,c('obs','exp')]
caSNP$group="caSNP"
###noncaSNP
set.seed(123)
sampled_noncaSNP <- noncaSNP %>%
  sample_n(size = nrow(caSNP))
#
sampled_noncaSNP = sampled_noncaSNP[order(sampled_noncaSNP$p_eqtl,decreasing = F),]
sampled_noncaSNP$obs=-log10(sampled_noncaSNP$p_eqtl)
sampled_noncaSNP$exp=-log10(ppoints(length(sampled_noncaSNP$p_eqtl)))
sampled_noncaSNP=sampled_noncaSNP[,c('obs','exp')]
sampled_noncaSNP$group="sampled_noncaSNP"

######
data=rbind(caSNP,sampled_noncaSNP)
data$group=factor(data$group,level=c("caSNP","sampled_noncaSNP"))

######################
#######2.QQplot#######
######################
dir.create("/data1/gy/ATAC_for_review/Figure5A/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure5A/output")
library(ggplot2)
# 
p <- ggplot(data, aes(x = exp, y = obs)) +  
  geom_point(aes(color = group), alpha = 0.8, size = 3, shape = 16) + 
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
        legend.position = "none") + 
        scale_color_manual(values = c("caSNP" = "#EF3B2C", "sampled_noncaSNP" = "black"))  
ggsave(p,file="caQTL.eQTL_signal.QQplot.tiff", dpi = 600)  ##Figure5A

##KS test
ks.test(caSNP$obs, sampled_noncaSNP$obs)
#p-value < 2.2e-16
q()
