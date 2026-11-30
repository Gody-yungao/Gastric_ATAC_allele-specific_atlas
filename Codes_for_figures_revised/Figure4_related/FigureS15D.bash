################################
###########FigureS15D###########
################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
##
caSNP=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caSNP_top=subset(caSNP,caSNP$top_proximal_var==1)
caSNP_top=caSNP_top[,c(1,8,13)]
##
caQTL_peer0=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/10.sex_age_Hp_lesion_celltype-proportion_PC1_5/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL_peer0=caQTL_peer0[,c(1,8,13)]
colnames(caQTL_peer0)[3]="beta_peer0"
##
caQTL_peer3=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/13.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_3/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL_peer3=caQTL_peer3[,c(1,8,13)]
colnames(caQTL_peer3)[3]="beta_peer3"
##
caQTL_peer6=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/16.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_6/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL_peer6=caQTL_peer6[,c(1,8,13)]
colnames(caQTL_peer6)[3]="beta_peer6"
##
caQTL_peer12=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/22.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_12/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL_peer12=caQTL_peer12[,c(1,8,13)]
colnames(caQTL_peer12)[3]="beta_peer12"
##
caQTL_peer15=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/25.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_15/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")
caQTL_peer15=caQTL_peer15[,c(1,8,13)]
colnames(caQTL_peer15)[3]="beta_peer15"

##
library(dplyr)
caSNP_top_peer0=left_join(caSNP_top, caQTL_peer0, by=c("pheno_id","var_id"))
caSNP_top_peer3=left_join(caSNP_top, caQTL_peer3, by=c("pheno_id","var_id"))
caSNP_top_peer6=left_join(caSNP_top, caQTL_peer6, by=c("pheno_id","var_id"))
caSNP_top_peer12=left_join(caSNP_top, caQTL_peer12, by=c("pheno_id","var_id"))
caSNP_top_peer15=left_join(caSNP_top, caQTL_peer15, by=c("pheno_id","var_id"))


##
p1 <- ggplot(caSNP_top_peer0, aes(x=beta_peer0,y=beta)) +  
  geom_point(color = "#0073C2B2",alpha=0.75) +
  geom_smooth(method = 'lm', se = TRUE) +
  theme_bw() +  
  theme(  
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black")
  ) +  
  labs(x = "Effect size in caQTL analysis with 0 PEER factors", y = "Effect size of top caSNP in caQTL\nanalysis with 9 PEER factors") +  
  stat_cor(data = caSNP_top_peer0, method = "pearson", label.sep = "\n",   
           r.digits = 3, p.digits = 3, position = "identity",   
           label.x = 0.2, label.y = 1.4)
##
p2 <- ggplot(caSNP_top_peer3, aes(x=beta_peer3,y=beta)) +  
  geom_point(color = "#0073C2B2",alpha=0.75) +
  geom_smooth(method = 'lm', se = TRUE) +
  theme_bw() +  
  theme(  
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black")
  ) +  
  labs(x = "Effect size in caQTL analysis with 3 PEER factors", y = "Effect size of top caSNP in caQTL\nanalysis with 9 PEER factors") +  
  stat_cor(data = caSNP_top_peer3, method = "pearson", label.sep = "\n",   
           r.digits = 3, p.digits = 3, position = "identity",   
           label.x = 0.2, label.y = 1.4)
##
p3 <- ggplot(caSNP_top_peer6, aes(x=beta_peer6,y=beta)) +  
  geom_point(color = "#0073C2B2",alpha=0.75) + 
  geom_smooth(method = 'lm', se = TRUE) +
  theme_bw() +  
  theme(  
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black")
  ) +  
  labs(x = "Effect size in caQTL analysis with 6 PEER factors", y = "Effect size of top caSNP in caQTL\nanalysis with 9 PEER factors") +  
  stat_cor(data = caSNP_top_peer6, method = "pearson", label.sep = "\n",   
           r.digits = 3, p.digits = 3, position = "identity",   
           label.x = 0.2, label.y = 1.4)

##
p4 <- ggplot(caSNP_top_peer12, aes(x=beta_peer12,y=beta)) +  
  geom_point(color = "#0073C2B2",alpha=0.75) +
  geom_smooth(method = 'lm', se = TRUE) + 
  theme_bw() +  
  theme(  
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black")
  ) +  
  labs(x = "Effect size in caQTL analysis with 12 PEER factors", y = "Effect size of top caSNP in caQTL\nanalysis with 9 PEER factors") +  
  stat_cor(data = caSNP_top_peer12, method = "pearson", label.sep = "\n",   
           r.digits = 3, p.digits = 3, position = "identity",   
           label.x = 0.2, label.y = 1.4)

##
p5 <- ggplot(caSNP_top_peer15, aes(x=beta_peer15,y=beta)) +  
  geom_point(color = "#0073C2B2",alpha=0.75) +
  geom_smooth(method = 'lm', se = TRUE) +
  theme_bw() +  
  theme(  
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black")
  ) +  
  labs(x = "Effect size in caQTL analysis with 15 PEER factors", y = "Effect size of top caSNP in caQTL\nanalysis with 9 PEER factors") +  
  stat_cor(data = caSNP_top_peer15, method = "pearson", label.sep = "\n",   
           r.digits = 3, p.digits = 3, position = "identity",   
           label.x = 0.2, label.y = 1.4)

#
y_range <- range(
  caSNP_top_peer0$beta,
  caSNP_top_peer3$beta,
  caSNP_top_peer6$beta,
  caSNP_top_peer12$beta,
  caSNP_top_peer15$beta,
  na.rm = TRUE
)

padding <- diff(y_range) * 0.05
y_range <- y_range + c(-padding, padding)

#
p1 <- p1 + coord_cartesian(ylim = y_range, expand = FALSE)
p2 <- p2 + coord_cartesian(ylim = y_range, expand = FALSE)
p3 <- p3 + coord_cartesian(ylim = y_range, expand = FALSE)
p4 <- p4 + coord_cartesian(ylim = y_range, expand = FALSE)
p5 <- p5 + coord_cartesian(ylim = y_range, expand = FALSE)

####
library(cowplot)
p <- plot_grid(
  p1, p2, p3, p4, p5,
  nrow = 1,
  align = "h",
  axis = "tb"
)
##
dir.create("/data1/gy/ATAC_for_review/FigureS15D/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS15D/output")
ggsave(p,filename="caQTL_effect_peer0_3_6_12_15.caSNP_in_peer9_model.cor.Scatterplot.pdf", height=5, width=20)  ##FigureS15D
q()