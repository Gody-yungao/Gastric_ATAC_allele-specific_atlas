#########################
#######FigureS19B-E#######
#########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
####result
coloc_anno_result=read.csv("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_distal_result_anno/caQTL_eQTL_coloc_200kb_1MB_PPH4_0.5.all_pair.distal.TAD_loop_ABC_anno.csv")
coloc_anno_result$pair=paste0(coloc_anno_result$Peak,"~",coloc_anno_result$Geneid)

####input
caQTL_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.txt")
eQTL_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/262sample_ciseQTL_1MB_result.cis_qtl_pairs.chr1_22.with_symbol.for_caQTL_eQTL_coloc.txt")
eQTL_coloc$gene_id=substr(eQTL_coloc$gene_id,1,15)

###
caQTL_coloc=subset(caQTL_coloc,OCR %in% coloc_anno_result$Peak)
eQTL_coloc=subset(eQTL_coloc,gene_id %in% coloc_anno_result$Geneid) 

#####################
coloc_anno_result=left_join(coloc_anno_result,caQTL_coloc,by=c("Peak"="OCR","coloc_topSNP_caqtlID"="caqtlID"))
coloc_anno_result=left_join(coloc_anno_result,eQTL_coloc,by=c("Geneid"="gene_id","coloc_topSNP_caqtlID"="caqtlID"))
dim(coloc_anno_result)
#[1] 1721   26
#
coloc_anno_result <- coloc_anno_result[complete.cases(coloc_anno_result), ]  
dim(coloc_anno_result)
#[1] 1721   26

#
library(dplyr)
coloc_anno_result <- coloc_anno_result %>% 
  mutate(
    sign_concordance = sign(beta_caqtl) == sign(beta_eqtl_aligned)
  )
coloc_anno_result=data.table(coloc_anno_result)
  
#########################scatterplot
library(ggplot2)  
library(ggpubr)  
pph_threshold=0.5
##################################1.all distal coloc
prop_true <- mean(coloc_anno_result$sign_concordance, na.rm = TRUE)
prop_true  
#[1] 0.6926206
p1 <- ggplot(coloc_anno_result, aes(x = beta_caqtl, y = beta_eqtl_aligned)) +  
    geom_point(color = "#FE9929") +    
    geom_smooth(method = 'lm', se = FALSE) +
    theme_bw() +  
    theme(  
      panel.grid = element_blank(),  
      panel.border = element_blank(),  
      axis.line = element_blank()  
    ) +  
    labs(x = "caQTL effect size of coloc top SNP", y = "eQTL effect size of coloc top SNP") +  
    stat_cor(method = "pearson", label.sep = "\n", r.digits = 3, p.digits = 3,   
             position = "identity", label.x = 1.0, label.y = 1.45) +  
    geom_vline(xintercept = 0, linetype = "solid", color = "black") +  
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +  
    coord_cartesian(xlim = c(-1.6, 1.6), ylim = c(-1.6, 1.6))+
    ggtitle("All colocalized distal caOCR-eGene pairs")  # Title for the plot  

#
library(Rmpfr)
precise_cor_p <- function(x, y, prec = 256) {
  res <- cor.test(x, y, method = "pearson")
  t_mpfr <- mpfr(abs(res$statistic), precBits = prec)
  #
  p_mpfr <- 2 * pnorm(-t_mpfr, lower.tail = TRUE)
  list(r = res$estimate, t = res$statistic, df = res$parameter,
       p_precise = p_mpfr)
}
res=precise_cor_p(coloc_anno_result$beta_caqtl, coloc_anno_result$beta_eqtl_aligned)
format(res$p_precise, format = "e", digits = 3)
#[1] "1.31e-51"

####################################2.loop
prop_true <- mean(coloc_anno_result[loop_anno=="TRUE"]$sign_concordance, na.rm = TRUE)
prop_true  
#[1] 0.8146552
p2 <- ggplot(coloc_anno_result[loop_anno=="TRUE"], aes(x = beta_caqtl, y = beta_eqtl_aligned)) +  
    geom_point(color = "#FDD0A2") +    
    geom_smooth(method = 'lm', se = FALSE) +
    theme_bw() +  
    theme(  
      panel.grid = element_blank(),  
      panel.border = element_blank(),  
      axis.line = element_blank()  
    ) +  
    labs(x = "caQTL effect size of coloc top SNP", y = "eQTL effect size of coloc top SNP") +  
    stat_cor(method = "pearson", label.sep = "\n", r.digits = 3, p.digits = 3,   
             position = "identity", label.x = 1.0, label.y = 1.45) +  
    geom_vline(xintercept = 0, linetype = "solid", color = "black") +  
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +  
    coord_cartesian(xlim = c(-1.6, 1.6), ylim = c(-1.6, 1.6)) +
    ggtitle("Colocalized pairs within chromatin loops")

#
res=precise_cor_p(coloc_anno_result[loop_anno=="TRUE"]$beta_caqtl, coloc_anno_result[loop_anno=="TRUE"]$beta_eqtl_aligned)
format(res$p_precise, format = "e", digits = 3)
#[1] "2.21e-21"

################################3.TAD
prop_true <- mean(coloc_anno_result[TAD_anno=="TRUE"]$sign_concordance, na.rm = TRUE)
prop_true  
#[1] 0.7645161
p3 <- ggplot(coloc_anno_result[TAD_anno=="TRUE"], aes(x = beta_caqtl, y = beta_eqtl_aligned)) +  
    geom_point(color = "#FDAE6B") +    
    geom_smooth(method = 'lm', se = FALSE) +
    theme_bw() +  
    theme(  
      panel.grid = element_blank(),  
      panel.border = element_blank(),  
      axis.line = element_blank()  
    ) +  
    labs(x = "caQTL effect size of coloc top SNP", y = "eQTL effect size of coloc top SNP") +  
    stat_cor(method = "pearson", label.sep = "\n", r.digits = 3, p.digits = 3,   
             position = "identity", label.x = 1.0, label.y = 1.45) +  
    geom_vline(xintercept = 0, linetype = "solid", color = "black") +  
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +  
    coord_cartesian(xlim = c(-1.6, 1.6), ylim = c(-1.6, 1.6)) +
    ggtitle("Colocalized pairs within chromatin TAD")

#
res=precise_cor_p(coloc_anno_result[TAD_anno=="TRUE"]$beta_caqtl, coloc_anno_result[TAD_anno=="TRUE"]$beta_eqtl_aligned)
format(res$p_precise, format = "e", digits = 3)
#[1] "2.06e-54"

####################################4.ABC model
prop_true <- mean(coloc_anno_result[ABC_anno=="TRUE"]$sign_concordance, na.rm = TRUE)
prop_true  
#[1] 0.8136792
p4 <- ggplot(coloc_anno_result[ABC_anno=="TRUE"], aes(x = beta_caqtl, y = beta_eqtl_aligned)) +  
    geom_point(color = "#FD8D3C") +    
    geom_smooth(method = 'lm', se = FALSE) +
    theme_bw() +  
    theme(  
      panel.grid = element_blank(),  
      panel.border = element_blank(),  
      axis.line = element_blank()  
    ) +  
    labs(x = "caQTL effect size of coloc top SNP", y = "eQTL effect size of coloc top SNP") +  
    stat_cor(method = "pearson", label.sep = "\n", r.digits = 3, p.digits = 3,   
             position = "identity", label.x = 1.0, label.y = 1.45) +  
    geom_vline(xintercept = 0, linetype = "solid", color = "black") +  
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +  
    coord_cartesian(xlim = c(-1.6, 1.6), ylim = c(-1.6, 1.6)) +
    ggtitle("Colocalized pairs with annotation of ABC model")

#
res=precise_cor_p(coloc_anno_result[ABC_anno=="TRUE"]$beta_caqtl, coloc_anno_result[ABC_anno=="TRUE"]$beta_eqtl_aligned)
format(res$p_precise, format = "e", digits = 3)
#[1] "5.45e-39"

###########combine
dir.create("/data1/gy/ATAC_for_review/FigureS19B-E/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS19B-E/output")
library(cowplot)
combined <- plot_grid(p1, p2, p3, p4,
                      ncol = 2, nrow = 2)
ggsave("caQTL_eQTL_coloc_200kb_1MB_PPH4_0.5.all_pair.distal.TAD_loop_ABC_anno.coloc_top_SNP.caQTL_eQTL_beta.corplot.pdf",
       combined,
       width = 12, height = 12)  ##FigureS19B-E
q()