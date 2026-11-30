############################
##########Figure3G##########
############################
#############################################################################
#############TFs enriched in group2-specific OCR in YES 262sample############
#############################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
library(tidyr)
library(dplyr)
##
gtf_v19 <- rtracklayer::import('/data1/gy/public/gtf/gencode.v19.annotation.gtf')
head(gtf_v19)
gtf_v19_df <- as.data.frame(gtf_v19)
geneid_df <- dplyr::select(gtf_v19_df,c(gene_name,gene_id))
geneid_df<-unique(geneid_df)
geneid_df$new <- geneid_df$gene_id
new_gtf_v19<-geneid_df
new_gtf_v19$gene_id<-sapply(stringr::str_split(new_gtf_v19$gene_id, "\\."), function(v)  return(v[1]))
new_gtf_v19<-unique(new_gtf_v19)
new_gtf_v19 <- new_gtf_v19[,c(1,2)]
##
TMM_norm <- as.data.frame(fread("/data1/gy/multistage_RNAseq/yangzhou262/262sample.final.TMM"))
TMM_norm=TMM_norm[,-2]

##
condition <- sapply(strsplit(colnames(TMM_norm)[-1] , "_") , "[" , 2)
table(condition)
#condition
# AG DYS  IM  SG 
# 93  11  77  81
## 
TMM_norm_mat <- TMM_norm[,-1]
keep_idx <- !duplicated(TMM_norm$gene_name)
TMM_norm_mat <- TMM_norm_mat[keep_idx, , drop = FALSE]
rownames(TMM_norm_mat) <- TMM_norm$gene_name[keep_idx]

##########################################################################################
class_type <- c( "SG" , "AG", "IM" , "DYS")
TMM_norm_mat_trans=as.data.frame(t(TMM_norm_mat))
TMM_norm_mat_trans$ID=rownames(TMM_norm_mat_trans)
TMM_norm_mat_trans$lesion=condition
dim(TMM_norm_mat_trans)
#[1]   262 20039
TMM_norm_mat_trans=TMM_norm_mat_trans[,c(20038:20039,1:20037)]

######################################group2-specific
plot_data <- TMM_norm_mat_trans[, c("lesion",
                                    "KLF3","FOSL2","HNF4A","CDX1","TCF7L1")]    
#
plot_data_long <- plot_data %>%  
  pivot_longer(  
    cols = -lesion,  
    names_to = "TF",  
    values_to = "TMM"  
  )  
#
comparisons <- list(c("SG", "AG"),   
                   c("SG", "IM"),  
                   c("SG", "DYS"),
                   c("AG", "IM"),   
                   c("AG", "DYS"),  
                   c("IM", "DYS"))  

plot_data_long$lesion=factor(plot_data_long$lesion, level=c( "SG" , "AG", "IM" , "DYS"))
plot_data_long$TF <- factor(plot_data_long$TF, levels = c("KLF3","FOSL2","HNF4A","CDX1","TCF7L1"))

#
p <- ggplot(plot_data_long, aes(x = lesion, y = TMM)) +  
  geom_boxplot(  
    aes(color = lesion),   
    fill = "white",  
    width = 0.6,  
    outlier.shape = NA  
  ) +  
  geom_point(  
    aes(color = lesion),  
    position = position_jitterdodge(  
      jitter.width = 0.2,  
      jitter.height = 0,  
      dodge.width = 0.8  
    ),  
    size = 1.3,  
    alpha = 0.6  
  ) +  
  stat_compare_means(  
    comparisons = comparisons,  
    method = "wilcox.test",  
    label = "p.format",
    label.sep = " ",
    step.increase = 0.15,
    size = 3.5,
    vjust = 0.5
  ) +  
  scale_color_manual(values = c("#ffe4b5", "#fdae6b", "#f8766d", "#b46cff")) +  
  labs(  
    x = "Lesion",  
    y = "TF expression (TMM)"  
  ) +  
  facet_wrap(  
    ~ TF,   
    nrow = 1,   
    ncol = 5,  
    scales = "free_y" 
  )
  
p <- p +
    theme(  
    #
    panel.border = element_blank(),  
    
    #
    axis.line = element_line(color = "black", linewidth = 0.3),  
    axis.ticks = element_line(color = "black", linewidth = 0.3),  
    
    #
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.background = element_blank(),  
    strip.background = element_rect(fill = "#F0F0F0"),  
    strip.text = element_text(  
      size = 8.5,   
      face = "bold",  
      margin = margin(2,0,2,0)  
    ),  
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 8),  
    axis.text.y = element_text(size = 8),  
    legend.position = "none"  
  )  
##
dir.create("/data1/gy/ATAC_for_review/Figure3G/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure3G/output")
ggsave(p,filename="262yangzhou.Multistage_RNAseq.5Group2-specific_TFs.boxplot.pdf",width=15,height=6.2) ##Figure3G

q()