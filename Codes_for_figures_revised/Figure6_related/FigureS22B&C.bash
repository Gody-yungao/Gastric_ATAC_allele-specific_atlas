#############################
########FigureS22B&C#########
#############################
#############################################################
####1.epithelium scRNA-seq multi-lesion stage(cell-level)####
#############################################################
conda activate scATACseq_Signac1.9.0_final
R
###########
library(tidyverse)
library(Seurat)
library(RColorBrewer) 
library(patchwork)
library(ggplot2)
library(dplyr)
library(data.table)
##
epi_2study=readRDS('/data1/gy/multistage_RNAseq/2study_scRNA/epi_2study.rds')
##
Idents(epi_2study) <- epi_2study@meta.data$lesion

#
custom_order <- c('NAG','CAG','IM','GC')
Idents(epi_2study) <- factor(Idents(epi_2study), levels = custom_order)  

##
markers=c("NFXL1","NIPAL1","PTGER4","TTC33","UNC5CL",
          "APOBEC2","ABO","ZNF37A","ASPA","MAPK7")
p=DotPlot(object = epi_2study, features=rev(markers), scale = T)&
  theme_bw()& 
  geom_point(shape=21, aes(size=pct.exp),stroke=1)&
  theme(axis.title = element_blank(),
        axis.text.x = element_text(color = 'black',angle = 90, hjust = 1, vjust = 0.5, face = "bold"),
        axis.text.y = element_text(color = 'black', face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin=unit(c(1, 1, 1, 1),'cm'),
        panel.border = element_rect(color="black",size = 1.2, linetype="solid"),
        legend.frame = element_rect(colour = "black"),
        legend.key.width = unit(0.3, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.title = element_text(color = 'black', face = "bold", size=9))& 
  scale_color_gradientn(colours = colorRampPalette(c("navy","white","firebrick3"))(100))&
  labs(tag = "")&
  theme(plot.tag.position = c(0.3, 1.05),
        plot.tag = element_text(size = 12,face = "bold"))&
  guides(size=guide_legend(title="Proportion of\nexpressing cells"),
         colour=guide_colorbar(title="Average\nexpression")) &
  coord_flip()
##
dir.create("/data1/gy/ATAC_for_review/FigureS22B&C/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS22B&C/output")
ggsave(p,filename="NJMU230.epithelium.Multistage_scRNAseq.10_coloc_genes.Dotplot.pdf", width=5, height=6) ##FigureS22B
q()

###############################################################
####2.epithelium scRNA-seq multi-lesion stage(sample-level)####
###############################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
library(tidyr)
library(dplyr)
##
##
count_norm=as.data.frame(fread("/data1/gy/multistage_RNAseq/2study_scRNA/NJMU_230sample.MeanExpression_persample.txt"))

##
condition <- factor(
  sapply(strsplit(colnames(count_norm)[-1], "_"),
         function(x) x[length(x)]))
table(condition)
#condition
#CAG  GC  IM NAG 
# 28  10  10 182
## 
count_norm_mat <- count_norm[,-1]
keep_idx <- !duplicated(count_norm$gene)
count_norm_mat <- count_norm_mat[keep_idx, , drop = FALSE]
rownames(count_norm_mat) <- count_norm$gene[keep_idx]

##########################################################################################
class_type <- c( "NAG" , "CAG", "IM" , "GC")
count_norm_mat_trans=as.data.frame(t(count_norm_mat))
count_norm_mat_trans$ID=rownames(count_norm_mat_trans)
count_norm_mat_trans$lesion=condition
dim(count_norm_mat_trans)
#[1]   230 54874
count_norm_mat_trans=count_norm_mat_trans[,c(54873:54874,1:54872)]

######################################
plot_data <- count_norm_mat_trans[, c("lesion",
                                    "NFXL1","NIPAL1","PTGER4","TTC33","UNC5CL",
                                    "APOBEC2","ABO","ZNF37A","ASPA","MAPK7")]    
#
plot_data_long <- plot_data %>%  
  pivot_longer(  
    cols = -lesion,  
    names_to = "Gene",  
    values_to = "count"  
  )  
#
comparisons <- list(c("NAG", "CAG"),   
                    c("NAG", "IM"),  
                    c("NAG", "GC"),   
                    c("CAG", "IM"),  
                    c("CAG", "GC"),  
                    c("IM", "GC"))  

plot_data_long$lesion=factor(plot_data_long$lesion, level=c( "NAG" , "CAG", "IM" , "GC"))
plot_data_long$Gene <- factor(plot_data_long$Gene, levels = c("NFXL1","NIPAL1","PTGER4","TTC33","UNC5CL",
                                                              "APOBEC2","ABO","ZNF37A","ASPA","MAPK7"))
plot_data_long$count=as.numeric(plot_data_long$count)

#
p <- ggplot(plot_data_long, aes(x = lesion, y = count)) +  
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
  scale_color_manual(values = c("#ffe4b5", "#fdae6b", "#f8766d", "#C62828")) +  
  labs(  
    x = "Lesion",  
    y = "Gene expression per sample"  
  ) +  
  facet_wrap(  
    ~ Gene,   
    nrow = 2,   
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
setwd("/data1/gy/ATAC_for_review/FigureS22B&C/output")
ggsave(p,filename="NJMU230.epithelium.Multistage_scRNAseq.10_coloc_genes.samplelevel.boxplot.pdf", width=12,height=8) ##FigureS22C
q()