############################
##########Figure3H##########
############################
#############################################################################################
#############TFs enriched in group2-specific OCR IN 230sample scRNAseq epithelium############
#############################################################################################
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
markers=c("KLF3","FOSL2","HNF4A","CDX1","TCF7L1")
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

##
dir.create("/data1/gy/ATAC_for_review/Figure3H/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure3H/output")
ggsave(p, filename="NJMU230.epithelium.Multistage_scRNAseq.5Group2-specific_TFs.Dotplot.pdf", width=5, height=2.5) ##Figure3H
q()