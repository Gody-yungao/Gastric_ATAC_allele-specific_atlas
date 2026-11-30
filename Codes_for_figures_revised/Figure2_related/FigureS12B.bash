##########################
########FigureS12B########
##########################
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
load('/data1/GC/scRNAseq/normal_203/MIXALL_final.Rdata')
##
MIXALL_final$celltype <- factor(MIXALL_final$celltype, levels=c('Epithelium','Tcell','Bcell','myeloid','Mast','Fibroblasts','Endotheliocyte'), ordered=TRUE)
Idents(MIXALL_final) <- MIXALL_final@meta.data$celltype  
##
markers <- c("FOXA1","GATA4","IRF4","IRF8","SPI1")

#
Idents(MIXALL_final) <- MIXALL_final@meta.data$celltype  
#
custom_order <- c("Epithelium", "Tcell", "Bcell", "myeloid", "Mast", "Fibroblasts", "Endotheliocyte")  
#
Idents(MIXALL_final) <- factor(Idents(MIXALL_final), levels = rev(custom_order))  
##
p=DotPlot(object = MIXALL_final, features=markers, scale = T)&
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
        #
        legend.key.width = unit(0.3, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.title = element_text(color = 'black', face = "bold", size=9))&
  scale_color_gradientn(colours = colorRampPalette(c("navy","white","firebrick3"))(100))&
  labs(tag = "")&
  theme(plot.tag.position = c(0.3, 1.05),
        plot.tag = element_text(size = 12,face = "bold"))&
  guides(size=guide_legend(title="Proportion of\nexpressing cells"),
         colour=guide_colorbar(title="Average\nexpression"))
##
dir.create("/data1/gy/ATAC_for_review/FigureS12B/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS12B/output")
ggsave(p,filename="cluster1_specific.cluster3_specific.OCR.enriched_TF.203sample_across_cells.major_type.dotplot.pdf",width=6.5,height=6) ##FigureS12B
q()


