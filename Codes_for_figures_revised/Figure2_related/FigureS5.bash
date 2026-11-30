####################################
##############FigureS5##############
####################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(reshape2)

###order by epithelial prop
proportions=fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")
proportions <- proportions[order(proportions[,"Epithelium"], decreasing = TRUE), ]
proportions=melt(proportions,id='sample')
proportions$sample <- factor(proportions$sample, levels=unique(proportions$sample))
proportions$variable <- factor(proportions$variable, levels=c("Epithelium","Tcell","Bcell","Myelocyte","Mast","Fibroblasts","ECs"))
use_colors=c(Epithelium = "#3182BDFF","Tcell" = "#FDAE6BFF","Bcell" = "#31A354FF",Myelocyte = "#756BB1FF",
  Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")
##
dir.create("/data1/gy/ATAC_for_review/FigureS5/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS5/output")
p <- ggplot(proportions, aes(sample, value, fill = variable)) +
     geom_bar(stat = "identity", width = 1, color = "#5B5B5B", lwd = 0.1, alpha=0.8) +
     labs(x = 'Individual (n=95)', y = 'Inferred celltype proportions') +
     guides(fill = guide_legend(title = "")) +
     scale_fill_manual(values = use_colors) +
     scale_y_continuous(breaks = seq(0, 1, by = 0.25),
                        #limits = c(0, 1),
                        expand = c(0, 0)) +
     #coord_flip() +
     theme(panel.grid = element_blank(), 
           panel.background = element_rect(color = 'black', fill = 'transparent')) +
     theme(axis.title = element_text(size = 16),
           axis.text.y = element_text(size = 12),
           axis.ticks.y = element_line(),
           axis.text.x = element_blank(), 
           axis.ticks.x = element_blank(),
           legend.text = element_text(size = 8),
           legend.title = element_text(size = 14),
           legend.position = 'right')
ggsave('95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.ordered_by_Epithelium_proportion.barplot.pdf',
       p, width = 10, height = 4.5) ##FigureS5
q()