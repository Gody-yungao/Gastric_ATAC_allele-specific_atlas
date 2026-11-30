############################
#########FigureS14H#########
############################
mamba activate R_base2 
R
library(data.table)
library(dplyr)
library(GenomicRanges)  
library(ggplot2)  
library(scales)
library(ggpattern)  
OCR_annotated=fread("/data1/gy/ATACseq_RWAS/ATACseq/OCR_celltype_anno/macs2_type_peak_anno/95sample_IterativeOverlapPeakSet.type_anno.final.txt")
##
group1_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.txt")
group2_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.txt")
OCR_annotated_group1_specific=subset(OCR_annotated, OCR %in% group1_specific$peakID)
OCR_annotated_group2_specific=subset(OCR_annotated, OCR %in% group2_specific$peakID)
OCR_annotated_group1_nonspecific=subset(OCR_annotated, !(OCR %in% group1_specific$peakID))
OCR_annotated_group2_nonspecific=subset(OCR_annotated, !(OCR %in% group2_specific$peakID))
##
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_specific_OCR_celltype_anno")
fwrite(OCR_annotated_group1_specific,
       "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_specific_OCR_celltype_anno/95sample_IterativeOverlapPeakSet.group1_specific.type_anno.final.txt",
       col.names=T,row.names=F,quote=F,sep="\t")
fwrite(OCR_annotated_group2_specific,
       "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_specific_OCR_celltype_anno/95sample_IterativeOverlapPeakSet.group2_specific.type_anno.final.txt",
       col.names=T,row.names=F,quote=F,sep="\t")

#
cell_order <- c('Epithelium','Tcell','Bcell','Myelocyte','Mast','Fibroblasts','ECs')  

##########################
####i.group1_specific#####
##########################
cell_counts_group1_specific <- OCR_annotated_group1_specific[
  !is.na(type),
  .(
    #
    cell_type = factor(unlist(strsplit(gsub(" ", "", type), ",")), levels = cell_order),
    
    #
    is_independent = type_specific != "FALSE"
  ),
  by = .(OCR)
][,
  .(
    count = .N,
    independent_count = sum(is_independent)
  ),
  by = cell_type
][,
  percent := count / nrow(OCR_annotated_group1_specific)
][order(match(cell_type, cell_order))]

#
cell_counts_group1_specific[, independent_percent := independent_count / nrow(OCR_annotated_group1_specific)]

#
max_count <- max(cell_counts_group1_specific$count)  
max_percent <- max(cell_counts_group1_specific$percent)  
y2_ratio_group1_specific <- max_count / max_percent  # 动态比例系数  

#
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")

##
p1 <- ggplot(na.omit(cell_counts_group1_specific), aes(x = cell_type)) +  
  geom_col(  
    aes(y = count, fill = cell_type),  
    width = 0.7,  
    alpha = 0.8,  
    show.legend = FALSE  
  ) +  
  geom_text(  
    aes(
      y = count,  
      label = sprintf("%d\n(%.1f%%)", count, percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_text(  
    aes(
      y = independent_count,  
      label = sprintf("%d\n(%.1f%%)", independent_count, independent_percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_line(
    aes(
      y = independent_percent * y2_ratio_group1_specific,
      group = 1,
      color = "Celltype-specific OCR"
    ),
    linewidth = 0.8,
    show.legend = TRUE
  ) +
  geom_point(
    aes(
      y = independent_percent * y2_ratio_group1_specific,
      color = "Celltype-specific OCR"
    ),
    size = 2,
    shape = 19,
    show.legend = TRUE
  ) +
  scale_y_continuous(
    name = "Number of Group1-specific ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
    expand = expansion(mult = c(0, 0.15)),  
    sec.axis = sec_axis(
      ~ ./y2_ratio_group1_specific,  
      name = "Percentage of ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
      labels = scales::label_percent(accuracy = 1),
      breaks = scales::pretty_breaks(n = 5)
    )
  ) +
  scale_fill_manual(
    values = cols, 
    guide = "none"
  ) +
  scale_color_manual(
    name = NULL,  
    values = "#EF6548",
    labels = "Celltype-specific OCR"
  ) +
  labs(x = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    plot.margin = margin(10, 15, 10, 15),
    legend.position = c(1, 1),
    legend.justification = c(1, 1)
  )

###########################
####ii.group2_specific#####
###########################
cell_counts_group2_specific <- OCR_annotated_group2_specific[
  !is.na(type),
  .(
    #
    cell_type = factor(unlist(strsplit(gsub(" ", "", type), ",")), levels = cell_order),
    
    #
    is_independent = type_specific != "FALSE"
  ),
  by = .(OCR)
][,
  .(
    count = .N,
    independent_count = sum(is_independent)
  ),
  by = cell_type
][,
  percent := count / nrow(OCR_annotated_group2_specific)
][order(match(cell_type, cell_order))]

#
cell_counts_group2_specific[, independent_percent := independent_count / nrow(OCR_annotated_group2_specific)]

#
max_count <- max(cell_counts_group2_specific$count)
max_percent <- max(cell_counts_group2_specific$percent)
y2_ratio_group2_specific <- max_count / max_percent

#
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")

#
p2 <- ggplot(na.omit(cell_counts_group2_specific), aes(x = cell_type)) +  
  geom_col(  
    aes(y = count, fill = cell_type),  
    width = 0.7,  
    alpha = 0.8,  
    show.legend = FALSE  
  ) +  
  geom_text(  
    aes(
      y = count,  
      label = sprintf("%d\n(%.1f%%)", count, percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_text(  
    aes(
      y = independent_count,  
      label = sprintf("%d\n(%.1f%%)", independent_count, independent_percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_line(
    aes(
      y = independent_percent * y2_ratio_group2_specific,
      group = 1,
      color = "Celltype-specific OCR"
    ),
    linewidth = 0.8,
    show.legend = TRUE
  ) +
  geom_point(
    aes(
      y = independent_percent * y2_ratio_group2_specific,
      color = "Celltype-specific OCR"
    ),
    size = 2,
    shape = 19,
    show.legend = TRUE
  ) +
  scale_y_continuous(
    name = "Number of Group2-specific ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
    expand = expansion(mult = c(0, 0.15)),  
    sec.axis = sec_axis(
      ~ ./y2_ratio_group2_specific,  
      name = "Percentage of ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
      labels = scales::label_percent(accuracy = 1),
      breaks = scales::pretty_breaks(n = 5)
    )
  ) +
  scale_fill_manual(
    values = cols, 
    guide = "none"
  ) +
  scale_color_manual(
    name = NULL,  
    values = "#EF6548",
    labels = "Celltype-specific OCR"
  ) +
  labs(x = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    plot.margin = margin(10, 15, 10, 15),
    legend.position = c(1, 1),
    legend.justification = c(1, 1)
  )

#######################
library(patchwork)
combined_all <- (p1 | p2) +
  plot_layout(widths = c(1, 1))
##
dir.create("/data1/gy/ATAC_for_review/FigureS14H/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS14H/output")
ggsave(combined_all,
       filename="95sample_IterativeOverlapPeakSet.group1_specific.group2_specific.type_anno.pertype.barplot.pdf",
       width=12,height=5)  #FigureS14H
q()