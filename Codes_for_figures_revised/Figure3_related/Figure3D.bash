############################
##########Figure3D##########
############################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
library(tidyr) 
library(dplyr)
##
baseline_final = read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.baseline.csv")
################################
TMM_adjust = fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.log2TMM.adjust_inferred_celltype_proportion")
TMM_adjust = TMM_adjust[,-c(2:6)]
TMM_adjust =as.data.frame(TMM_adjust)
rownames(TMM_adjust)=TMM_adjust$Geneid
TMM_adjust = TMM_adjust[,-1]
TMM_adjust_trans=as.data.frame(t(TMM_adjust))
TMM_adjust_trans$ID=rownames(TMM_adjust_trans)
#
merged_data <- baseline_final %>%   
  left_join(TMM_adjust_trans, by = "ID")

##
group2_specific_anno=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.group2_specific.UCSC_hg19_known_gene.anno_by_chipseeker.txt")
cldn_rows <- subset(group2_specific_anno, grepl("^CLDN", SYMBOL) & annotation=="Promoter" & distanceToTSS==0)
#cldn_rows
#   seqnames     start       end width strand                       V4      V5
#     <char>     <int>     <int> <int> <char>                   <char>   <num>
#1:     chr7  73245062  73245562   501      *   chr7:73245062-73245562 14.1576
#2:     chr7 100881820 100882320   501      * chr7:100881820-100882320 11.2367
#3:    chr17   7166292   7166792   501      *    chr17:7166292-7166792 20.9320
#   annotation geneChr geneStart   geneEnd geneLength geneStrand geneId
#       <char>   <int>     <int>     <int>      <int>      <int>  <int>
#1:   Promoter       7  73245193  73247015       1823          1   1364
#2:   Promoter       7 100875373 100882101       6729          2  24146
#3:   Promoter      17   7163222   7166512       3291          2   1366
#   distanceToTSS SYMBOL
#           <int> <char>
#1:             0  CLDN4
#2:             0 CLDN15
#3:             0  CLDN7
cldn_OCRs = cldn_rows$V4

# 
plot_data <- merged_data[, c("Group",cldn_OCRs)]
#
plot_data_long <- plot_data %>%  
  pivot_longer(  
    cols = -Group,  
    names_to = "OCR",  
    values_to = "TMM_adjusted"  
  )  
#
comparisons <- list(c("Group1", "Group2"))  

#
plot_data_long$OCR <- factor(plot_data_long$OCR, levels = c("chr7:73245062-73245562","chr17:7166292-7166792","chr7:100881820-100882320"))

#
p <- ggplot(plot_data_long, aes(x = Group, y = TMM_adjusted)) +  
  geom_boxplot(  
    aes(color = Group),   
    fill = "white",  
    width = 0.6,  
    outlier.shape = NA  
  ) +  
  geom_point(  
    aes(color = Group),  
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
  scale_color_manual(values = c("Group1" = "#4E79A7", "Group2" = "#59A14F")) +  
  labs(  
    x = "Group",  
    y = "ATAC residual adjusted by inferred cell-type proportion"  
  ) +  
  facet_wrap(  
    ~ OCR,   
    nrow = 1,   
    ncol = 3,  
    scales = "free_x"
  )
  
p <- p +
    scale_y_continuous(  
    breaks = seq(-1.5, 2, 0.5)  
    ) +  
    coord_cartesian(ylim = c(NA, 2)) +  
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
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),  
    axis.text.y = element_text(size = 8),  
    legend.position = "none"  
  )  
##
dir.create("/data1/gy/ATAC_for_review/Figure3D/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure3D/output")
ggsave(p,filename="95sample_TMM_log2_residual_for_adjust_cell_proportion.CLDN4_CLDN7_CLDN15_promoter_OCR.Group1vsGroup2.boxplot.pdf",width=8,height=5) ##Figure3D
q()