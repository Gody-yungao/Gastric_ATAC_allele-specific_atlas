###########################
########FigureS22A#########
###########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
library(tidyr)
library(dplyr)
##
exp=fread("/data1/gy/ST/GSE270678_GC/GSE270678_GC.st_merged.mean_per_tissue.exp.txt")
exp <- exp %>%
  separate(ID, into = c("sample", "region"), sep = "\\.", remove = FALSE)
#
plot_data <- exp[, c("region",
                     "NFXL1","NIPAL1","PTGER4","TTC33","UNC5CL",
                     "APOBEC2","ABO","ZNF37A","ASPA","MAPK7")]    

#
plot_data_long <- plot_data %>%  
  pivot_longer(  
    cols = -region,  
    names_to = "Gene",  
    values_to = "expression"  
  )  
#
comparisons <- list(c("NCR", "ICR"),   
                   c("NCR", "SMSR"),
                   c("NCR", "LAR"),
                   c("ICR", "SMSR"),   
                   c("ICR", "LAR"),  
                   c("SMSR", "LAR"))  

plot_data_long$region=factor(plot_data_long$region, level=c("NCR","ICR","SMSR","LAR"))
plot_data_long$Gene <- factor(plot_data_long$Gene, levels = c("NFXL1","NIPAL1","PTGER4","TTC33","UNC5CL",
                                                          "APOBEC2","ABO","ZNF37A","ASPA","MAPK7"))

#
cols = c(
  LAR  = "#00BCD4FF",
  SMSR = "#F9A68AFF",
  ICR  = "#5B7FA6FF",
  NCR  = "#A5D6A7FF"
)
##
p <- ggplot(plot_data_long, aes(x = region, y = expression)) +  
  geom_boxplot(  
    aes(color = region),   
    fill = "white",  
    width = 0.6,  
    outlier.shape = NA  
  ) +  
  geom_point(  
    aes(color = region),  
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
  scale_color_manual(values = cols) +  
  labs(  
    x = "Region",  
    y = "Gene expression"  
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
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),  
    axis.text.y = element_text(size = 8),  
    legend.position = "none"  
  )  
#
dir.create("/data1/gy/ATAC_for_review/FigureS22A/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS22A/output")
ggsave(p,filename="33sample_ST.exp.4region.10_coloc_genes.boxplot.pdf",width=12,height=8) ##FigureS22A
q()
