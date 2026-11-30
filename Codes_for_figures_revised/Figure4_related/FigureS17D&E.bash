##########################
#######FigureS17D&E#######
##########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
##
results=read.delim("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/90sample_stratas_output_files_inOCR_combined_withFDR.txt",header=T)
results_sig=read.delim("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/90sample_stratas_output_files_inOCR_combined_withFDR.FDR0.1.txt",header=T)
results_nosig=subset(results,C0.BBINOM.FDR>=0.1)

###
library(ggplot2)
p1 <- ggplot(results_sig, aes(x = C0.AF)) +  
  geom_histogram(binwidth = 0.025, boundary = 0, fill = "#238444", color = "#e9ecef", alpha = 0.75) +  
  labs(  
    x = "Allele fraction",  
    y = "Number of asSNPs"  
  ) +  
  theme_minimal() +  
  theme(  
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),  
    axis.title = element_text(size = 12),  
    axis.text = element_text(size = 10),  
    panel.grid = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.ticks = element_line(color = "black")  
  ) +  
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.1))  

p2 <- ggplot(results_nosig, aes(x = C0.AF)) +  
  geom_histogram(binwidth = 0.025, boundary = 0, fill = "#7A7A7A", color = "#e9ecef", alpha = 0.75) +  
  labs(  
    x = "Allele fraction",  
    y = "Number of non-asSNPs"  
  ) +  
  theme_minimal() +  
  theme(  
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),  
    axis.title = element_text(size = 12),  
    axis.text = element_text(size = 10),  
    panel.grid = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.ticks = element_line(color = "black")  
  ) +  
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.1))  

#
library(gridExtra)  
combined_plot <- grid.arrange(p1, p2, ncol = 2)  

##
dir.create("/data1/gy/ATAC_for_review/FigureS17D&E/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS17D&E/output")
ggsave(combined_plot,file="ASCA_summary.AF_distribution.barplot.pdf", width = 9, height = 5, units = "in")   ##FigureS17D&E
q()