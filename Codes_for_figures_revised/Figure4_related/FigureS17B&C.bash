##########################
#######FigureS17B&C#######
##########################
mkdir /data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/summary
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
##
results=read.delim("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/90sample_stratas_output_files_inOCR_combined_withFDR.txt",header=T)
results_sig=read.delim("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/90sample_stratas_output_files_inOCR_combined_withFDR.FDR0.1.txt",header=T)

#
allele_specific_reads_list <- list()

for (i in 1:nrow(results)) {
  #
  individual_num = length(unique(as.numeric(strsplit(as.character(results$IND.C0[i]), ",")[[1]])))
  ref_reads <- sum(as.numeric(strsplit(as.character(results$IND.C0.COUNT.REF[i]), ",")[[1]]))
  alt_reads <- sum(as.numeric(strsplit(as.character(results$IND.C0.COUNT.ALT[i]), ",")[[1]]))
  #
  total_as_reads <- ref_reads + alt_reads
  #
  if (length(ref_reads) != length(alt_reads)) {
    warning(paste("SNP", i, "has mismatched REF/ALT lengths"))
    next
  }
  
  allele_specific_reads_list[[i]] <- data.frame(
    SNP_ID = results$RSID[i],
    REF_reads = ref_reads,
    ALT_reads = alt_reads,
    Total_AS_reads = total_as_reads,
    Individual_num = individual_num
  )
}

#
allele_reads_df <- do.call(rbind, allele_specific_reads_list)

#
allele_reads_df$REF_reads_perInd=allele_reads_df$REF_reads/allele_reads_df$Individual_num
allele_reads_df$ALT_reads_perInd=allele_reads_df$ALT_reads/allele_reads_df$Individual_num
allele_reads_df$Total_AS_reads_perInd=allele_reads_df$Total_AS_reads/allele_reads_df$Individual_num
fwrite(allele_reads_df, "/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_2/summary/ASCA_summary.read_depth.txt",
       col.names=T,row.names=F,quote=F,sep="\t")

###
library(ggplot2)
p1 <- ggplot(allele_reads_df, aes(x = Total_AS_reads)) +  
  geom_histogram(binwidth = 200, boundary = 0, fill = "#4CAF50B2", color = "#e9ecef", alpha = 0.7) +  
  labs(  
    x = "Allele-informative read depth at tested\nSNP haplotypes (total across individuals)",  
    y = "Number of ASCA tested SNPs"  
  ) +  
  geom_vline(xintercept = mean(allele_reads_df$Total_AS_reads), linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate(
    "label", x = mean(allele_reads_df$Total_AS_reads), y = Inf, label = sprintf("Mean = %.3f", mean(allele_reads_df$Total_AS_reads)),
    vjust = 1.3, hjust = -0.05, size = 3.5, label.size = 0,
    fill = "white", color = "#2C3E50"
  ) +
  theme_minimal() +  
  theme(  
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),  
    axis.title = element_text(size = 12),  
    axis.text = element_text(size = 10),  
    panel.grid = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.ticks = element_line(color = "black")  
  )  

p2 <- ggplot(allele_reads_df, aes(x = Total_AS_reads_perInd)) +  
  geom_histogram(binwidth = 5, boundary = 0, fill = "#4CAF50B2", color = "#e9ecef", alpha = 0.7) +  
  labs(  
    x = "Allele-informative read depth at tested\nSNP haplotypes (mean per individual)",  
    y = "Number of ASCA tested SNPs"  
  ) +  
  geom_vline(xintercept = mean(allele_reads_df$Total_AS_reads_perInd), linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate(
    "label", x = mean(allele_reads_df$Total_AS_reads_perInd), y = Inf, label = sprintf("Mean = %.3f", mean(allele_reads_df$Total_AS_reads_perInd)),
    vjust = 1.3, hjust = -0.05, size = 3.5, label.size = 0,
    fill = "white", color = "#2C3E50"
  ) +
  theme_minimal() +  
  theme(  
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),  
    axis.title = element_text(size = 12),  
    axis.text = element_text(size = 10),  
    panel.grid = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.ticks = element_line(color = "black")  
  )  

#
library(gridExtra)  
combined_plot <- grid.arrange(p1, p2, ncol = 2)  

##
dir.create("/data1/gy/ATAC_for_review/FigureS17B&C/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS17B&C/output")
ggsave(combined_plot,file="ASCA_summary.read_depth_distribution.barplot.pdf", width = 9, height = 5, units = "in")  ##FigureS17B&C
q()