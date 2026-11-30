########################
#######FigureS17A#######
########################
mkdir /data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/summary
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
cov_thresholds <- 2:30
test_SNP_nums <- numeric()
test_OCR_nums <- numeric()
asSNP_nums <- numeric()
asOCR_nums <- numeric()
for (cov in cov_thresholds) {
  results=fread(paste0("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_",cov,"/90sample_stratas_output_files_inOCR_combined_withFDR.txt"))
  test_SNP_num=length(unique(results$RSID))
  test_OCR_num=length(unique(results$NAME))
  
  test_SNP_nums <- c(test_SNP_nums, test_SNP_num)
  test_OCR_nums <- c(test_OCR_nums, test_OCR_num)
  ##
  results_sig=fread(paste0("/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/min_total_cov_",cov,"/90sample_stratas_output_files_inOCR_combined_withFDR.FDR0.1.txt"))
  asSNP_num=length(unique(results_sig$RSID))
  asOCR_num=length(unique(results_sig$NAME))
  
  asSNP_nums <- c(asSNP_nums, asSNP_num)
  asOCR_nums <- c(asOCR_nums, asOCR_num)
}
#
summary_df <- data.frame(
  cov_threshold = cov_thresholds,
  test_SNP_num = test_SNP_nums,
  test_OCR_num = test_OCR_nums,
  asSNP_num = asSNP_nums,
  asOCR_num = asOCR_nums)
fwrite(summary_df, "/data1/gy/ATACseq_RWAS/ASCA_CHN100K/ASCA_result/region_250bp/summary/ASCA_summary.across_total_cov_thresholds_2_30.txt",
       col.names=T,row.names=F,quote=F,sep="\t")

# plot
library(ggplot2)  
p <- ggplot(summary_df, aes(x = cov_threshold, y = asOCR_num)) +
  geom_point(color = "#4CAF50B2", size = 3) +
  labs(
    x = "Total coverage threshold",
    y = "Number of asOCRs"
  ) +
  scale_x_continuous(breaks = seq(2, 30, by = 2)) +
  theme_minimal() +
  theme(  
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),  
    axis.title = element_text(size = 12),  
    axis.text = element_text(size = 10),  
    strip.text = element_text(size = 12, face = "bold"),  
    #
    panel.grid = element_blank(),  
    #
    axis.line = element_line(color = "black"),  
    axis.ticks = element_line(color = "black")  
  )
##
dir.create("/data1/gy/ATAC_for_review/FigureS17A/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS17A/output")
ggsave(p,file="ASCA_summary.across_total_cov_thresholds_2_30.Scatterplot.pdf", width = 5, height = 5, units = "in") ##FigureS17A
q()