##########################
#######FigureS15A&B#######
##########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(ggplot2)
library(dplyr)
library(scales)
library(grid)
#####################
dir.create("/data1/gy/ATAC_for_review/FigureS15A&B/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS15A&B/output")
#####################
paired_results=fread("/data1/gy/ATACseq_RWAS/genotype/90sample_ASAonchip_vs_bam_checkgt/cor_output/90sample.correlation_ASA_ATAC_PAIRED.txt")
mean=mean(paired_results$correlation_r)
x_min=min(paired_results$correlation_r)
x_max=max(paired_results$correlation_r)
##
p1 <- ggplot(paired_results, aes(x = correlation_r)) +
  geom_histogram(
    binwidth = 0.005, boundary = 0.93, fill = "#9F539E", color = "#e9ecef", alpha = 0.7
  ) +
  geom_vline(xintercept = mean, linetype = "dashed", color = "#2C3E50", linewidth = 0.8) +
  annotate(
    "label", x = mean, y = Inf, label = sprintf("Mean = %.3f", mean),
    vjust = 1.3, hjust = -0.05, size = 3.5,
    fill = "white", color = "#2C3E50"
  ) +
  labs(
    x = "Expected genotype correlation coefficient\n(Array-derived vs. ATAC-seq-derived)",
    y = "Number of individuals",
    title = ""
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "grey25", linewidth = 0.5),
    axis.ticks = element_line(color = "grey25", linewidth = 0.4),
    axis.ticks.length = unit(3, "pt"),
    axis.text = element_text(color = "black")
  ) +
  scale_x_continuous(limits = c(0.93, 0.98))
ggsave("90sample.correlation_ASA_ATAC_PAIRED.dosage_cor.plot.pdf", plot = p1, width = 6.5, height = 7) ##FigureS15A

#####################
results_top2_diff=fread("/data1/gy/ATACseq_RWAS/genotype/90sample_ASAonchip_vs_bam_checkgt/cor_output/90sample.correlation_ASA_ATAC_top2_diff.txt")
mean=mean(results_top2_diff$diff_correlation_r)
x_min=min(results_top2_diff$diff_correlation_r)
x_max=max(results_top2_diff$diff_correlation_r)
##
p2 <- ggplot(results_top2_diff, aes(x = diff_correlation_r)) +
  geom_histogram(
    binwidth = 0.01, boundary = 0.25, fill = "#5361A0", color = "#e9ecef", alpha = 0.7
  ) +
  geom_vline(xintercept = mean, linetype = "dashed", color = "#2C3E50", linewidth = 0.8) +
  annotate(
    "label", x = mean, y = Inf, label = sprintf("Mean = %.3f", mean),
    vjust = 1.3, hjust = -0.05, size = 3.5,
    fill = "white", color = "#2C3E50"
  ) +
  labs(
    x = "Correlation coefficient difference\n(expected individual - next closest)",
    y = "Number of individuals",
    title = ""
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "grey25", linewidth = 0.5),
    axis.ticks = element_line(color = "grey25", linewidth = 0.4),
    axis.ticks.length = unit(3, "pt"),
    axis.text = element_text(color = "black")
  )
ggsave("90sample.correlation_ASA_ATAC_top2_diff.dosage_cor.plot.pdf", plot = p2, width = 6.5, height = 7) ##FigureS15B
q()
