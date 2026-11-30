################################
###########FigureS15C###########
################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
statistics=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/all_model_result_statistics/allmodel_type_90sample_caQTL_nominal_200kb_result.FDR0.1.statistics")
############
statistics$peer_num=c(0:(nrow(statistics)-1))
p=ggplot(statistics, aes(x = peer_num, y = num_uniquesigpeak)) +   
  geom_point(size = 3, color = "#0073C2B2") +
  labs(  
    x = "PEER factors",  
    y = "OCRs with caQTLs"  
  ) +  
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
dir.create("/data1/gy/ATAC_for_review/FigureS15C/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS15C/output")
ggsave(p,file="all_model_peer_factor.FDR0.1.Scatterplot.pdf", width = 5, height = 5, units = "in")  ##FigureS15C
q()