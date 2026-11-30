######################################################
################Figure2E&FigureS10F###################
######################################################
######################################################################
#######1.inferred celltype proportions distribution in 3cluster#######Figure2E
######################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(reshape2)
###
consensusheatmap=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.matrix.csv",row.names=1)
baseline=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.baseline.csv",row.names=1)
##order
sample_order <- rownames(consensusheatmap)
baseline_ordered <- baseline[sample_order, , drop = FALSE]
##
proportions=fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")
proportions=melt(proportions,id='sample')

##
cluster_info <- data.frame(
  sample  = sample_order,
  Cluster = baseline_ordered[sample_order, "Cluster"],
  row.names = NULL
)

proportions <- merge(
  proportions,
  cluster_info,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

##
proportions$sample <- factor(proportions$sample, levels = sample_order)
proportions$Cluster <- factor(
  proportions$Cluster,
  levels = c("Cluster1", "Cluster2", "Cluster3")
)
proportions$variable <- factor(
  proportions$variable,
  levels = c("Epithelium", "Tcell", "Bcell", "Myelocyte",
             "Mast", "Fibroblasts", "ECs")
)

##
use_colors=c(Epithelium = "#3182BDFF","Tcell" = "#FDAE6BFF","Bcell" = "#31A354FF",Myelocyte = "#756BB1FF",
  Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")

##
p1 <- ggplot(proportions, aes(sample, value, fill = variable)) +
  geom_bar(stat = "identity", width = 1, color = "#5B5B5B", linewidth = 0.1, alpha=0.8) +
  facet_grid(
    ~ Cluster,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(x = "Individual (n = 95)", y = "Inferred cell-type proportions") +
  guides(fill = guide_legend(title = "")) +
  scale_fill_manual(values = use_colors) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.25),
    expand = c(0, 0)
  ) +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    axis.title = element_text(size = 16),
    axis.text.y = element_text(size = 12),
    axis.ticks.y = element_line(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 8),
    legend.position = "right"
  )
##
p2 <- ggplot(proportions, aes(sample, value, fill = variable)) +
  geom_bar(stat = "identity", width = 1, color = "#5B5B5B", linewidth = 0.1, alpha=0.8) +
  facet_grid(
    ~ Cluster,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(x = "Individual (n = 95)", y = "Inferred cell-type proportions") +
  guides(fill = guide_legend(title = "")) +
  scale_fill_manual(values = use_colors) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.25),
    expand = c(0, 0)
  ) +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    panel.spacing.x = unit(0, "lines"),
    axis.title = element_text(size = 16),
    axis.text.y = element_text(size = 12),
    axis.ticks.y = element_line(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 8),
    legend.position = "right"
  )

##
dir.create("/data1/gy/ATAC_for_review/Figure2E&FigureS10F/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure2E&FigureS10F/output")
ggsave('95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.ordered_by_consensusheatmap_sample.barplot.pdf', p2, width = 10, height = 6) ##Figure2E
q()

####################################################################################
#######2.Difference of inferred celltype proportions distribution in 3cluster#######
####################################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(dplyr)
library(data.table)

#######
analyze_celltype_proportion <- function(celltype, data) {  
  df <- data[, c("Cluster", celltype)]  
  colnames(df)[2] <- "proportion"  
  df <- df[!is.na(df$proportion), ]  
  
  # Kruskal-Wallis
  kw_test <- kruskal.test(proportion ~ Cluster, data = df)  
  
  #
  res <- list(  
    celltype = celltype,  
    kw_p = kw_test$p.value,  
    p_3v2 = NA, dir_3v2 = NA,  
    p_3v1 = NA, dir_3v1 = NA,  
    p_2v1 = NA, dir_2v1 = NA  
  )  
  
  #
  comparisons <- list(  
    c("Cluster3", "Cluster2"),  
    c("Cluster3", "Cluster1"),  
    c("Cluster2", "Cluster1")  
  )  
  
  for (pair in comparisons) {  
    suffix <- paste0(substr(pair[1], 8, 8), "v", substr(pair[2], 8, 8))  
    p_col <- paste0("p_", suffix)  
    dir_col <- paste0("dir_", suffix)  
    
    if (all(pair %in% levels(df$Cluster))) {  
      sub_df <- df[df$Cluster %in% pair, ]  
      
      if (nrow(sub_df) >= 2) {  
        # Wilcoxon 
        p_value <- wilcox.test(proportion ~ Cluster, data = sub_df)$p.value  
        
        #
        medians <- aggregate(proportion ~ Cluster, data = sub_df,   
                           FUN = median, na.rm = TRUE)  
        medians <- setNames(medians$proportion, medians$Cluster)  
        
        #
        direction <- if (p_value >= 0.05) {  
          "nosig"  
        } else if (medians[pair[1]] > medians[pair[2]]) {  
          "Up"  
        } else {  
          "Down"  
        }  
        
        #
        res[[p_col]] <- p_value  
        res[[dir_col]] <- direction  
      }  
    }  
  }  
  return(res)  
}  

##
baseline_final = read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.baseline.csv")  
celltype_proportion = fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")

#
merged_data <- baseline_final %>%   
  left_join(celltype_proportion, by = c("ID"="sample")) %>%   
  mutate(Cluster = factor(Cluster))
#
celltype_names <- setdiff(colnames(merged_data),   
                        c(names(baseline_final), "ID", "Cluster"))  
results <- lapply(celltype_names, function(p) {  
  analyze_celltype_proportion(p, merged_data)  
})   
#
result_df <- do.call(rbind, lapply(results, function(x) {  
  data.frame(  
    celltype = x$celltype,  
    Kruskal_Wallis_p = x$kw_p,  
    Cluster3_vs_Cluster2_p = x$p_3v2,  
    Cluster3_vs_Cluster2_sig = x$dir_3v2,  
    Cluster3_vs_Cluster1_p = x$p_3v1,  
    Cluster3_vs_Cluster1_sig = x$dir_3v1,  
    Cluster2_vs_Cluster1_p = x$p_2v1,  
    Cluster2_vs_Cluster1_sig = x$dir_2v1  
  )  
}))  

# BH
result_df$Kruskal_Wallis_fdr <- p.adjust(result_df$Kruskal_Wallis_p, method = "BH")
result_df$Cluster3_vs_Cluster2_fdr <- p.adjust(result_df$Cluster3_vs_Cluster2_p, method = "BH")
result_df$Cluster3_vs_Cluster1_fdr <- p.adjust(result_df$Cluster3_vs_Cluster1_p, method = "BH")
result_df$Cluster2_vs_Cluster1_fdr <- p.adjust(result_df$Cluster2_vs_Cluster1_p, method = "BH")

#
result_df <- result_df %>%
  mutate(
    Cluster3_vs_Cluster2_sig_fdr = case_when(
      is.na(Cluster3_vs_Cluster2_fdr) ~ NA_character_,
      Cluster3_vs_Cluster2_fdr >= 0.05 ~ "nosig",
      Cluster3_vs_Cluster2_sig == "Up" ~ "Up",
      Cluster3_vs_Cluster2_sig == "Down" ~ "Down"
    ),
    Cluster3_vs_Cluster1_sig_fdr = case_when(
      is.na(Cluster3_vs_Cluster1_fdr) ~ NA_character_,
      Cluster3_vs_Cluster1_fdr >= 0.05 ~ "nosig",
      Cluster3_vs_Cluster1_sig == "Up" ~ "Up",
      Cluster3_vs_Cluster1_sig == "Down" ~ "Down"
    ),
    Cluster2_vs_Cluster1_sig_fdr = case_when(
      is.na(Cluster2_vs_Cluster1_fdr) ~ NA_character_,
      Cluster2_vs_Cluster1_fdr >= 0.05 ~ "nosig",
      Cluster2_vs_Cluster1_sig == "Up" ~ "Up",
      Cluster2_vs_Cluster1_sig == "Down" ~ "Down"
    )
  )

#
result_df_final <- result_df %>%
  select(
    celltype,
    Kruskal_Wallis_p, Kruskal_Wallis_fdr,
    Cluster3_vs_Cluster2_p, Cluster3_vs_Cluster2_fdr, Cluster3_vs_Cluster2_sig_fdr,
    Cluster3_vs_Cluster1_p, Cluster3_vs_Cluster1_fdr, Cluster3_vs_Cluster1_sig_fdr,
    Cluster2_vs_Cluster1_p, Cluster2_vs_Cluster1_fdr, Cluster2_vs_Cluster1_sig_fdr
  )

#
head(result_df_final)
#
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/inferred_celltype_proportions_in_3clusters")
write.csv(result_df_final, "/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/inferred_celltype_proportions_in_3clusters/95sample.inferred_celltype_proportions_in_3clusters.diff_result.csv",row.names=F,quote=F)  
q()

#######################
#######3.boxplot#######FigureS10F
#######################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
library(tidyr)
library(dplyr)
##
baseline_final = read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.baseline.csv")
celltype_proportion = fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")

#
merged_data <- baseline_final %>%   
  left_join(celltype_proportion, by = c("ID"="sample"))
#
plot_data <- merged_data[, c("Cluster","Epithelium","Tcell","Bcell",
                              "Myelocyte","Mast","Fibroblasts","ECs")]    
#
plot_data_long <- plot_data %>%  
  pivot_longer(  
    cols = -Cluster,  
    names_to = "celltype",  
    values_to = "proportion"  
  )  
#
comparisons <- list(c("Cluster1", "Cluster2"),   
                   c("Cluster1", "Cluster3"),  
                   c("Cluster2", "Cluster3"))  

plot_data_long$celltype <- factor(plot_data_long$celltype, levels = c("Epithelium","Tcell","Bcell",
                              "Myelocyte","Mast","Fibroblasts","ECs"))

#
p <- ggplot(plot_data_long, aes(x = Cluster, y = proportion)) +  
  geom_boxplot(  
    aes(color = Cluster),   
    fill = "white",  
    width = 0.6,  
    outlier.shape = NA  
  ) +  
  geom_point(  
    aes(color = Cluster),  
    position = position_jitterdodge(  
      jitter.width = 0,  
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
  scale_color_manual(values = c("#045A8D", "#016C59", "#B30000")) +  
  labs(  
    x = "Cluster",  
    y = "Inferred celltype proportions"  
  ) +  
  facet_wrap(  
    ~ celltype,   
    nrow = 1,   
    ncol = 7,  
    scales = "free_x"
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
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),  
    axis.text.y = element_text(size = 8),  
    legend.position = "none"  
  )  
##
setwd("/data1/gy/ATAC_for_review/Figure2E&FigureS10F/output")
ggsave(p,filename="95sample.inferred_celltype_proportions_in_3clusters.boxplot.pdf",width=15,height=4)##FigureS10F
q()

