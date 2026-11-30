###########################################
################Figure2C###################
###########################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(forcats)
library(ggalluvial)
library(dplyr)
baseline_final <- read.csv(
  "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.baseline.csv",
  na.strings = c("", "NA")
)
dir.create("/data1/gy/ATAC_for_review/Figure2C/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure2C/output")
##hp
sankey_hp <- baseline_final %>%  
  mutate(  
    HP_C14 = fct_explicit_na(HP_C14, na_level = "NA")  
  ) %>%  
  group_by(Cluster) %>%  
  count(HP_C14) %>%  
  mutate(percentage = n / sum(n) * 100) %>%  
  ungroup() 

##drinking
sankey_drink <- baseline_final %>%  
  mutate(  
    drink_status = fct_explicit_na(drink_status, na_level = "NA")  
  ) %>%  
  group_by(Cluster) %>%  
  count(drink_status) %>%  
  mutate(percentage = n / sum(n) * 100) %>%  
  ungroup() 

###################color
hp_colors <- c(
  "Positive" = "#FFA500", 
  "Negative" = "#B2B2B2" 
)
drink_colors <- c(
  "Drinkers" = "#4575B4", 
  "Nondrinkers" = "#FFD700",
  "NA" = "#CCCCCC"
)

#alluvial plot
##hp
sankey_hp <- sankey_hp %>%  
  mutate(HP_C14 = factor(HP_C14,  
                               levels = c("Negative", "Positive"),  
                               labels = c("Negative", "Positive")))
p_hp=ggplot(sankey_hp, aes(x = Cluster, y = percentage, fill = HP_C14, stratum = HP_C14, alluvium = HP_C14)) +
    geom_alluvium(width=0.5,alpha =0.3,knot.pos=0.2,color='white') +
    geom_col(width = 0.5,color='white') + 
    scale_y_continuous(expand = c(0, 0)) + 
    scale_x_discrete(limits = c("Cluster1","Cluster2","Cluster3")) + 
    scale_fill_manual(values = hp_colors, breaks = c("Positive","Negative")) + 
    xlab("") + ylab("Percentage(%)") + 
    theme_classic() + 
    theme(
      #
      axis.text.x = element_text(  
      size = 10,  
      color = "black",  
      angle = 45, 
      hjust = 1 
      ),  
      axis.text.y = element_text(size = 10, color = "black"),
      axis.title.y = element_text(size = 12, margin = margin(r = 10)),
      legend.text = element_text(size = 10),
      legend.title = element_blank(),
      legend.key.size = unit(1, "cm"),
      plot.margin = margin(15, 15, 15, 15), 
      panel.grid = element_blank() 
)
ggsave(p_hp,filename="95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.Hp_cluster.Alluvialplot.pdf") ##Figure2C(left)

##drinking
sankey_drink <- sankey_drink %>%  
  mutate(drink_status = factor(drink_status,  
                               levels = c("NA", "Nondrinkers", "Drinkers"),  
                               labels = c("NA", "Nondrinkers", "Drinkers")))
p_drink=ggplot(sankey_drink, aes(x = Cluster, y = percentage, fill = drink_status, stratum = drink_status, alluvium = drink_status)) +
    geom_alluvium(width=0.5,alpha =0.3,knot.pos=0.2,color='white') +
    geom_col(width = 0.5,color='white') + 
    scale_y_continuous(expand = c(0, 0)) + 
    scale_x_discrete(limits = c("Cluster1","Cluster2","Cluster3")) +
    scale_fill_manual(values = drink_colors, breaks = c("Drinkers","Nondrinkers","NA")) + 
    xlab("") + ylab("Percentage(%)") + 
    theme_classic() + 
    theme(
      #
      axis.text.x = element_text(  
      size = 10,  
      color = "black",  
      angle = 45, 
      hjust = 1 
      ),  
      axis.text.y = element_text(size = 10, color = "black"), 
      axis.title.y = element_text(size = 12, margin = margin(r = 10)), 
      legend.text = element_text(size = 10), 
      legend.title = element_blank(),
      legend.key.size = unit(1, "cm"),
      plot.margin = margin(15, 15, 15, 15), 
      panel.grid = element_blank() 
)
ggsave(p_drink,filename="95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.drink_cluster.Alluvialplot.pdf") ##Figure2C(right)

##############################################################################################################################
############fisher test: Cluster1 compared with the other 2 clusters/Cluster3 compared with the other 2 clusters##############
##############################################################################################################################
###################################################drink
#
sankey_drink_clean <- sankey_drink %>%
  filter(drink_status != "NA") %>%
  group_by(Cluster, drink_status) %>%
  summarise(n = sum(n), .groups = "drop")

# 
fisher_vs_cluster1 <- function(df, target_cluster) {
  #  2×2 matrix
  ref_data <- df %>% filter(Cluster == "Cluster1")
  target_data <- df %>% filter(Cluster == target_cluster)
  
  mat <- matrix(
    c(
      ref_data$n[ref_data$drink_status == "Drinkers"],
      ref_data$n[ref_data$drink_status == "Nondrinkers"],
      target_data$n[target_data$drink_status == "Drinkers"], 
      target_data$n[target_data$drink_status == "Nondrinkers"] 
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("Cluster1", target_cluster),
      c("Drinkers", "Nondrinkers")
    )
  )
  
  #
  ft <- fisher.test(mat)
  
  #
  tibble::tibble(
    comparison = paste("Cluster1 vs", target_cluster),
    OR = ft$estimate,
    CI_low = ft$conf.int[1],
    CI_high = ft$conf.int[2],
    p = ft$p.value,
  )
}

# 
result <- bind_rows(
  fisher_vs_cluster1(sankey_drink_clean, "Cluster2"),
  fisher_vs_cluster1(sankey_drink_clean, "Cluster3")
)
#
print(as.data.frame(result))
#            comparison         OR      CI_low   CI_high           p
#1 Cluster1 vs Cluster2 0.07206617 0.001590206 0.5466114 0.002127460
#2 Cluster1 vs Cluster3 0.05657866 0.001195124 0.4710467 0.001230132

###################################################Hp
# 
fisher_vs <- function(df, ref) {  
  # 2x2 matrix 
  cluster3_data <- df %>% filter(Cluster == "Cluster3")  
  ref_data <- df %>% filter(Cluster == ref)  
  
  #
  mat <- matrix(  
    c(cluster3_data$n[cluster3_data$HP_C14 == "Positive"],  
      ref_data$n[ref_data$HP_C14 == "Positive"],  
      cluster3_data$n[cluster3_data$HP_C14 == "Negative"],  
      ref_data$n[ref_data$HP_C14 == "Negative"]),  
    nrow = 2,  
    byrow = FALSE,  
    dimnames = list(  
      c("Cluster3", ref),  
      c("Positive", "Negative")  
    )  
  )  
  
  # 
  ft <- fisher.test(mat)  
  
  #
  tibble::tibble(  
    comparison = paste("Cluster3 vs", ref),  
    OR = ft$estimate,  
    CI_low = ft$conf.int[1],  
    CI_high = ft$conf.int[2],  
    p = ft$p.value
  )  
}  

#
result <- bind_rows(  
  fisher_vs(sankey_hp, "Cluster1"),  
  fisher_vs(sankey_hp, "Cluster2")  
)  

#
print(as.data.frame(result))
#            comparison        OR    CI_low   CI_high            p
#1 Cluster3 vs Cluster1 66.444907 10.848776 798.99497 1.647600e-09
#2 Cluster3 vs Cluster2  7.435361  1.474063  74.03216 8.548188e-03


