########################################
################Figure3B################
########################################
#####################################
####1.k=2 Alluvialplot for lesion####
#####################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(forcats)
library(ggalluvial)
library(dplyr)
baseline_final=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.baseline.csv")

table(baseline_final$Gastric_lesion_status, baseline_final$Group)
#     Group1 Group2
#  AG     17     20
#  IM      1      9
#  SG     28     20

##Gastric_lesion_state
sankey_Gastric_lesion <- baseline_final %>%  
  mutate(  
    Gastric_lesion_status = fct_explicit_na(Gastric_lesion_status, na_level = "NA")  
  ) %>%  
  group_by(Group) %>%  
  count(Gastric_lesion_status) %>%  
  mutate(percentage = n / sum(n) * 100) %>%  
  ungroup() 

###################color
Gastric_lesion_colors <- c(
  "SG" = "#FFE4B5",
  "AG" = "#FDAE6B",
  "IM" = "#F8766D"
)

#alluvial
##Gastric_lesion
sankey_Gastric_lesion <- sankey_Gastric_lesion %>%  
  mutate(Gastric_lesion_status = factor(Gastric_lesion_status,  
                               levels = rev(c("SG", "AG", "IM")),
                               labels = rev(c("SG", "AG", "IM"))))
p_Gastric_lesion=ggplot(sankey_Gastric_lesion, aes(x = Group, y = percentage, fill = Gastric_lesion_status, stratum = Gastric_lesion_status, alluvium = Gastric_lesion_status)) + 
    geom_alluvium(width=0.5,alpha =0.3,knot.pos=0.2,color='white') +
    geom_col(width = 0.5,color='white') +
    scale_y_continuous(expand = c(0, 0)) +
    scale_x_discrete(limits = c("Group1","Group2")) +
    scale_fill_manual(values = Gastric_lesion_colors, breaks = c("SG", "AG", "IM")) +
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
##
dir.create("/data1/gy/ATAC_for_review/Figure3B/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure3B/output")
ggsave(p_Gastric_lesion,
       filename="95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.Gastric_lesion_cluster.Alluvialplot.pdf",
       width=6, height=7) ##Figure3B

##################################################
############2.fisher test for lesion##############
##################################################
########################################################IM
im_data <- sankey_Gastric_lesion %>%
  group_by(Group) %>%
  summarise(
    IM = n[Gastric_lesion_status == "IM"],
    non_IM = sum(n[Gastric_lesion_status != "IM"]),
    .groups = "drop"
  ) %>%
  filter(Group %in% c("Group1", "Group2"))
calculate_sg_or <- function(df, target_group) {
  target_data <- df %>% filter(Group == "Group2")
  ref_data <- df %>% filter(Group == target_group)
  
  #
  mat <- matrix(
    c(
      target_data$IM,
      ref_data$IM,
      target_data$non_IM,
      ref_data$non_IM
    ),
    nrow = 2,
    dimnames = list(
      c(target_group, "Group1"),
      c("IM", "non_IM")
    )
  )
  
  # Fisher
  ft <- fisher.test(mat)
  
  #
  tibble(
    Comparison = paste("Group2 (IM) vs",target_group),
    OR = ft$estimate,
    CI_low = ft$conf.int[1],
    CI_high = ft$conf.int[2],
    P_value = ft$p.value,
  )
}

#
im_results <- calculate_sg_or(im_data, "Group1")
#
print(as.data.frame(im_results))
#             Comparison       OR   CI_low CI_high    P_value
#1 Group2 (IM) vs Group1 9.930963 1.279165 452.415 0.01591136
q()


