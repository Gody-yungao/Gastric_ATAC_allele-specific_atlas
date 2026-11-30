##############################
##########FigureS6-7##########
##############################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
library(tidyr)
library(dplyr)
##
baseline_final <- read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.baseline.csv")
celltype_proportion <- fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")

merged_data <- baseline_final %>% left_join(celltype_proportion, by = c("ID" = "sample"))

#
merged_data[merged_data == ""] <- NA

celltypes <- c("Epithelium", "Tcell", "Bcell", "Myelocyte", "Mast", "Fibroblasts", "ECs")

##
cfg1 <- list(
  age_group = list(
    lv  = c("40-49", "50-59", "60-69"),
    cmp = list(c("40-49", "50-59"), c("40-49", "60-69"), c("50-59", "60-69")),
    col = c("40-49" = "lightblue", "50-59" = "lightgreen", "60-69" = "yellow"),
    ymax = 1.1
  ),
  sex = list(
    lv  = c("Male", "Female"),
    cmp = list(c("Male", "Female")),
    col = c("Male" = "skyblue", "Female" = "pink"),
    ymax = 0.9
  ),
  HP_C14 = list(
    lv  = c("Negative", "Positive"),
    cmp = list(c("Negative", "Positive")),
    col = c("Positive" = "#FFA500", "Negative" = "#B2B2B2"),
    ymax = 0.9
  ),
  Gastric_lesion_status = list(
    lv  = c("SG", "AG", "IM"),
    cmp = list(c("SG", "AG"), c("SG", "IM"), c("AG", "IM")),
    col = c("SG" = "#FFE4B5", "AG" = "#FDAE6B", "IM" = "#F8766D"),
    ymax = 1.1
  ),
  smoke_status = list(
    lv  = c("Nonsmokers", "Smokers"),
    cmp = list(c("Nonsmokers", "Smokers")),
    col = c("Smokers" = "#D73027", "Nonsmokers" = "#1A9850"),
    ymax = 0.9
  ),
  drink_status = list(
    lv  = c("Nondrinkers", "Drinkers"),
    cmp = list(c("Nondrinkers", "Drinkers")),
    col = c("Drinkers" = "#4575B4", "Nondrinkers" = "#FFD700"),
    ymax = 0.9
  ),
  Tea_consumption = list(
    lv  = c("Nondrinkers", "Tea-drinkers"),
    cmp = list(c("Nondrinkers", "Tea-drinkers")),
    col = c("Tea-drinkers" = "#5B9BD5", "Nondrinkers" = "#C7E9B4"),
    ymax = 0.9
  ),
  BMI = list(
    lv  = c("≤23.9", ">23.9"),
    cmp = list(c("≤23.9", ">23.9")),
    col = c("≤23.9" = "#D98CA0", ">23.9" = "#8DD3C7"),
    ymax = 0.9
  ),
  Regulation_of_meal = list(
    lv  = c("Irregular", "Regular"),
    cmp = list(c("Irregular", "Regular")),
    col = c("Irregular" = "#D9CE94", "Regular" = "#BEBADA"),
    ymax = 0.9
  ),
  Speed_of_meal = list(
    lv  = c("Slow", "Normal", "Fast"),
    cmp = list(c("Slow", "Normal"), c("Slow", "Fast"), c("Normal", "Fast")),
    col = c("Slow" = "#FEE0D2", "Normal" = "#FCB9A5", "Fast" = "#FB8072"),
    ymax = 1.1
  ),
  Temperature_of_meal = list(
    lv  = c("Cold", "Moderate", "Hot"),
    cmp = list(c("Cold", "Moderate"), c("Cold", "Hot"), c("Moderate", "Hot")),
    col = c("Cold" = "#DCE9F5", "Moderate" = "#AECDE3", "Hot" = "#80B1D3"),
    ymax = 1.1
  ),
  Pickled_foods_intake = list(
    lv  = c("<1 serving/week", "≥1 serving/week"),
    cmp = list(c("<1 serving/week", "≥1 serving/week")),
    col = c("<1 serving/week" = "#8FBEEB", "≥1 serving/week" = "#FDB462"),
    ymax = 0.9
  ),
  Consumption_of_fresh_vegetables = list(
    lv  = c("<7 servings/week", "≥7 servings/week"),
    cmp = list(c("<7 servings/week", "≥7 servings/week")),
    col = c("<7 servings/week" = "#B9A6E8", "≥7 servings/week" = "#B3DE69"),
    ymax = 0.9
  ),
  Consumption_of_fresh_fruits = list(
    lv  = c("<1 serving/week", "≥1 serving/week"),
    cmp = list(c("<1 serving/week", "≥1 serving/week")),
    col = c("<1 serving/week" = "#A8DFC9", "≥1 serving/week" = "#FCCDE5"),
    ymax = 0.9
  ),
  Spicy_foods_intake = list(
    lv  = c("<1 serving/week", "≥1 serving/week"),
    cmp = list(c("<1 serving/week", "≥1 serving/week")),
    col = c("<1 serving/week" = "#9AA7B8", "≥1 serving/week" = "#E8A87C"),
    ymax = 0.9
  ),
  Meat_intake = list(
    lv  = c("Other", "2-8 servings/month"),
    cmp = list(c("Other", "2-8 servings/month")),
    col = c("Other" = "#9BD199", "2-8 servings/month" = "#BC80BD"),
    ymax = 0.9
  ),
  Cereal_fiber_intake = list(
    lv  = c("<1 serving/week", "≥1 serving/week"),
    cmp = list(c("<1 serving/week", "≥1 serving/week")),
    col = c("<1 serving/week" = "#E8C5D0", "≥1 serving/week" = "#CCEBC5"),
    ymax = 0.9
  )
)

##
make_plot1 <- function(var, p) {
  d <- merged_data[, c(var, celltypes)] %>%
    filter(!is.na(.data[[var]])) %>%
    pivot_longer(-all_of(var), names_to = "celltype", values_to = "proportion") %>%
    mutate(
      grp = factor(.data[[var]], levels = p$lv),
      celltype = factor(celltype, levels = celltypes)
    )

  ggplot(d, aes(x = grp, y = proportion, color = grp)) +
    geom_boxplot(fill = "white", width = 0.6, outlier.shape = NA) +
    geom_point(
      position = position_jitterdodge(jitter.width = 0, jitter.height = 0, dodge.width = 0.8),
      size = 1.3, alpha = 0.6
    ) +
    stat_compare_means(
      comparisons = p$cmp, method = "wilcox.test", label = "p.format",p.digits = 4,
      label.sep = " ", step.increase = 0.15, size = 3.5, vjust = 0.5
    ) +
    scale_color_manual(values = p$col) +
    scale_y_continuous(limits = c(0, p$ymax)) +
    labs(x = var, y = "Inferred celltype proportions") +
    facet_wrap(~celltype, nrow = 1, ncol = 7, scales = "free_x") +
    theme(
      panel.border = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.3),
      axis.ticks = element_line(color = "black", linewidth = 0.3),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      strip.background = element_rect(fill = "#F0F0F0"),
      strip.text = element_text(size = 8.5, face = "bold", margin = margin(2, 0, 2, 0)),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      legend.position = "none"
    )
}


##
plots1 <- Map(make_plot1, names(cfg1), cfg1)

###########################
library(cowplot)
p_combined1 <- plot_grid(
  plotlist = plots1[1:7],
  ncol = 2,
  align = "v",
  axis = "lr"
)
p_combined2 <- plot_grid(
  plotlist = plots1[8:17],
  ncol = 2,
  align = "v",
  axis = "lr"
)


##
dir.create("/data1/gy/ATAC_for_review/FigureS6-7/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS6-7/output")
cairo_pdf("95sample.inferred_celltype_proportions_in_7main_factors.boxplot.pdf",width=16,height=15) ##FigureS6
p_combined1
dev.off()
##
cairo_pdf("95sample.inferred_celltype_proportions_in_10extra_factors.boxplot.pdf",width=16,height=18.75) ##FigureS7
p_combined2
dev.off()
q()
