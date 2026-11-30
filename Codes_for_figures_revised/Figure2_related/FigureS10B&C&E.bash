#################################################
################FigureS10B&C&E###################
#################################################
########################################################################################
#######1.Correlation of HALLMARK GSVA score and DECA-inferred celltype proportion#######
########################################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
library(ggpubr)  
library(tidyr) 
library(dplyr)
##
DECA = fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")
GSVA_Hallmark = read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/GSVA/Hallmark/95sample_TMM_log2.Hallmark.GSVA_score.csv",row.names=1)

##########################
######i.cor analysis######
##########################
#
cell_cols <- c("Epithelium","Tcell","Bcell","Myelocyte","Mast","Fibroblasts","ECs")

#
deca_mat <- as.matrix(DECA[, ..cell_cols, drop = FALSE])
rownames(deca_mat) <- DECA$sample
common_samples <- intersect(rownames(deca_mat), colnames(GSVA_Hallmark))

deca_mat <- deca_mat[common_samples, , drop = FALSE]
gsva_mat <- GSVA_Hallmark[, common_samples, drop = FALSE]

# Pearson cor：cell_type(7) × pathway(50)
res_list <- list()
k <- 1

for (ct in cell_cols) {
  x <- as.numeric(deca_mat[, ct])
  for (pw in rownames(gsva_mat)) {
    y <- as.numeric(gsva_mat[pw, ])
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) >= 3) {
      ct_test <- cor.test(x[ok], y[ok], method = "pearson")
      res_list[[k]] <- data.frame(
        cell_type = ct,
        pathway = pw,
        cor_pearson = unname(ct_test$estimate),
        p_value = ct_test$p.value,
        n = sum(ok)
      )
      k <- k + 1
    }
  }
}

cor_res <- do.call(rbind, res_list)

#
cor_res$fdr <- p.adjust(cor_res$p_value, method = "BH")
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/GSVA/Hallmark_score_vs_celltype_cor")
fwrite(cor_res,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/GSVA/Hallmark_score_vs_celltype_cor/Hallmark_GSVA_score.vs.inferred_celltype_proportion.correlation.txt",row.names=F,col.names=T,sep="\t",quote=F)

##########################
######ii.cor heatmap######
##########################
#
cell_order <- c("Epithelium", "Tcell", "Bcell", "Myelocyte", "Mast", "Fibroblasts", "ECs")

# order by row of GSVA heatmap
pathway_order <- rev(c(
  "HALLMARK_ESTROGEN_RESPONSE_LATE",
  "HALLMARK_ESTROGEN_RESPONSE_EARLY",
  "HALLMARK_XENOBIOTIC_METABOLISM",
  "HALLMARK_UV_RESPONSE_DN",
  "HALLMARK_ANDROGEN_RESPONSE",
  "HALLMARK_NOTCH_SIGNALING",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_HYPOXIA",
  "HALLMARK_BILE_ACID_METABOLISM",
  "HALLMARK_PEROXISOME",
  "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_ADIPOGENESIS",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_ANGIOGENESIS",
  "HALLMARK_PANCREAS_BETA_CELLS",
  "HALLMARK_KRAS_SIGNALING_DN",
  "HALLMARK_KRAS_SIGNALING_UP",
  "HALLMARK_MYOGENESIS",
  "HALLMARK_APICAL_SURFACE",
  "HALLMARK_APICAL_JUNCTION",
  "HALLMARK_HEDGEHOG_SIGNALING",
  "HALLMARK_COAGULATION",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_ALLOGRAFT_REJECTION",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_COMPLEMENT",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
  "HALLMARK_UV_RESPONSE_UP",
  "HALLMARK_HEME_METABOLISM",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "HALLMARK_SPERMATOGENESIS",
  "HALLMARK_MITOTIC_SPINDLE",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_PROTEIN_SECRETION",
  "HALLMARK_MYC_TARGETS_V2",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_DNA_REPAIR",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT"
))

#
sizes <- rev(c(14, 10, 8, 18))
gap_n <- 1

#
ends <- cumsum(sizes)
levels <- c(
  pathway_order[1:ends[1]],
  rep(paste0("gap_", 1), gap_n),
  pathway_order[(ends[1] + 1):ends[2]],
  rep(paste0("gap_", 2), gap_n),
  pathway_order[(ends[2] + 1):ends[3]],
  rep(paste0("gap_", 3), gap_n),
  pathway_order[(ends[3] + 1):ends[4]]
)

#
plot_df <- cor_res %>%
  mutate(
    cell_type = factor(cell_type, levels = cell_order),
    pathway   = factor(pathway, levels = levels)
  ) %>%
  filter(!is.na(pathway))

#
show_sig <- TRUE
sig_df <- plot_df %>%
  mutate(sig_label = case_when(
    fdr < 0.001 ~ "***",
    fdr < 0.01  ~ "**",
    fdr < 0.05  ~ "*",
    TRUE         ~ ""
  ))

#
p <- ggplot(plot_df, aes(x = cell_type, y = pathway, fill = cor_pearson)) +
  geom_tile(color = "grey90", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#17B8BE", mid = "white", high = "#F4A22F",
    midpoint = 0, limits = c(-1, 1),
    name = "Pearson r"
  ) +
  #
  scale_y_discrete(drop = FALSE,
                   labels = function(x) ifelse(grepl("^gap_", x), "", x)) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

#
if (show_sig && "fdr" %in% colnames(sig_df)) {
  p <- p + geom_text(
    data = sig_df %>% filter(!grepl("^gap_", pathway)),
    aes(x = cell_type, y = pathway, label = sig_label),
    color = "black",
    size = 3
  )
}
##
dir.create("/data1/gy/ATAC_for_review/FigureS10B&C&E/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS10B&C&E/output")
ggsave(p, filename="/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/GSVA/Hallmark_score_vs_celltype_cor/Hallmark_GSVA_score.vs.inferred_celltype_proportion.cor.heatmap.pdf",
       height=12,width=8) ##FigureS10B

###############################
######iii.cor scatterplot######
###############################
library(tibble)
##
pathways <- c("HALLMARK_INTERFERON_ALPHA_RESPONSE",
              "HALLMARK_INTERFERON_GAMMA_RESPONSE",
              "HALLMARK_G2M_CHECKPOINT",
              "HALLMARK_E2F_TARGETS",
              "HALLMARK_UNFOLDED_PROTEIN_RESPONSE")

cell_types <- c("Epithelium", "Tcell", "Bcell", "Myelocyte", "Mast", "Fibroblasts", "ECs")

cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",
         Myelocyte = "#756BB1FF",Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")

# 1)
samples <- intersect(rownames(deca_mat), colnames(gsva_mat))

deca_sub <- deca_mat[samples, cell_types, drop = FALSE]                 # samples x celltype
gsva_sub <- gsva_mat[pathways, samples, drop = FALSE]                  # pathway x samples

# 2)
deca_long <- as.data.frame(deca_sub) %>%
  rownames_to_column("sample") %>%
  pivot_longer(cols = all_of(cell_types),
               names_to = "celltype",
               values_to = "cell_prop")

gsva_long <- as.data.frame(gsva_sub) %>%
  rownames_to_column("pathway") %>%
  pivot_longer(cols = all_of(samples),
               names_to = "sample",
               values_to = "gsva_score")

df_plot <- deca_long %>%
  inner_join(gsva_long, by = "sample") %>%
  mutate(celltype = factor(celltype, levels = cell_types),
         pathway  = factor(pathway,  levels = pathways))

# 3)
library(ggpubr)
library(dplyr)
library(tidyr)
library(ggplot2)
##
y_lim <- c(-0.5, 0.5)
label_x_npc <- 0.25
label_y_npc <- 0.95
label_y_abs <- y_lim[1] + label_y_npc * (y_lim[2] - y_lim[1]) 
##
make_plot_manual_cor <- function(df_plot, pathways_group) {

  df_sub <- df_plot %>%
    filter(pathway %in% pathways_group) %>%
    mutate(
      pathway  = factor(pathway,  levels = pathways_group),
      celltype = factor(celltype, levels = cell_types)
    )

  #
  df_cor <- df_sub %>%
    group_by(pathway, celltype) %>%
    summarise(
      x_min = min(cell_prop, na.rm = TRUE),
      x_max = max(cell_prop, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rowwise() %>%
    mutate(
      r = cor(df_sub$cell_prop[df_sub$pathway == pathway & df_sub$celltype == celltype],
              df_sub$gsva_score[df_sub$pathway == pathway & df_sub$celltype == celltype],
              use = "complete.obs"),
      p = {
        tmp <- cor.test(
          df_sub$cell_prop[df_sub$pathway == pathway & df_sub$celltype == celltype],
          df_sub$gsva_score[df_sub$pathway == pathway & df_sub$celltype == celltype],
          method = "pearson"
        )
        tmp$p.value
      },
      label = paste0(
        "R = ", format(round(r, 3), nsmall = 3),
        "\n",
        "P = ", format(signif(p, 3), scientific = TRUE)
      ),
      #
      label_x = ifelse(x_max > x_min, x_min + label_x_npc * (x_max - x_min), x_min),
      label_y = label_y_abs
    ) %>%
    ungroup()

  ggplot(df_sub, aes(x = cell_prop, y = gsva_score, color = celltype)) +
    geom_point(alpha = 0.75, size = 1.8) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.6) +

    facet_grid(
      rows = vars(pathway),
      cols = vars(celltype),
      scales = "free_x",
      space  = "fixed"
    ) +

    scale_color_manual(values = cols) +
    coord_cartesian(ylim = y_lim) +

    theme_bw() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "black"),
      strip.text.x = element_text(size = 9, face = "bold"),
      strip.text.y = element_text(size = 9, face = "bold"),
      panel.spacing.y = grid::unit(0.8, "lines"),
      legend.position = "none"
    ) +

    labs(x = "Cell proportion", y = "GSVA score") +

    #
    geom_text(
      data = df_cor,
      aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE,
      size = 3
    )
}

p <- make_plot_manual_cor(df_plot, pathways)
##
setwd("/data1/gy/ATAC_for_review/FigureS10B&C&E/output", recursive=T)
ggsave(p,filename="Hallmark_GSVA_score.vs.inferred_celltype_proportion.5pathways.correlation.cor_plot.pdf",
       width=13,height=14) ##FigureS10C&E
q()
