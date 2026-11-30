####################
#####FigureS11C#####
####################
#############################################
#####1.Marker gene of 7 major cell types#####
#############################################
conda activate scATACseq_Signac1.9.0_final
R
###########
library(tidyverse)
library(Seurat)
library(RColorBrewer) 
library(patchwork)
library(ggplot2)
library(dplyr)
library(data.table)
##
load('/data1/GC/scRNAseq/normal_203/MIXALL_final.Rdata')
##
MIXALL_final$celltype <- factor(MIXALL_final$celltype, levels=c('Epithelium','Tcell','Bcell','myeloid','Mast','Fibroblasts','Endotheliocyte'), ordered=TRUE)
Idents(MIXALL_final) <- MIXALL_final@meta.data$celltype  

#####
Idents(MIXALL_final) <- MIXALL_final$celltype
markers_all <- FindAllMarkers(
  object = MIXALL_final,
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = 0.25,
  test.use = "wilcox" 
)
table(markers_all$cluster)
#    Epithelium          Tcell          Bcell        myeloid           Mast 
#           797           1200            427           1267            685 
#   Fibroblasts Endotheliocyte 
#          1305           1674
fwrite(markers_all, "/data1/GC/scRNAseq/normal_203/203sample.marker_gene.minpct0.1_logfc0.25.FindAllMarkers.txt",col.names=T,row.names=F,sep="\t",quote=F)
q()

############################################################################
###2.Enrichment of cluster-specific proximal gene in Celltype marker gene###
############################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
library(ggplot2)
##
anno=fread("/data1/gy/ATACseq_RWAS/ATACseq/macs2/iterative_peak_filtering/7.combined_extend_peak_501bp_rmBlacklist_Iteratively_filter_Nomarlized_Iteratively_filter_2rep_SPM4/95sample/95sample_IterativeOverlapPeakSet.UCSC_hg19_known_gene.anno_by_chipseeker.with_symbol.txt")
##
cluster1_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM.cluster1_specific.limma_result,FDR0.001.txt")
cluster3_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM.cluster3_specific.limma_result,FDR0.001.txt")
cluster1_specific_anno=subset(anno, V4 %in% cluster1_specific$peakID)
cluster3_specific_anno=subset(anno, V4 %in% cluster3_specific$peakID)
fwrite(cluster1_specific_anno,
       "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.cluster1_specific.UCSC_hg19_known_gene.anno_by_chipseeker.txt",
       col.names=T,row.names=F,sep="\t",quote=F)
fwrite(cluster3_specific_anno,
       "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.cluster3_specific.UCSC_hg19_known_gene.anno_by_chipseeker.txt",
       col.names=T,row.names=F,sep="\t",quote=F)
##
cluster1_specific_anno_symbols <- unique(cluster1_specific_anno$SYMBOL)
cluster3_specific_anno_symbols <- unique(cluster3_specific_anno$SYMBOL)
all_anno_symbols <- unique(anno$SYMBOL)
length(cluster1_specific_anno_symbols)
#[1] 3591
length(cluster3_specific_anno_symbols)
#[1] 4498
length(all_anno_symbols)
#[1] 18042

##Retain only marker genes specific to a single cell type
marker_gene=fread("/data1/GC/scRNAseq/normal_203/203sample.marker_gene.minpct0.1_logfc0.25.FindAllMarkers.txt")
marker_gene_single <- marker_gene %>%
  group_by(gene) %>%
  filter(n() == 1) %>%
  ungroup()
table(marker_gene_single$cluster)
#         Bcell Endotheliocyte     Epithelium    Fibroblasts           Mast 
#           120            640            689            491            145 
#       myeloid          Tcell 
#           476            439

# Extract cell type-specific marker genes
Epithelium_specific_symbols <- subset(marker_gene_single, cluster == "Epithelium")$gene
Tcell_specific_symbols <- subset(marker_gene_single, cluster == "Tcell")$gene
Bcell_specific_symbols <- subset(marker_gene_single, cluster == "Bcell")$gene
Endotheliocyte_specific_symbols <- subset(marker_gene_single, cluster == "Endotheliocyte")$gene
Fibroblasts_specific_symbols <- subset(marker_gene_single, cluster == "Fibroblasts")$gene
Mast_specific_symbols <- subset(marker_gene_single, cluster == "Mast")$gene
myeloid_specific_symbols <- subset(marker_gene_single, cluster == "myeloid")$gene

########################################################enrichment analysis
bg_list <- list(
  cluster1 = unique(all_anno_symbols),
  cluster3 = unique(all_anno_symbols)
)

query_list <- list(
  cluster1 = unique(cluster1_specific_anno_symbols),
  cluster3 = unique(cluster3_specific_anno_symbols)
)

#
target_list <- list(
  Epithelium  = unique(Epithelium_specific_symbols),
  Tcell  = unique(Tcell_specific_symbols),
  Bcell  = unique(Bcell_specific_symbols),
  myeloid = unique(myeloid_specific_symbols),
  Mast = unique(Mast_specific_symbols),
  Fibroblasts = unique(Fibroblasts_specific_symbols),
  Endotheliocyte = unique(Endotheliocyte_specific_symbols)
)

run_fisher_enrich <- function(query, bg, target_list){
  # 
  query_in_bg <- intersect(query, bg)

  fisher_one <- function(target_set){
    target_in_bg <- intersect(target_set, bg)

    a <- length(intersect(query_in_bg, target_in_bg))
    c <- length(setdiff(query_in_bg, target_in_bg))
    b <- length(setdiff(target_in_bg, query_in_bg))
    d <- length(setdiff(bg, union(target_in_bg, query_in_bg)))

    mat <- matrix(c(a, c, b, d), nrow = 2, byrow = TRUE)
    #

    res <- fisher.test(mat, alternative = "two.sided", conf.int = TRUE)

    ci <- res$conf.int
    OR_CI_low  <- if (!all(is.na(ci))) ci[1] else NA_real_
    OR_CI_high <- if (!all(is.na(ci))) ci[2] else NA_real_

    data.frame(
      a = a, b = b, c = c, d = d,
      odds_ratio = unname(res$estimate),
      pvalue = res$p.value,
      OR_CI_low = OR_CI_low,
      OR_CI_high = OR_CI_high,
      stringsAsFactors = FALSE
    )
  }

  res_list <- lapply(target_list, fisher_one)
  res_df <- do.call(rbind, res_list)
  res_df$celltype <- names(target_list)

  #
  res_df <- res_df[, c("celltype","a","b","c","d","odds_ratio","OR_CI_low","OR_CI_high","pvalue","FDR")]
  res_df <- res_df[order(res_df$pvalue), ]
  res_df
}

#
res_cluster1 <- run_fisher_enrich(
  query = query_list$cluster1,
  bg = bg_list$cluster1,
  target_list = target_list
)
res_cluster3 <- run_fisher_enrich(
  query = query_list$cluster3,
  bg = bg_list$cluster3,
  target_list = target_list
)
##
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_proximal_gene_anno")
fwrite(res_cluster1,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.cluster1_specific.proximal_gene.perCelltype.enrichment_result.txt",
       col.names=T,row.names=F,sep="\t",quote=F)
fwrite(res_cluster3,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.cluster3_specific.proximal_gene.perCelltype.enrichment_result.txt",
       col.names=T,row.names=F,sep="\t",quote=F)

#############################################################
########################################cluster1-specific
library(dplyr)
celltypes=c("Epithelium", "Tcell", "Bcell", "myeloid", "Mast", "Fibroblasts", "Endotheliocyte")  
res1 <- res_cluster1 %>% 
  mutate(  
      celltype = factor(celltype, levels = celltypes), 
      bar_start = ifelse(odds_ratio >= 1, 1, odds_ratio),  
      bar_end = ifelse(odds_ratio>= 1,odds_ratio, 1),  
      Direction = ifelse(odds_ratio >= 1, "Above", "Below"),
      p_label = dplyr::case_when(
      pvalue < 1e-3 ~ "***",
      pvalue < 1e-2 ~ "**",
      pvalue < 5e-2 ~ "*",
      TRUE           ~ "ns")
  )

#
pad <- diff(range(res1$OR_CI_low, res1$OR_CI_high)) * 0.03

res1 <- res1 %>%
  mutate(
    #
    lbl_y = if_else(odds_ratio >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(odds_ratio >= 1, 0, 1)
  )
###
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",myeloid = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",Endotheliocyte = "#74C476FF")
p1 <- ggplot(res1, aes(x = celltype)) +
  geom_rect(aes(xmin = as.numeric(celltype) - 0.35,
                xmax = as.numeric(celltype) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = celltype), alpha = 0.8) +
  geom_errorbar(aes(x = as.numeric(celltype), ymin = OR_CI_low, ymax = OR_CI_high),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(celltype), y = lbl_y, label = p_label, vjust = lbl_vjust),
            size = 4, color = "black") +
  scale_x_discrete() +
  scale_fill_manual(values = cols ) +
  scale_y_continuous(
  breaks = seq(0.5, max(res1$OR_CI_high)+1, by = 1),
  limits = c(min(res1$OR_CI_low)*0.7, max(res1$OR_CI_high)+1)) +
  theme_minimal() +  
  theme(  
    panel.grid = element_blank(),  
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 11),  
    axis.text.y = element_text(size = 11),  
    axis.title.y = element_text(size = 12),  
    axis.title.x = element_text(size = 12),  
    plot.title = element_text(size = 14, hjust = 0.5),  
    legend.position = "none"
  ) +  
  labs(title = "", x = "", y = "OR (Cluster1-specific vs. remaining OCR-proximal genes)")

########################################cluster3-specific
library(dplyr)
celltypes=c("Epithelium", "Tcell", "Bcell", "myeloid", "Mast", "Fibroblasts", "Endotheliocyte")  
res2 <- res_cluster3 %>% 
  mutate(  
      celltype = factor(celltype, levels = celltypes), 
      bar_start = ifelse(odds_ratio >= 1, 1, odds_ratio),  
      bar_end = ifelse(odds_ratio>= 1,odds_ratio, 1),  
      Direction = ifelse(odds_ratio >= 1, "Above", "Below"),
      p_label = dplyr::case_when(
      pvalue < 1e-3 ~ "***",
      pvalue < 1e-2 ~ "**",
      pvalue < 5e-2 ~ "*",
      TRUE           ~ "ns")
  )

#
pad <- diff(range(res1$OR_CI_low, res1$OR_CI_high)) * 0.03

res2 <- res2 %>%
  mutate(
    #
    lbl_y = if_else(odds_ratio >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(odds_ratio >= 1, 0, 1)
  )
###
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",myeloid = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",Endotheliocyte = "#74C476FF")
p2 <- ggplot(res2, aes(x = celltype)) +
  geom_rect(aes(xmin = as.numeric(celltype) - 0.35,
                xmax = as.numeric(celltype) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = celltype), alpha = 0.8) +
  geom_errorbar(aes(x = as.numeric(celltype), ymin = OR_CI_low, ymax = OR_CI_high),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(celltype), y = lbl_y, label = p_label, vjust = lbl_vjust),
            size = 4, color = "black") +
  scale_x_discrete() +
  scale_fill_manual(values = cols ) +
  scale_y_continuous(
  breaks = seq(0.5, max(res2$OR_CI_high)+1, by = 1),
  limits = c(min(res2$OR_CI_low)*0.7, max(res2$OR_CI_high)+1)) +
  theme_minimal() +  
  theme(  
    panel.grid = element_blank(),  
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 11),  
    axis.text.y = element_text(size = 11),  
    axis.title.y = element_text(size = 12),  
    axis.title.x = element_text(size = 12),  
    plot.title = element_text(size = 14, hjust = 0.5),  
    legend.position = "none"
  ) +  
  labs(title = "", x = "", y = "OR (Cluster3-specific vs. remaining OCR-proximal genes)")

#############
dir.create("/data1/gy/ATAC_for_review/FigureS11C/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS11C/output")
ggsave(p1,
       filename="95sample_IterativeOverlapPeakSet.cluster1_specific.proximal_gene.perCelltype.enrichment.barplot.pdf",
       width=4,height=5) ##FigureS11C(top)
ggsave(p2,
       filename="95sample_IterativeOverlapPeakSet.cluster3_specific.proximal_gene.perCelltype.enrichment.barplot.pdf",
       width=4,height=5) ##FigureS11C(bottom)
q()