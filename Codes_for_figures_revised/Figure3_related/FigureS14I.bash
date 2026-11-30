####################
#####FigureS14I#####
####################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
##
anno=fread("/data1/gy/ATACseq_RWAS/ATACseq/macs2/iterative_peak_filtering/7.combined_extend_peak_501bp_rmBlacklist_Iteratively_filter_Nomarlized_Iteratively_filter_2rep_SPM4/95sample/95sample_IterativeOverlapPeakSet.UCSC_hg19_known_gene.anno_by_chipseeker.with_symbol.txt")
##
group1_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.txt")
group2_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.txt")
group1_specific_anno=subset(anno, V4 %in% group1_specific$peakID)
group2_specific_anno=subset(anno, V4 %in% group2_specific$peakID)
group1_specific_anno_symbols <- unique(group1_specific_anno$SYMBOL)
group2_specific_anno_symbols <- unique(group2_specific_anno$SYMBOL)
all_anno_symbols <- unique(anno$SYMBOL)
length(group1_specific_anno_symbols)
#[1] 2005
length(group2_specific_anno_symbols)
#[1] 1081
length(all_anno_symbols)
#[1] 18042

##
NCR=fread("/data1/gy/ST/GSE270678_GC/pairwise_matrices/NCR_pairwise_matrix.wilcox.diff_result.csv")
ICR=fread("/data1/gy/ST/GSE270678_GC/pairwise_matrices/ICR_pairwise_matrix.wilcox.diff_result.csv")
LAR=fread("/data1/gy/ST/GSE270678_GC/pairwise_matrices/LAR_pairwise_matrix.wilcox.diff_result.csv")
SMSR=fread("/data1/gy/ST/GSE270678_GC/pairwise_matrices/SMSR_pairwise_matrix.wilcox.diff_result.csv")

##
p_cutoff <- 0.05
clusters <- c("NCR","ICR","SMSR","LAR")

filter_all_three <- function(df, target, p_cutoff, clusters){
  others <- setdiff(clusters, target)
  keep <- rep(TRUE, nrow(df))
  for (oc in others){
    keep <- keep &
      df[[paste0("log2FC.vs.", oc)]] > 0 &
      df[[paste0("Pvalue.vs.", oc)]] < p_cutoff
  }
  df[keep, ]
}

NCR_specific  <- filter_all_three(NCR,  "NCR",  p_cutoff, clusters)
ICR_specific  <- filter_all_three(ICR,  "ICR",  p_cutoff, clusters)
SMSR_specific <- filter_all_three(SMSR, "SMSR", p_cutoff, clusters)
LAR_specific  <- filter_all_three(LAR,  "LAR",  p_cutoff, clusters)

##
NCR_specific_symbols = NCR_specific$gene
ICR_specific_symbols = ICR_specific$gene
SMSR_specific_symbols = SMSR_specific$gene
LAR_specific_symbols = LAR_specific$gene

########################################################enrichment analysis
bg_list <- list(
  group1 = unique(all_anno_symbols),
  group2 = unique(all_anno_symbols)
)

query_list <- list(
  group1 = unique(group1_specific_anno_symbols),
  group2 = unique(group2_specific_anno_symbols)
)

#
target_list <- list(
  NCR  = unique(NCR_specific_symbols),
  ICR  = unique(ICR_specific_symbols),
  SMSR = unique(SMSR_specific_symbols),
  LAR  = unique(LAR_specific_symbols)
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
  res_df$region <- names(target_list)

  # 
  res_df$FDR <- p.adjust(res_df$pvalue, method = "BH")

  #
  res_df <- res_df[, c("region","a","b","c","d","odds_ratio","OR_CI_low","OR_CI_high","pvalue","FDR")]
  res_df <- res_df[order(res_df$pvalue), ]
  res_df
}

#
res_group1 <- run_fisher_enrich(
  query = query_list$group1,
  bg = bg_list$group1,
  target_list = target_list
)
res_group2 <- run_fisher_enrich(
  query = query_list$group2,
  bg = bg_list$group2,
  target_list = target_list
)
##
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_specific_OCR_proximal_gene_anno")
fwrite(res_group1,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.group1_specific.proximal_gene.perST.enrichment_result.txt",
       col.names=T,row.names=F,sep="\t",quote=F)
fwrite(res_group2,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.group2_specific.proximal_gene.perST.enrichment_result.txt",
       col.names=T,row.names=F,sep="\t",quote=F)

#############################################################
########################################group1-specific
library(dplyr)
ST_type=c("NCR","ICR","SMSR","LAR")
res1 <- res_group1 %>% 
  mutate(  
      region = factor(region, levels = ST_type), 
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
pad <- diff(range(res1$OR_CI_low, res1$OR_CI_high)) * 0.01

res1 <- res1 %>%
  mutate(
    #
    lbl_y = if_else(odds_ratio >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(odds_ratio >= 1, 0, 1)
  )
###
cols = c(
  LAR  = "#00BCD4FF",
  SMSR = "#F9A68AFF",
  ICR  = "#5B7FA6FF",
  NCR  = "#A5D6A7FF"
)
p1 <- ggplot(res1, aes(x = region)) +
  geom_rect(aes(xmin = as.numeric(region) - 0.35,
                xmax = as.numeric(region) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = region), alpha = 0.8) +
  geom_errorbar(aes(x = as.numeric(region), ymin = OR_CI_low, ymax = OR_CI_high),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(region), y = lbl_y, label = p_label, vjust = lbl_vjust),
            size = 4, color = "black") +
  scale_x_discrete() +
  scale_fill_manual(values = cols ) +
  scale_y_continuous(
  breaks = seq(0, max(res1$OR_CI_high[is.finite(res1$OR_CI_high)])+1, by = 0.5),
  limits = c(min(res1$OR_CI_low)*0.7, 3.5)) +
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
  labs(title = "", x = "", y = "OR (Group1-specific vs. remaining OCR-proximal genes)")

########################################group2-specific
library(dplyr)
ST_type=c("NCR","ICR","SMSR","LAR")
res2 <- res_group2 %>% 
  mutate(  
      region = factor(region, levels = ST_type), 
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
pad <- diff(range(res2$OR_CI_low, res2$OR_CI_high)) * 0.01

res2 <- res2 %>%
  mutate(
    #
    lbl_y = if_else(odds_ratio >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(odds_ratio >= 1, 0, 1)
  )
###
cols = c(
  LAR  = "#00BCD4FF",
  SMSR = "#F9A68AFF",
  ICR  = "#5B7FA6FF",
  NCR  = "#A5D6A7FF"
)
p2 <- ggplot(res2, aes(x = region)) +
  geom_rect(aes(xmin = as.numeric(region) - 0.35,
                xmax = as.numeric(region) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = region), alpha = 0.8) +
  geom_errorbar(aes(x = as.numeric(region), ymin = OR_CI_low, ymax = OR_CI_high),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(region), y = lbl_y, label = p_label, vjust = lbl_vjust),
            size = 4, color = "black") +
  scale_x_discrete() +
  scale_fill_manual(values = cols ) +
  scale_y_continuous(
  breaks = seq(0, max(res2$OR_CI_high[is.finite(res2$OR_CI_high)])+1, by = 1),
  limits = c(min(res2$OR_CI_low)*0.7, 3.5)) +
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
  labs(title = "", x = "", y = "OR (Group2-specific vs. remaining OCR-proximal genes)")

#######################
dir.create("/data1/gy/ATAC_for_review/FigureS14I/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS14I/output")
ggsave(p1,
       filename="95sample_IterativeOverlapPeakSet.group1_specific.proximal_gene.perST.enrichment.barplot.pdf",
       width=3,height=5) ##FigureS14I(top)
ggsave(p2,
       filename="95sample_IterativeOverlapPeakSet.group2_specific.proximal_gene.perST.enrichment.barplot.pdf",
       width=3,height=5) ##FigureS14I(bottom)
q()