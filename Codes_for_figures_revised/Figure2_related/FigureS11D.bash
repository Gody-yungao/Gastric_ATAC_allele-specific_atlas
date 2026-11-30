####################
#####FigureS11D#####
####################
###############################################################
###1.Average expression matrix of four ST regions by section###
###############################################################
conda activate /home/data/private/miniconda3/envs/scATACseq_Signac1.9.0_final
R
setwd("/home/data/private/Spatial_Transcriptomics/GSE270678_GC_rds")
set.seed(123456)
library(Signac)
library(Seurat)
library(GenomeInfoDb)
library(EnsDb.Hsapiens.v75)
library(BSgenome.Hsapiens.UCSC.hg19) ##hg19
library(ggplot2)
library(dplyr)
library(stringr)
library(rlang)
library(tidyr)
library(purrr)
library(tidyverse)
library(GenomicRanges)
library(IRanges)
library(ggpubr)
library(patchwork)
library(data.table)
library(biovizBase)
##
st_merged=readRDS("st_merged.rds")
##
st_merged$major_four_clusters <- factor(
  st_merged$major_four_clusters,
  levels = c("cancer-region-2","cancer-region-1","smooth-muscle","tls"),
  labels = c("NCR","ICR","SMSR","LAR")
)
##
table(st_merged$major_four_clusters, st_merged$orig.ident)
#      D01T2_1 D01T3_1 D02T1_1 D02T2_1 D03T2_1 D03T3_1 D07T2_1 D09T2_1 D09T3_1
# NCR      104     363     457     528     458     437     136     336     744
# ICR      804     454     217     380     480     606     965     394     672
# SMSR     502     489     943     338    1286     959      50     367     356
# LAR       26      57       0      71      75     219       0      90     155
#      D10T2_1 D11T1_1 D11T2_1 D12T1_1 D12T2_1 D15T2_1 D15T3_1 D16T1_1 D16T2_1
# NCR     1022     384     320      68      34     181     112     574     500
# ICR      669    1113    1095    1166     719    1664    1666     363     384
# SMSR     700     105     190     207     355     325       0     419     425
# LAR      123     106     124       0       0      39      28       0     114
#      D18T2_1 D20T1_1 D20T2_1 D21T2_1 D21T3_1 D22T2_1 D23T2_1 D24T2_1 D24T3_1
# NCR     2070     292     602     326     283      87    1293    1521    1274
# ICR      787     196     391    1107     279     991     292    1081     238
# SMSR      72     447     937     374     197     470       0     885     596
# LAR      232      20      45     133      34       0     197      68      41
#      D26T1_1 D26T2_1 D26T3_1 D27T1_1 D27T3_1 D28T2_1
# NCR      784     933     496     831     511     502
# ICR      964    1118     867      89     495     726
# SMSR    1600     597     824     215     875     230
# LAR       97     182      66     222     141       0

####mean exp per section
library(tidyverse)
#
expr_data <- as.data.frame(
  t(as.matrix(st_merged@assays$SCT@data))
)
#
expr_data$orig.ident <- st_merged$orig.ident
expr_data$major_four_clusters <- st_merged$major_four_clusters
#
expr_matrix <- expr_data %>%
  group_by(orig.ident, major_four_clusters) %>%
  summarise(across(everything(), mean, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(group_id = paste(orig.ident, major_four_clusters, sep = ".")) %>%
  column_to_rownames("group_id") %>%
  select(-orig.ident, -major_four_clusters)
#
fwrite(cbind("ID"=rownames(expr_matrix),expr_matrix),"GSE270678_GC.st_merged.mean_per_tissue.exp.txt",col.names=T,row.names=F,quote=F,sep="\t")
q()

#################################################################
###2.Section-level pairwise Wilcoxon tests across four regions###
#################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(tidyr)
library(dplyr)
library(data.table)
##
ST_exp=read.delim("/data1/gy/ST/GSE270678_GC/GSE270678_GC.st_merged.mean_per_tissue.exp.txt",row.names=1)

#
rowinfo <- data.frame(
  group_id = rownames(ST_exp),
  stringsAsFactors = FALSE
)

#
rowinfo <- rowinfo %>%
  separate(group_id, into = c("sample", "cluster"), sep = "\\.", remove = FALSE)
clusters <- unique(rowinfo$cluster)
#
table(rowinfo$cluster)
# ICR  LAR  NCR SMSR 
#  33   26   33   31


#
run_target_vs_other_allgenes <- function(target_cluster, other_cluster, ST_exp, rowinfo, pseudocount = 1e-6) {
  group_label <- ifelse(rowinfo$cluster == target_cluster, 1, 
                      ifelse(rowinfo$cluster == other_cluster, 0, NA))

  expr_mat <- ST_exp
  genes <- colnames(expr_mat)
  n_genes <- length(genes)

  log2FC <- numeric(n_genes)
  pvalue <- numeric(n_genes)
  mean_other <- numeric(n_genes)

  for (i in seq_len(n_genes)) {
    expr_vector <- expr_mat[, i]

    expr_target <- expr_vector[group_label == 1]
    expr_other  <- expr_vector[group_label == 0]

    mean_t <- mean(expr_target, na.rm = TRUE)
    mean_o <- mean(expr_other, na.rm = TRUE)

    mean_other[i] <- mean_o
    log2FC[i] <- log2((mean_t + pseudocount) / (mean_o + pseudocount))

    if (length(expr_target) > 1 && length(expr_other) > 1) {
      w_test <- suppressWarnings(wilcox.test(expr_target, expr_other, alternative = "two.sided"))
      pvalue[i] <- w_test$p.value
    } else {
      pvalue[i] <- NA_real_
    }
  }

  FDR <- p.adjust(pvalue, method = "BH")

  df <- data.frame(
    gene = genes,
    log2FC = log2FC,
    Pvalue = pvalue,
    FDR = FDR,
    mean_other = mean_other,
    stringsAsFactors = FALSE
  )

  df
}

#
setwd("/data1/gy/ST/GSE270678_GC")
if (!exists("dir.create")) stop("dir.create not available")
dir.create("pairwise_matrices", showWarnings = FALSE)

all_targets <- clusters

for (target_cluster in all_targets) {
  other_clusters <- setdiff(clusters, target_cluster)

  message("\n===== Building matrix for target: ", target_cluster, " =====")

  base_genes <- colnames(ST_exp)
  out <- data.frame(gene = base_genes, stringsAsFactors = FALSE)

  #
  group_label_target <- ifelse(rowinfo$cluster == target_cluster, 1, 0)
  mean_target_vec <- sapply(base_genes, function(g) {
    mean(ST_exp[group_label_target == 1, g, drop = TRUE], na.rm = TRUE)
  })
  out[["mean_target"]] <- mean_target_vec

  for (other_cluster in other_clusters) {
    res <- run_target_vs_other_allgenes(target_cluster, other_cluster, ST_exp, rowinfo)
    suffix <- paste0("vs.", other_cluster)

    out[[paste0("log2FC.", suffix)]] <- res$log2FC
    out[[paste0("Pvalue.", suffix)]] <- res$Pvalue
    out[[paste0("FDR.", suffix)]] <- res$FDR
    out[[paste0("mean_other.", suffix)]] <- res$mean_other
  }

  out_fn <- file.path("pairwise_matrices", paste0(target_cluster, "_pairwise_matrix.wilcox.diff_result.csv"))
  write.csv(out, out_fn, row.names = FALSE)
  message("Saved: ", out_fn)

  assign(paste0("matrix_", target_cluster), out, envir = .GlobalEnv)
}
q()

#####################################################################################
###3.Enrichment of cluster-specific proximal gene in ST-region high expressed gene###
#####################################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
##
anno=fread("/data1/gy/ATACseq_RWAS/ATACseq/macs2/iterative_peak_filtering/7.combined_extend_peak_501bp_rmBlacklist_Iteratively_filter_Nomarlized_Iteratively_filter_2rep_SPM4/95sample/95sample_IterativeOverlapPeakSet.UCSC_hg19_known_gene.anno_by_chipseeker.with_symbol.txt")
##
cluster1_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM.cluster1_specific.limma_result,FDR0.001.txt")
cluster3_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM.cluster3_specific.limma_result,FDR0.001.txt")
cluster1_specific_anno=subset(anno, V4 %in% cluster1_specific$peakID)
cluster3_specific_anno=subset(anno, V4 %in% cluster3_specific$peakID)
cluster1_specific_anno_symbols <- unique(cluster1_specific_anno$SYMBOL)
cluster3_specific_anno_symbols <- unique(cluster3_specific_anno$SYMBOL)
all_anno_symbols <- unique(anno$SYMBOL)
length(cluster1_specific_anno_symbols)
#[1] 3591
length(cluster3_specific_anno_symbols)
#[1] 4498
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
  cluster1 = unique(all_anno_symbols),
  cluster3 = unique(all_anno_symbols)
)

query_list <- list(
  cluster1 = unique(cluster1_specific_anno_symbols),
  cluster3 = unique(cluster3_specific_anno_symbols)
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
fwrite(res_cluster1,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.cluster1_specific.proximal_gene.perST.enrichment_result.txt",
       col.names=T,row.names=F,sep="\t",quote=F)
fwrite(res_cluster3,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_proximal_gene_anno/95sample_IterativeOverlapPeakSet.cluster3_specific.proximal_gene.perST.enrichment_result.txt",
       col.names=T,row.names=F,sep="\t",quote=F)

#############################################################
########################################cluster1-specific
library(dplyr)
ST_type=c("NCR","ICR","SMSR","LAR")
res1 <- res_cluster1 %>% 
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
  limits = c(min(res1$OR_CI_low)*0.7, 5)) +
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
ST_type=c("NCR","ICR","SMSR","LAR")
res2 <- res_cluster3 %>% 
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
  limits = c(min(res2$OR_CI_low)*0.7, 3)) +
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

#######################
dir.create("/data1/gy/ATAC_for_review/FigureS11D/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS11D/output")
ggsave(p1,
       filename="95sample_IterativeOverlapPeakSet.cluster1_specific.proximal_gene.perST.enrichment.barplot.pdf",
       width=3,height=5) ##FigureS11D(top)
ggsave(p2,
       filename="95sample_IterativeOverlapPeakSet.cluster3_specific.proximal_gene.perST.enrichment.barplot.pdf",
       width=3,height=5) ##FigureS11D(bottom)
q()
q()