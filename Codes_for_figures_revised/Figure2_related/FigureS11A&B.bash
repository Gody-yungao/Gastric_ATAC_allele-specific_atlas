##############################
#########FigureS11A&B#########
##############################
mamba activate R_base2 
R
library(data.table)
library(dplyr)
library(GenomicRanges)  

###########################################################
#####1.bulk cluster-specific OCR celltype anno barplot#####FigureS11A
###########################################################
library(ggplot2)  
library(scales)
library(ggpattern)  
OCR_annotated=fread("/data1/gy/ATACseq_RWAS/ATACseq/OCR_celltype_anno/macs2_type_peak_anno/95sample_IterativeOverlapPeakSet.type_anno.final.txt")
##
cluster1_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM.cluster1_specific.limma_result,FDR0.001.txt")
cluster3_specific=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM.cluster3_specific.limma_result,FDR0.001.txt")
OCR_annotated_cluster1_specific=subset(OCR_annotated, OCR %in% cluster1_specific$peakID)
OCR_annotated_cluster3_specific=subset(OCR_annotated, OCR %in% cluster3_specific$peakID)
OCR_annotated_cluster1_nonspecific=subset(OCR_annotated, !(OCR %in% cluster1_specific$peakID))
OCR_annotated_cluster3_nonspecific=subset(OCR_annotated, !(OCR %in% cluster3_specific$peakID))
##
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_celltype_anno")
fwrite(OCR_annotated_cluster1_specific,
       "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_celltype_anno/95sample_IterativeOverlapPeakSet.cluster1_specific.type_anno.final.txt",
       col.names=T,row.names=F,quote=F,sep="\t")
fwrite(OCR_annotated_cluster3_specific,
       "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap/cluster_specific_OCR_celltype_anno/95sample_IterativeOverlapPeakSet.cluster3_specific.type_anno.final.txt",
       col.names=T,row.names=F,quote=F,sep="\t")

#
cell_order <- c('Epithelium','Tcell','Bcell','Myelocyte','Mast','Fibroblasts','ECs')  

############################
####i.cluster1_specific#####
############################
#
cell_counts_cluster1_specific <- OCR_annotated_cluster1_specific[
  !is.na(type),
  .(
    #
    cell_type = factor(unlist(strsplit(gsub(" ", "", type), ",")), levels = cell_order),
    
    #
    is_independent = type_specific != "FALSE"
  ),
  by = .(OCR)
][,
  .(
    count = .N,
    independent_count = sum(is_independent)
  ),
  by = cell_type
][,
  percent := count / nrow(OCR_annotated_cluster1_specific)
][order(match(cell_type, cell_order))]

# 
cell_counts_cluster1_specific[, independent_percent := independent_count / nrow(OCR_annotated_cluster1_specific)]

#
max_count <- max(cell_counts_cluster1_specific$count)  
max_percent <- max(cell_counts_cluster1_specific$percent)  
y2_ratio_cluster1_specific <- max_count / max_percent 

#
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")

##
p1 <- ggplot(na.omit(cell_counts_cluster1_specific), aes(x = cell_type)) +  
  geom_col(  
    aes(y = count, fill = cell_type),  
    width = 0.7,  
    alpha = 0.8,  
    show.legend = FALSE  
  ) +  
  geom_text(  
    aes(
      y = count,  
      label = sprintf("%d\n(%.1f%%)", count, percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_text(  
    aes(
      y = independent_count,  
      label = sprintf("%d\n(%.1f%%)", independent_count, independent_percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_line(
    aes(
      y = independent_percent * y2_ratio_cluster1_specific,
      group = 1,
      color = "Celltype-specific OCR"
    ),
    linewidth = 0.8,
    show.legend = TRUE
  ) +
  geom_point(
    aes(
      y = independent_percent * y2_ratio_cluster1_specific,
      color = "Celltype-specific OCR"
    ),
    size = 2,
    shape = 19,
    show.legend = TRUE
  ) +
  scale_y_continuous(
    name = "Number of Cluster1-specific ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
    expand = expansion(mult = c(0, 0.15)),  
    sec.axis = sec_axis(
      ~ ./y2_ratio_cluster1_specific,  
      name = "Percentage of ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
      labels = scales::label_percent(accuracy = 1),
      breaks = scales::pretty_breaks(n = 5)
    )
  ) +
  scale_fill_manual(
    values = cols, 
    guide = "none"
  ) +
  scale_color_manual(
    name = NULL,  
    values = "#EF6548",
    labels = "Celltype-specific OCR"
  ) +
  labs(x = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    plot.margin = margin(10, 15, 10, 15),
    legend.position = c(1, 1),
    legend.justification = c(1, 1)
  )

############################
####ii.cluster3_specific#####
############################
#
cell_counts_cluster3_specific <- OCR_annotated_cluster3_specific[
  !is.na(type),
  .(
    #
    cell_type = factor(unlist(strsplit(gsub(" ", "", type), ",")), levels = cell_order),
    
    #
    is_independent = type_specific != "FALSE"
  ),
  by = .(OCR)
][,
  .(
    count = .N,
    independent_count = sum(is_independent)
  ),
  by = cell_type
][,
  percent := count / nrow(OCR_annotated_cluster3_specific)
][order(match(cell_type, cell_order))]

#
cell_counts_cluster3_specific[, independent_percent := independent_count / nrow(OCR_annotated_cluster3_specific)]

#
max_count <- max(cell_counts_cluster3_specific$count)  
max_percent <- max(cell_counts_cluster3_specific$percent)  
y2_ratio_cluster3_specific <- max_count / max_percent

#
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")
		 
##
p2 <- ggplot(na.omit(cell_counts_cluster3_specific), aes(x = cell_type)) +  
  geom_col(  
    aes(y = count, fill = cell_type),  
    width = 0.7,  
    alpha = 0.8,  
    show.legend = FALSE  
  ) +  
  geom_text(  
    aes(
      y = count,  
      label = sprintf("%d\n(%.1f%%)", count, percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_text(  
    aes(
      y = independent_count,  
      label = sprintf("%d\n(%.1f%%)", independent_count, independent_percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_line(
    aes(
      y = independent_percent * y2_ratio_cluster3_specific,
      group = 1,
      color = "Celltype-specific OCR"
    ),
    linewidth = 0.8,
    show.legend = TRUE
  ) +
  geom_point(
    aes(
      y = independent_percent * y2_ratio_cluster3_specific,
      color = "Celltype-specific OCR"
    ),
    size = 2,
    shape = 19,
    show.legend = TRUE
  ) +
  scale_y_continuous(
    name = "Number of Cluster3-specific ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
    expand = expansion(mult = c(0, 0.15)),  
    sec.axis = sec_axis(
      ~ ./y2_ratio_cluster3_specific,  
      name = "Percentage of ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
      labels = scales::label_percent(accuracy = 1),
      breaks = scales::pretty_breaks(n = 5)
    )
  ) +
  scale_fill_manual(
    values = cols, 
    guide = "none"
  ) +
  scale_color_manual(
    name = NULL,  
    values = "#EF6548",
    labels = "Celltype-specific OCR"
  ) +
  labs(x = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    plot.margin = margin(10, 15, 10, 15),
    legend.position = c(1, 1),
    legend.justification = c(1, 1)
  )

#################################
####iii.cluster1_nonspecific#####
#################################
cell_counts_cluster1_nonspecific <- OCR_annotated_cluster1_nonspecific[
  !is.na(type),
  .(
    #
    cell_type = factor(unlist(strsplit(gsub(" ", "", type), ",")), levels = cell_order),
    
    #
    is_independent = type_specific != "FALSE"
  ),
  by = .(OCR)
][,
  .(
    count = .N,
    independent_count = sum(is_independent)
  ),
  by = cell_type
][,
  percent := count / nrow(OCR_annotated_cluster1_nonspecific)       # OCR百分比
][order(match(cell_type, cell_order))]

#
cell_counts_cluster1_nonspecific[, independent_percent := independent_count / nrow(OCR_annotated_cluster1_nonspecific)]

#
max_count <- max(cell_counts_cluster1_nonspecific$count)  
max_percent <- max(cell_counts_cluster1_nonspecific$percent)  
y2_ratio_cluster1_nonspecific <- max_count / max_percent  # 动态比例系数  

#
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")

#
p3 <- ggplot(na.omit(cell_counts_cluster1_nonspecific), aes(x = cell_type)) +  
  geom_col(  
    aes(y = count, fill = cell_type),  
    width = 0.7,  
    alpha = 0.8,  
    show.legend = FALSE  
  ) +  
  geom_text(  
    aes(
      y = count,  
      label = sprintf("%d\n(%.1f%%)", count, percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_text(  
    aes(
      y = independent_count,  
      label = sprintf("%d\n(%.1f%%)", independent_count, independent_percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_line(
    aes(
      y = independent_percent * y2_ratio_cluster1_nonspecific,
      group = 1,
      color = "Celltype-specific OCR"
    ),
    linewidth = 0.8,
    show.legend = TRUE
  ) +
  geom_point(
    aes(
      y = independent_percent * y2_ratio_cluster1_nonspecific,
      color = "Celltype-specific OCR"
    ),
    size = 2,
    shape = 19,
    show.legend = TRUE
  ) +
  scale_y_continuous(
    name = "Number of Cluster1-nonspecific ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
    expand = expansion(mult = c(0, 0.15)),  
    sec.axis = sec_axis(
      ~ ./y2_ratio_cluster1_nonspecific,  
      name = "Percentage of ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
      labels = scales::label_percent(accuracy = 1),
      breaks = scales::pretty_breaks(n = 5)
    )
  ) +
  scale_fill_manual(
    values = cols, 
    guide = "none"
  ) +
  scale_color_manual(
    name = NULL,  
    values = "#EF6548",
    labels = "Celltype-specific OCR"
  ) +
  labs(x = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    plot.margin = margin(10, 15, 10, 15),
    legend.position = c(1, 1),
    legend.justification = c(1, 1)
  )

################################
####iv.cluster3_nonspecific#####
################################
cell_counts_cluster3_nonspecific <- OCR_annotated_cluster3_nonspecific[
  !is.na(type),
  .(
    #
    cell_type = factor(unlist(strsplit(gsub(" ", "", type), ",")), levels = cell_order),
    
    #
    is_independent = type_specific != "FALSE"
  ),
  by = .(OCR)
][,
  .(
    count = .N,
    independent_count = sum(is_independent)
  ),
  by = cell_type
][,
  percent := count / nrow(OCR_annotated_cluster3_nonspecific)
][order(match(cell_type, cell_order))]

#
cell_counts_cluster3_nonspecific[, independent_percent := independent_count / nrow(OCR_annotated_cluster3_nonspecific)]

#
max_count <- max(cell_counts_cluster3_nonspecific$count)  
max_percent <- max(cell_counts_cluster3_nonspecific$percent)  
y2_ratio_cluster3_nonspecific <- max_count / max_percent

#
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")

#
p4 <- ggplot(na.omit(cell_counts_cluster3_nonspecific), aes(x = cell_type)) +  
  geom_col(  
    aes(y = count, fill = cell_type),  
    width = 0.7,  
    alpha = 0.8,  
    show.legend = FALSE  
  ) +  
  geom_text(  
    aes(
      y = count,  
      label = sprintf("%d\n(%.1f%%)", count, percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_text(  
    aes(
      y = independent_count,  
      label = sprintf("%d\n(%.1f%%)", independent_count, independent_percent*100)  
    ),
    vjust = -0.6, size = 2.8, color = "black", lineheight = 0.8   
  ) +
  geom_line(
    aes(
      y = independent_percent * y2_ratio_cluster3_nonspecific,
      group = 1,
      color = "Celltype-specific OCR"
    ),
    linewidth = 0.8,
    show.legend = TRUE
  ) +
  geom_point(
    aes(
      y = independent_percent * y2_ratio_cluster3_nonspecific,
      color = "Celltype-specific OCR"
    ),
    size = 2,
    shape = 19,
    show.legend = TRUE
  ) +
  scale_y_continuous(
    name = "Number of Cluster3-nonspecific ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
    expand = expansion(mult = c(0, 0.15)),  
    sec.axis = sec_axis(
      ~ ./y2_ratio_cluster3_nonspecific,  
      name = "Percentage of ATAC-seq OCRs overlapped with\nOCRs of major cell type from scATAC-seq",  
      labels = scales::label_percent(accuracy = 1),
      breaks = scales::pretty_breaks(n = 5)
    )
  ) +
  scale_fill_manual(
    values = cols, 
    guide = "none"
  ) +
  scale_color_manual(
    name = NULL,  
    values = "#EF6548",
    labels = "Celltype-specific OCR"
  ) +
  labs(x = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    plot.margin = margin(10, 15, 10, 15),
    legend.position = c(1, 1),
    legend.justification = c(1, 1)
  )

#######################
library(patchwork)
#
combined_all <- (p1 | p2) / (p3 | p4) +
  plot_layout(widths = c(1, 1), heights = c(1, 1))

##
dir.create("/data1/gy/ATAC_for_review/FigureS11A&B/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS11A&B/output")
ggsave(combined_all,
       filename="95sample_IterativeOverlapPeakSet.cluster1_specific.cluster3_specific.type_anno.pertype.barplot.pdf",
       width=12,height=9) ##FigureS11A


######################################################################
#####2.bulk cluster-specific OCR celltype anno enrichment barplot#####FigureS11B
######################################################################
library(dplyr)
library(tidyr)
############################
####i.cluster1_specific#####
############################
total_specific <- nrow(OCR_annotated_cluster1_specific)
total_nonspecific <- nrow(OCR_annotated_cluster1_nonspecific)

spec <- cell_counts_cluster1_specific %>%
  select(cell_type, count) %>%
  mutate(cell_type = as.character(cell_type))

bg <- cell_counts_cluster1_nonspecific %>%
  select(cell_type, count) %>%
  mutate(cell_type = as.character(cell_type))

merged <- full_join(spec, bg, by = "cell_type", suffix = c("_spec", "_bg")) %>%
  mutate(
    count_spec = replace_na(count_spec, 0),
    count_bg = replace_na(count_bg, 0)
  )

#
merged2 <- merged %>% filter(cell_type != "<NA>")

n <- nrow(merged2)
OR <- rep(NA_real_, n)
OR_CI_low <- rep(NA_real_, n)
OR_CI_high <- rep(NA_real_, n)
p_value <- rep(NA_real_, n)

for(i in seq_len(n)) {
  a <- merged2$count_spec[i]
  b <- total_specific - a
  c <- merged2$count_bg[i]
  d <- total_nonspecific - c

  m <- matrix(c(a, b, c, d), nrow = 2)

  ft <- fisher.test(
    m,
    conf.int = TRUE,
    alternative = "two.sided"
  )

  OR[i] <- unname(ft$estimate)
  OR_CI_low[i] <- ft$conf.int[1]
  OR_CI_high[i] <- ft$conf.int[2]
  p_value[i] <- ft$p.value
}

res1 <- merged2 %>%
  mutate(
    OR = OR,
    OR_CI_low = OR_CI_low,
    OR_CI_high = OR_CI_high,
    p_value = p_value
  )
res1 <- res1 %>% 
  mutate(  
      cell_type = factor(cell_type, levels = cell_type), 
      bar_start = ifelse(OR >= 1, 1, OR),  
      bar_end = ifelse(OR>= 1,OR, 1),  
      Direction = ifelse(OR >= 1, "Above", "Below"),
      p_label = dplyr::case_when(
      p_value < 1e-3 ~ "***",
      p_value < 1e-2 ~ "**",
      p_value < 5e-2 ~ "*",
      TRUE           ~ "ns")
  )

#
pad <- diff(range(res1$OR_CI_low, res1$OR_CI_high)) * 0.03

res1 <- res1 %>%
  mutate(
    #
    lbl_y = if_else(OR >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(OR >= 1, 0, 1)
  )
###
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")
p1 <- ggplot(res1, aes(x = cell_type)) +
  geom_rect(aes(xmin = as.numeric(cell_type) - 0.35,
                xmax = as.numeric(cell_type) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = cell_type), alpha = 0.8) +
  geom_errorbar(aes(x = as.numeric(cell_type), ymin = OR_CI_low, ymax = OR_CI_high),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(cell_type), y = lbl_y, label = p_label, vjust = lbl_vjust),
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
  labs(title = "", x = "Cluster1-specific OCRs overlapped with OCRs of major cell type from scATAC-seq", y = "OR (compared with non-Cluster1-specific OCRs)")

############################
####ii.cluster3_specific#####
############################
total_specific <- nrow(OCR_annotated_cluster3_specific)
total_nonspecific <- nrow(OCR_annotated_cluster3_nonspecific)

spec <- cell_counts_cluster3_specific %>%
  select(cell_type, count) %>%
  mutate(cell_type = as.character(cell_type))

bg <- cell_counts_cluster3_nonspecific %>%
  select(cell_type, count) %>%
  mutate(cell_type = as.character(cell_type))

merged <- full_join(spec, bg, by = "cell_type", suffix = c("_spec", "_bg")) %>%
  mutate(
    count_spec = replace_na(count_spec, 0),
    count_bg = replace_na(count_bg, 0)
  )

#
merged2 <- merged %>% filter(cell_type != "<NA>")

n <- nrow(merged2)
OR <- rep(NA_real_, n)
OR_CI_low <- rep(NA_real_, n)
OR_CI_high <- rep(NA_real_, n)
p_value <- rep(NA_real_, n)

for(i in seq_len(n)) {
  a <- merged2$count_spec[i]
  b <- total_specific - a
  c <- merged2$count_bg[i]
  d <- total_nonspecific - c

  m <- matrix(c(a, b, c, d), nrow = 2)

  ft <- fisher.test(
    m,
    conf.int = TRUE,
    alternative = "two.sided"
  )

  OR[i] <- unname(ft$estimate)
  OR_CI_low[i] <- ft$conf.int[1]
  OR_CI_high[i] <- ft$conf.int[2]
  p_value[i] <- ft$p.value
}

res2 <- merged2 %>%
  mutate(
    OR = OR,
    OR_CI_low = OR_CI_low,
    OR_CI_high = OR_CI_high,
    p_value = p_value
  )
res2 <- res2 %>% 
  mutate(  
      cell_type = factor(cell_type, levels = cell_type), 
      bar_start = ifelse(OR >= 1, 1, OR),  
      bar_end = ifelse(OR>= 1,OR, 1),  
      Direction = ifelse(OR >= 1, "Above", "Below"),
      p_label = dplyr::case_when(
      p_value < 1e-3 ~ "***",
      p_value < 1e-2 ~ "**",
      p_value < 5e-2 ~ "*",
      TRUE           ~ "ns")
  )

#
pad <- diff(range(1, res2$OR_CI_high)) * 0.03

res2 <- res2 %>%
  mutate(
    #
    lbl_y = if_else(OR >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(OR >= 1, 0, 1)
  )
###
cols = c(Epithelium = "#3182BDFF",Tcell = "#FDAE6BFF",Bcell = "#31A354FF",Myelocyte = "#756BB1FF",
         Mast = "#6BAED6FF",Fibroblasts = "#FD8D3CFF",ECs = "#74C476FF")
p2 <- ggplot(res2, aes(x = cell_type)) +
  geom_rect(aes(xmin = as.numeric(cell_type) - 0.35,
                xmax = as.numeric(cell_type) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = cell_type), alpha = 0.8) +
  geom_errorbar(aes(x = as.numeric(cell_type), ymin = OR_CI_low, ymax = OR_CI_high),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(cell_type), y = lbl_y, label = p_label, vjust = lbl_vjust),
            size = 4, color = "black") +
  scale_x_discrete() + 
  scale_fill_manual(values = cols ) +
  scale_y_continuous(
  breaks = seq(0.5, max(res2$OR_CI_high)+1, by = 4),
  limits = c(1*0.7, max(res2$OR_CI_high)+1)) + 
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
  labs(title = "", x = "Cluster3-specific OCRs overlapped with OCRs of major cell type from scATAC-seq", y = "OR (compared with non-Cluster3-specific OCRs)")

#######################
library(patchwork)
#
combined_all <- (p1 | p2) + plot_layout(widths = c(1, 1))
##
setwd("/data1/gy/ATAC_for_review/FigureS11A&B/output")
ggsave(combined_all,
       filename="95sample_IterativeOverlapPeakSet.cluster1_specific.cluster3_specific.type_anno.pertype.enrichment.barplot.pdf",
       width=8,height=5) ##FigureS11B
q()

