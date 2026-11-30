##################
#####Figure3F#####
##################
mkdir -p /data1/gy/ATAC_for_review/Figure3F/output/group1/homer_output
mkdir -p /data1/gy/ATAC_for_review/Figure3F/output/group2/homer_output
########################################
#######i.group1-specific TF(homer)######
########################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
data=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.txt")
#
bed_data <- data.frame(  
  chrom = sub(":.*", "", data$peakID),
  start = as.numeric(sub(".*:(\\d+)-.*", "\\1", data$peakID))-1,
  end = as.numeric(sub(".*-(\\d+)", "\\1", data$peakID)),
  name = data$peakID
)  
#
bed_data_sorted <- bed_data[order(bed_data$chrom, bed_data$start), ]  
#
write.table(bed_data_sorted, "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group1/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.bed", 
            sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)  
all_OCR=fread("/data1/gy/ATACseq_RWAS/ATACseq/macs2/iterative_peak_filtering/7.combined_extend_peak_501bp_rmBlacklist_Iteratively_filter_Nomarlized_Iteratively_filter_2rep_SPM4/95sample/95sample_IterativeOverlapPeakSet.sort.bed")
all_OCR$V4=paste0(all_OCR$V1,":",all_OCR$V2+1,"-",all_OCR$V3)
bg_OCR=subset(all_OCR,!(V4 %in% bed_data_sorted$name))
write.table(bg_OCR[,1:4], "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group1/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.bg.bed", 
            sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)  
q()

###########
cd /Public/gaoyun/software/homer 
#perl configureHomer.pl -install hg19
export PATH=$PATH:/Public/gaoyun/software/homer/bin/  
cd /data1/gy/ATAC_for_review/Figure3F/output/group1/homer_output
findMotifsGenome.pl \
/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group1/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.bed \
hg19 \
./ \
-bg /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group1/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.bg.bed \
-size given -p 15 -mask \
-preparsedDir ./ 

#########################################
#######ii.group2-specific TF(homer)######Figure3F
#########################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
data=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.txt")
#
bed_data <- data.frame(  
  chrom = sub(":.*", "", data$peakID),
  start = as.numeric(sub(".*:(\\d+)-.*", "\\1", data$peakID))-1,
  end = as.numeric(sub(".*-(\\d+)", "\\1", data$peakID)),
  name = data$peakID
)  
#
bed_data_sorted <- bed_data[order(bed_data$chrom, bed_data$start), ]  
#
write.table(bed_data_sorted, "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group2/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.bed", 
            sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)  
all_OCR=fread("/data1/gy/ATACseq_RWAS/ATACseq/macs2/iterative_peak_filtering/7.combined_extend_peak_501bp_rmBlacklist_Iteratively_filter_Nomarlized_Iteratively_filter_2rep_SPM4/95sample/95sample_IterativeOverlapPeakSet.sort.bed")
all_OCR$V4=paste0(all_OCR$V1,":",all_OCR$V2+1,"-",all_OCR$V3)
bg_OCR=subset(all_OCR,!(V4 %in% bed_data_sorted$name))
write.table(bg_OCR[,1:4], "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group2/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.bg.bed", 
            sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)  
q()

###########
cd /Public/gaoyun/software/homer 
#perl configureHomer.pl -install hg19
export PATH=$PATH:/Public/gaoyun/software/homer/bin/  
cd /data1/gy/ATAC_for_review/Figure3F/output/group2/homer_output
findMotifsGenome.pl \
/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group2/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.bed \
hg19 \
./ \
-bg /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/group_specific_TF/group2/homer_input/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.bg.bed \
-size given -p 15 -mask \
-preparsedDir ./ 


