###########################################
################Figure3E###################
###########################################
##########################
###### 1.TMM matrix ######
##########################
mkdir -p /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_file
###############
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(limma)
library(ComplexHeatmap)
library(dplyr)
library(preprocessCore)
#
TMM=read.delim("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.log2TMM.adjust_inferred_celltype_proportion",row.names=1,header=T) ##Residual after adjustment for cellular composition
TMM=as.matrix(TMM[,-c(1:5)])
TMM_trans=as.data.frame(t(TMM))
baseline=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.baseline.csv")
TMM_trans$group <- baseline$Group 

################################################
###### 2.mean & se per OCR in each cluster ######
################################################
##
group_stats <- TMM_trans %>%  
  group_by(group) %>%  
  summarise(across(everything(), list(mean = mean, sd = sd), .names = "{.col}_{.fn}")) 
fwrite(group_stats,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_file/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion_mean_sd.intra_cluster.txt",col.names=T,row.names=F,quote=F,sep="\t")
##
peak_num=(ncol(group_stats)-1)/2
peak_num
#[1] 109187

#############################
###### 3.binary matrix ######
#############################
binary_matrix <- list()
##
for (i in 1:peak_num) {  
    #
    group_stats_sub = group_stats[, c(1, 2 * i, 2 * i + 1)]  
    
    #
    peak_id <- sub("_mean$", "", names(group_stats_sub)[2])  
    
    #
    sorted_group_stats_sub <- group_stats_sub %>%  
        arrange(.[[2]])

    #
    break_point <- NA  
  
    #
    for (k in 1:(nrow(sorted_group_stats_sub) - 1)) {  
      #
      max_mean_sd <- max(sorted_group_stats_sub[1:k, 2] + sorted_group_stats_sub[1:k, 3])  
      
      #
      if (sorted_group_stats_sub[k + 1, 2] > max_mean_sd) {  
        break_point <- k + 1  
        break  
      }  
    }  

    #
    if (!is.na(break_point)) {   
        sorted_group_stats_sub[, peak_id] = c(rep("0", break_point - 1), rep("1", nrow(sorted_group_stats_sub) - break_point + 1))  
        binary_matrix[[i]] = sorted_group_stats_sub[, c(1, which(names(sorted_group_stats_sub) == peak_id))]  
    }  
}  

######################################
library(purrr)  
#
filtered_binary_matrix <- binary_matrix[!sapply(binary_matrix, is.null)]  
#
sorted_filtered_binary_matrix <- lapply(filtered_binary_matrix, function(tibble) {  
    tibble %>%  
        arrange(group)
})  
#
cluster_column <- sorted_filtered_binary_matrix[[1]]$group
#
second_columns <- lapply(sorted_filtered_binary_matrix, function(tibble) {  
    tibble[, 2, drop = FALSE]
})  
#
combined_second_columns <- do.call(cbind, second_columns)  
#
final_binary_matrix <- data.frame(cluster = cluster_column, combined_second_columns)
#
colnames(final_binary_matrix)[-1] <- sub("\\.", ":", colnames(final_binary_matrix)[-1])  # 第一个 . 替换为 :  
colnames(final_binary_matrix)[-1] <- sub("\\.", "-", colnames(final_binary_matrix)[-1])  # 第二个 . 替换为 - 
##
dim(final_binary_matrix)
#[1]    2 4254
fwrite(final_binary_matrix,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_file/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.binary_matrix.txt",col.names=T,row.names=F,quote=F,sep="\t")

#######################################
#
final_binary_matrix[-1] <- apply(final_binary_matrix[-1], 2, as.numeric)  
#
column_sums <- colSums(final_binary_matrix[, -1], na.rm = TRUE)  
#
columns_to_keep <- names(column_sums[column_sums == 1])  
#
final_filtered_binary_matrix <- final_binary_matrix[, c("cluster", columns_to_keep)] 
dim(final_filtered_binary_matrix)
#[1]     3 4254
fwrite(final_filtered_binary_matrix,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_file/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.binary_matrix.single_cluster_specific.txt",col.names=T,row.names=F,quote=F,sep="\t")

######################
#######4.limma########
######################
####################################final_filtered_binary_matrix
final_filtered_binary_matrix=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_file/95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.binary_matrix.single_cluster_specific.txt")

#
group1_row <- final_filtered_binary_matrix[final_filtered_binary_matrix$cluster == "Group1", ]   
group2_row <- final_filtered_binary_matrix[final_filtered_binary_matrix$cluster == "Group2", ]  
#
group1_peaks <- colnames(group1_row)[group1_row == 1]  
group2_peaks <- colnames(group2_row)[group2_row == 1]

###################################=
TMM_log2=read.delim("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.log2TMM.adjust_inferred_celltype_proportion",row.names=1,header=T)
TMM_log2_mat=TMM_log2[,-c(1:5)]
##
TMM_log2_mat_norm=t(normalize.quantiles(t(TMM_log2_mat))) 
rownames(TMM_log2_mat_norm)=rownames(TMM_log2_mat)
colnames(TMM_log2_mat_norm)=colnames(TMM_log2_mat)
#
group1_TMM_log2_mat_norm=TMM_log2_mat[rownames(TMM_log2_mat_norm)%in%group1_peaks,]
group2_TMM_log2_mat_norm=TMM_log2_mat[rownames(TMM_log2_mat_norm)%in%group2_peaks,]

##################################=
baseline=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.baseline.csv",row.names=1)
##
identical(rownames(baseline), colnames(TMM_log2_mat_norm)) 
#[1] TRUE
# Group1_binary
baseline$Group1_binary <- ifelse(baseline$Group == "Group1", "Yes", "No")  
# Group2_binary
baseline$Group2_binary <- ifelse(baseline$Group == "Group2", "Yes", "No")  

#
group1_design <- model.matrix(~ 0 + factor(baseline$Group1_binary))
group2_design <- model.matrix(~ 0 + factor(baseline$Group2_binary))
colnames(group1_design) = levels(factor(baseline$Group1_binary))
colnames(group2_design) = levels(factor(baseline$Group2_binary))
rownames(group1_design) = colnames(group1_TMM_log2_mat_norm)
rownames(group2_design) = colnames(group2_TMM_log2_mat_norm)

##################################
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma")
setwd("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma")
###############group1
group1_fit <- lmFit(group1_TMM_log2_mat_norm, group1_design)
group1_contrast <- makeContrasts('Yes-No', levels = group1_design)
group1_contrast
group1_fit2 <- contrasts.fit(group1_fit, group1_contrast)
group1_fit2 <- eBayes(group1_fit2)
qqt(group1_fit2$t, df=group1_fit2$df.prior+group1_fit2$df.residual, pch=16, cex=0.2)
group1_results <- topTable(group1_fit2, coef = 1, number = Inf, adjust.method = "BH")
fwrite(cbind(peakID=rownames(group1_results),group1_results),"95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.txt",sep="\t",row.names=F,col.names=T,quote=F)
group1_results_FDR0.001=subset(group1_results,adj.P.Val<0.001)
dim(group1_results_FDR0.001)
#[1] 2865    6
fwrite(cbind(peakID=rownames(group1_results_FDR0.001),group1_results_FDR0.001),"95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.txt",sep="\t",row.names=F,col.names=T,quote=F)
###############group2
group2_fit <- lmFit(group2_TMM_log2_mat_norm, group2_design)
group2_contrast <- makeContrasts('Yes-No', levels = group2_design)
group2_contrast
group2_fit2 <- contrasts.fit(group2_fit, group2_contrast)
group2_fit2 <- eBayes(group2_fit2)
qqt(group2_fit2$t, df=group2_fit2$df.prior+group2_fit2$df.residual, pch=16, cex=0.2)
group2_results <- topTable(group2_fit2, coef = 1, number = Inf, adjust.method = "BH")
fwrite(cbind(peakID=rownames(group2_results),group2_results),"95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.txt",sep="\t",row.names=F,col.names=T,quote=F)
group2_results_FDR0.001=subset(group2_results,adj.P.Val<0.001)
dim(group2_results_FDR0.001)
#[1] 1388    6
fwrite(cbind(peakID=rownames(group2_results_FDR0.001),group2_results_FDR0.001),"95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.txt",sep="\t",row.names=F,col.names=T,quote=F)
q()

##################################################################
#######5.distal binarization group-specific peak heatmap########
##################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(ComplexHeatmap)
library(data.table)
setwd("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_distal_heatmap_adjust_cell_proportion/cluster_binary_limma")
#########################################################baseline处理
annCol=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.matrix.csv",row.names=1)
baseline_final = read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.baseline.csv", row.names = 1)  
baseline_final = baseline_final[rownames(annCol),,drop=F]
baseline_final=baseline_final[,c(3,2,5:9,20)]
baseline_final$age_group <- factor(baseline_final$age_group, levels = c("40-49", "50-59", "60-69"))  
baseline_final$sex <- factor(baseline_final$sex, levels = c("Male", "Female"))  
baseline_final$Gastric_lesion_status <- factor(baseline_final$Gastric_lesion_status, levels = c("SG", "AG", "IM"))  
baseline_final$HP_C14 <- factor(baseline_final$HP_C14, levels = c("Positive", "Negative"))  
baseline_final$smoke_status <- factor(baseline_final$smoke_status, levels = c("Smokers", "Nonsmokers", "NA"))  
baseline_final$drink_status <- factor(baseline_final$drink_status, levels = c("Drinkers", "Nondrinkers", "NA"))  
baseline_final$Tea_consumption <- factor(baseline_final$Tea_consumption, levels = c("Tea-drinkers", "Nondrinkers", "NA"))
baseline_final$Group<- factor(baseline_final$Group, levels = c("Group1", "Group2"))  
######
cluster_matrix=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.matrix.csv",row.names=1)
#
cluster_row_names <- rownames(cluster_matrix)  
#
baseline_final_sorted <- baseline_final[match(cluster_row_names, rownames(baseline_final)), ]  

#########################################################specific_peak
group1_specific=fread("95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group1_specific.limma_result.FDR0.001.txt")
group1_specific$cluster="Group1"
group2_specific=fread("95sample_IterativeOverlapPeakSet.TMM_log2_residual_for_adjust_cell_proportion.group2_specific.limma_result.FDR0.001.txt")
group2_specific$cluster="Group2"
sorted_final_filtered_binary_df =rbind(group1_specific,group2_specific)
#
sorted_peakid <- sorted_final_filtered_binary_df$peakID  

#
age_colors <- c("40-49" = "lightblue", "50-59" = "lightgreen", "60-69" = "lightyellow")  
sex_colors <- c("Male" = "skyblue", "Female" = "pink")  
smoke_colors <- c(
  "Smokers" = "#D73027",
  "Nonsmokers" = "#1A9850",
  "NA" = "#CCCCCC"
)
drink_colors <- c(
  "Drinkers" = "#4575B4",
  "Nondrinkers" = "#FFD700",
  "NA" = "#CCCCCC"
)
hp_colors <- c(
  "Positive" = "#FFA500",
  "Negative" = "#B2B2B2"
)
Gastric_lesion_colors <- c(
  "SG" = "#FFE4B5",
  "AG" = "#FDAE6B",
  "IM" = "#F8766D"
)
Tea_consumption_colors <- c(
  "Tea-drinkers" = "#5B9BD5",
  "Nondrinkers" = "#C7E9B4",
  "NA" = "#CCCCCC"
)
Group_colors <- c(
    "Group1" = "#4E79A7",
    "Group2" = "#59A14F")
Group_specific_peak_colors <- c("Group1" = "#0570B0", "Group2" = "#02818A") 

#
top_anno <- HeatmapAnnotation(  
    df = baseline_final,  
    col = list(  
        age_group = age_colors,  
        sex = sex_colors,  
        HP_C14 = hp_colors,  
        Gastric_lesion_status = Gastric_lesion_colors,  
        smoke_status = smoke_colors,  
        drink_status = drink_colors,  
        Tea_consumption = Tea_consumption_colors,  
        Group = Group_colors  
    ),  
    which="column",
    annotation_label=c("Age", "Sex", "H.pylori Infection", "Gastric lesion", "Smoking", "Alcohol drinking", "Tea consumption", "Group"),
    annotation_legend_param = list(  
        age_group = list(title = "Age Group"),  
        sex = list(title = "Sex"),  
        HP_C14 = list(title = "H.pylori Infection"),  
        Gastric_lesion_status = list(title = "Gastric Lesion"),  
        smoke_status = list(title = "Smoking"),  
        drink_status = list(title = "Alcohol drinking"),  
        Tea_consumption = list(title = "Tea consumption"),  
        Group = list(title = "Group")  
    ),  
    annotation_name_side = "left",  
    annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),  
    border = TRUE,  
    show_annotation_name = TRUE  
)  

left_anno <- HeatmapAnnotation(  
    df = sorted_final_filtered_binary_df[, "cluster", drop = FALSE],
    col = list(  
        cluster = Group_specific_peak_colors
    ),  
    which = "row",  
    annotation_label= "Group-specific OCRs",
    annotation_legend_param = list(   
        cluster = list(title = "Group-specific OCRs")  
    ),  
    annotation_name_side = "bottom",  
    annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),  
    border = TRUE,  
    show_annotation_name = TRUE  
)  

##
TMM_log2=read.delim("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.log2TMM.adjust_inferred_celltype_proportion",row.names=1,header=T)
TMM_log2_mat=TMM_log2[,-c(1:5)]
heatdata=TMM_log2_mat
zscore_heatdata <- t(apply(heatdata, 1, scale))
colnames(zscore_heatdata)=colnames(heatdata)
#
sorted_zscore_heatdata <- zscore_heatdata[,cluster_row_names]
#
sorted_zscore_heatdata_final <- sorted_zscore_heatdata [sorted_peakid,]

#
library(circlize)
color_mapping <- colorRamp2(c(-2, 0, 2), c("#377EB8", "white", "#E41A1C")) 
##
p = Heatmap(as.matrix(sorted_zscore_heatdata_final), 
            cluster_rows = F ,
            cluster_columns = F ,
            show_column_dend = F,
            show_row_dend = F,
            show_column_names = F,
            show_row_names = F,
            row_title = NULL,
            column_title = NULL,
            column_split = baseline_final_sorted$Group,
            row_split = sorted_final_filtered_binary_df$cluster, 
            column_gap = unit(1, "mm"),
            row_gap = unit(1, "mm"),
            top_annotation = top_anno,
            left_annotation = left_anno,  
            heatmap_legend_param = list(title = 'ATAC Zscore'),
            col = color_mapping,
            column_names_gp = gpar(fontsize = 8),
            border = "black",
            border_gp = gpar(col = "black", lwd = 2))
        
######
dir.create("/data1/gy/ATAC_for_review/Figure3E/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure3E/output")
pdf("95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.single_group_specific.distal_binarization.heatmap.pdf", width = 15, height = 10)  ##Figure3E
draw(p)  
dev.off()  
q()
