#####################################################
################Figure3A&FigureS13###################
#####################################################
##############################
####1.consensus clustering####
##############################
mkdir -p /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ConsensusClusterPlus)
library(Hmisc)
library(ComplexHeatmap)
library(circlize)
library(dplyr)  
#####
baseline=openxlsx::read.xlsx("/data1/gy/ATACseq_RWAS/ATACseq/baseline/95sample_baseline.final.foranalysis.xlsx")
####Gastric_lesion
baseline$Gastric_lesion_status <- recode(
  baseline$Gastric_lesion_status,
  "Atrophic gastritis" = "AG",
  "Intestinal metaplasia" = "IM",
  "Superficial gastritis" = "SG"
)
###
rownames(baseline)=baseline$ID
baseline=baseline[,-c(1)]

#####
TMM_log2=as.data.frame(fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.log2TMM.adjust_inferred_celltype_proportion"))
rownames(TMM_log2)=TMM_log2$Geneid
TMM_log2_mat=TMM_log2[,-c(1:6)]
#####kmeans
maxK <- 6
cluster_result_km <- ConsensusClusterPlus(as.matrix(TMM_log2_mat),
                                        maxK = maxK,
                                        reps = 1000,
                                        pItem = 0.8,
                                        pFeature = 1,
                                        clusterAlg = "km",
                                        distance="euclidean",
                                        title="/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion",
                                        innerLinkage="complete",
                                        plot="pdf",
                                        seed = 123)
saveRDS(cluster_result_km,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/cluster_result_km.2_6cluster.rds")
##
dir.create("/data1/gy/ATAC_for_review/Figure3A&FigureS13/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure3A&FigureS13/output")
file.copy(
  from = "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/consensus.pdf",
  to = file.path("consensus.pdf"),
  overwrite = TRUE
)  ##FigureS13B

#####################################
####2.consensus clustering matrix####
#####################################
cluster_result_km=readRDS("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/cluster_result_km.2_6cluster.rds")
#############
####i.k=2####
############# 
i=2
num_clusters <- i

#
annCol <- data.frame(results = paste0("Group", cluster_result_km[[i]][['consensusClass']]), row.names = colnames(TMM_log2_mat))  

#
baseline_final = cbind(baseline, annCol)  
colnames(baseline_final)[ncol(baseline_final)] = "Group"

#
baseline_final$Group <- factor(baseline_final$Group, levels = paste0("Group", 1:num_clusters))  
baseline_final <- baseline_final %>%
  mutate(
    Group = trimws(as.character(Group)),
    Group = case_when(
      Group == "Group2" ~ "Group1",
      Group == "Group1" ~ "Group2",
      TRUE ~ Group
    )
  )
fwrite(cbind("ID" = rownames(baseline_final), baseline_final),
       paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.baseline.csv")) 

#
heatdata <- cluster_result_km[[i]][["consensusMatrix"]]  
dimnames(heatdata) <- list(colnames(TMM_log2_mat), colnames(TMM_log2_mat))  

#
sample_order <- cluster_result_km[[i]]$consensusTree$order  
sample_ids <- colnames(TMM_log2_mat)[sample_order]
annCol=annCol[sample_ids,"results", drop = FALSE]
annCol=annCol[c(1:46,47:95),, drop = FALSE]

#
heatdata <- heatdata[rownames(annCol), rownames(annCol)]

#
fwrite(heatdata,
       paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.matrix.csv"), row.names = TRUE)  

##############
####ii.k=3####
##############
i=3
num_clusters <- i

# 
annCol <- data.frame(results = paste0("Group", cluster_result_km[[i]][['consensusClass']]), row.names = colnames(TMM_log2_mat))  

#
baseline_final = cbind(baseline, annCol)  
colnames(baseline_final)[ncol(baseline_final)] = "Group"

#
baseline_final$Group <- factor(baseline_final$Group, levels = paste0("Group", 1:num_clusters))  
fwrite(cbind("ID" = rownames(baseline_final), baseline_final),
       paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.baseline.csv")) 

#
heatdata <- cluster_result_km[[i]][["consensusMatrix"]]  
dimnames(heatdata) <- list(colnames(TMM_log2_mat), colnames(TMM_log2_mat))  

#
sample_order <- cluster_result_km[[i]]$consensusTree$order  
sample_ids <- colnames(TMM_log2_mat)[sample_order]
annCol=annCol[sample_ids,"results", drop = FALSE]
annCol=annCol[c(62:95,1:46,47:61),, drop = FALSE]

#
heatdata <- heatdata[rownames(annCol), rownames(annCol)]

#
fwrite(heatdata, paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.matrix.csv"), row.names = TRUE)  

###############
####iii.k=4####
###############
i=4
num_clusters <- i

#
annCol <- data.frame(results = paste0("Group", cluster_result_km[[i]][['consensusClass']]), row.names = colnames(TMM_log2_mat))  

#
baseline_final = cbind(baseline, annCol)  
colnames(baseline_final)[ncol(baseline_final)] = "Group"

#
baseline_final$Group <- factor(baseline_final$Group, levels = paste0("Group", 1:num_clusters))  
fwrite(cbind("ID" = rownames(baseline_final), baseline_final),
       paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.baseline.csv")) 

#
heatdata <- cluster_result_km[[i]][["consensusMatrix"]]  
dimnames(heatdata) <- list(colnames(TMM_log2_mat), colnames(TMM_log2_mat))  

#
sample_order <- cluster_result_km[[i]]$consensusTree$order  
sample_ids <- colnames(TMM_log2_mat)[sample_order]
annCol=annCol[sample_ids,"results", drop = FALSE]
annCol=annCol[c(73:95,1:45,46:56,57:72),, drop = FALSE]

#
heatdata <- heatdata[rownames(annCol), rownames(annCol)]

#
fwrite(heatdata, paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.matrix.csv"), row.names = TRUE)  

##############
####iv.k=5####
##############
i=5
num_clusters <- i

#
annCol <- data.frame(results = paste0("Group", cluster_result_km[[i]][['consensusClass']]), row.names = colnames(TMM_log2_mat))  

#
baseline_final = cbind(baseline, annCol)  
colnames(baseline_final)[ncol(baseline_final)] = "Group"

#
baseline_final$Group <- factor(baseline_final$Group, levels = paste0("Group", 1:num_clusters))  
fwrite(cbind("ID" = rownames(baseline_final), baseline_final),
       paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.baseline.csv")) 

#
heatdata <- cluster_result_km[[i]][["consensusMatrix"]]  
dimnames(heatdata) <- list(colnames(TMM_log2_mat), colnames(TMM_log2_mat))  

#
sample_order <- cluster_result_km[[i]]$consensusTree$order  
sample_ids <- colnames(TMM_log2_mat)[sample_order]
annCol=annCol[sample_ids,"results", drop = FALSE]
annCol=annCol[c(74:95,42:73,1:11,14:41,12:13),, drop = FALSE]

#
heatdata <- heatdata[rownames(annCol), rownames(annCol)]

#
fwrite(heatdata, paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.matrix.csv"), row.names = TRUE)  

#############
####v.k=6####
#############
i=6
num_clusters <- i

#
annCol <- data.frame(results = paste0("Group", cluster_result_km[[i]][['consensusClass']]), row.names = colnames(TMM_log2_mat))  

#
baseline_final = cbind(baseline, annCol)  
colnames(baseline_final)[ncol(baseline_final)] = "Group"

#
baseline_final$Group <- factor(baseline_final$Group, levels = paste0("Group", 1:num_clusters))  
fwrite(cbind("ID" = rownames(baseline_final), baseline_final),
       paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.baseline.csv")) 

#
heatdata <- cluster_result_km[[i]][["consensusMatrix"]]  
dimnames(heatdata) <- list(colnames(TMM_log2_mat), colnames(TMM_log2_mat))  

#
sample_order <- cluster_result_km[[i]]$consensusTree$order  
sample_ids <- colnames(TMM_log2_mat)[sample_order]
annCol=annCol[sample_ids,"results", drop = FALSE]
annCol=annCol[c(41:61,64:95,39:40,1:11,12:38,62:63),, drop = FALSE]

#
heatdata <- heatdata[rownames(annCol), rownames(annCol)]

#
fwrite(heatdata, paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.matrix.csv"), row.names = TRUE)  

####################################################
####3.cluster2-6 consensuscluster simple heatmap####
####################################################
dir.create("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/simple_heatmap")
for (i in 2:6) {
  #########
  annCol=read.csv(paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.matrix.csv"),row.names=1)
  baseline_final = read.csv(paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_", i, "group.baseline.csv"), row.names = 1)  
  baseline_final = baseline_final[rownames(annCol),,drop=F]
  baseline_final$Group<- factor(baseline_final$Group, levels = c(paste0("Group", 1:i)))

  #
  Group_colors <- c(
    "Group1" = "#4E79A7",
    "Group2" = "#59A14F",
    "Group3" = "#E15759",
    "Group4" = "#B07AA1",
    "Group5" = "#EDC948",
    "Group6" = "#76B7B2"
  )
    
  #
  top_anno <- HeatmapAnnotation(  
      df = baseline_final[, "Group", drop = FALSE],
      col = list(  
          Group = Group_colors  
      ),  
      which="column",
      annotation_label=c("Group"),
      annotation_legend_param = list(  
          Group = list(title = "Group")  
      ),  
      annotation_name_side = "left",  
      annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),  
      border = TRUE,  
      show_annotation_name = TRUE  
  )

  left_anno <- HeatmapAnnotation(  
      df = baseline_final[, "Group", drop = FALSE],
      col = list(  
          Group = Group_colors  
      ),  
      which = "row",  
      annotation_label= " ",
      annotation_legend_param = list(   
          Group = list(title = "Group")
      ),  
      annotation_name_side = "bottom",  
      annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),  
      border = TRUE,  
      show_annotation_name = TRUE  
  )  

  ##
  heatdata=read.csv(paste0("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_",i,"group.matrix.csv"),row.names=1)
  p = Heatmap(as.matrix(heatdata),
              cluster_rows = F ,
              cluster_columns = F ,
              show_column_dend = F,
              show_row_dend = F,
              show_column_names = F,
              show_row_names = F,
              row_title = NULL,
              column_title = NULL,
              row_gap = unit(0, "mm"),
              top_annotation = top_anno,  
              left_annotation = left_anno,
              heatmap_legend_param = list(title = ''),
              col = colorRampPalette(c("white", "steelblue"))(100),
              column_names_gp = gpar(fontsize = 8),
              border = "black",
              border_gp = gpar(col = "black", lwd = 2))

  ######
  dir.create("/data1/gy/ATAC_for_review/Figure3A&FigureS13/output",recursive=T)
  setwd("/data1/gy/ATAC_for_review/Figure3A&FigureS13/output")
  pdf(paste0("95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_",i,"group.simpleheatmap.pdf"), width = 13, height = 12)  
  draw(p)  
  dev.off()
} ##FigureS13A

########################
####4.PAC statistics####
########################
################################PAC = Proportion of Ambiguous Clustering
setwd("/data1/gy/ATAC_for_review/Figure3A&FigureS13/output")
Kvec <- 2:6
PAC <- rep(NA, length(Kvec))
names(PAC) <- paste0("K=", Kvec)
x1 <- 0.1; x2 <- 0.9
for(i in Kvec){
  M <- cluster_result_km[[i]]$consensusMatrix
  Fn <- ecdf(M[lower.tri(M)])
  PAC[i - 1] <- Fn(x2) - Fn(x1)
}
optK <- Kvec[which.min(PAC)]
print(optK)
#[1] 2
##
library(ggplot2)
PAC_df <- data.frame(
  K = factor(as.integer(sub("K=", "", names(PAC))), levels = 2:6),
  PAC = as.numeric(PAC)
)
p=ggplot(PAC_df, aes(x = K, y = PAC, fill = K)) +
  geom_col(width = 0.75) +
  labs(title = "Proportion of Ambiguous Clustering (PAC) Statistics", x = "K", y = "PAC") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  ) +
  scale_fill_brewer(palette = "Set1")
ggsave(p,filename="95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.K_2_6.PAC.barplot.pdf",
       width = 5, height = 5)  ##FigureS13C


#######################
####5.k=2 diff test####
#######################
library(dplyr)  
baseline_final=fread(
   "/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.baseline.csv",
   na.strings = c("", "NA")
)
#
col_names <- colnames(baseline_final)[c(3:13,15:20)]

#
ordered_vars <- c("age_group", "Gastric_lesion_status")   

#
baseline_final$age_group <- factor(baseline_final$age_group,  
                                  ordered = TRUE,  
                                  levels = c("40-49", "50-59", "60-69"))

baseline_final$Gastric_lesion_status <- factor(baseline_final$Gastric_lesion_status,  
                                              ordered = TRUE,  
                                              levels = c("SG", "AG", "IM"))

#
results <- lapply(col_names, function(column_name) {  
  if (column_name %in% ordered_vars) {  
    # Kruskal-Wallis 
    kw_result <- kruskal.test(as.formula(paste(column_name, "~ Cluster")),  
                             data = baseline_final)  
    return(c(P_value = kw_result$p.value))  
    
  } else {  
    #2*2 table
    table_data <- table(baseline_final[[column_name]],   
                       baseline_final$Cluster)  
    # Fisher test  
    fisher_result <- fisher.test(table_data)  
    return(c(P_value = fisher_result$p.value))  
  }  
})  
#
results_df <- data.frame(Variable = col_names, P_value = unlist(results)) 
fwrite(results_df,"/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.Kruskal-Wallis.fishertest.among_2kmeans_group.csv")


############################################
####6.k=2 consensuscluster final heatmap####
############################################
#########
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
    df = baseline_final[, "Group", drop = FALSE],
    col = list(  
        Group = Group_colors  
    ),  
    which = "row",  
    annotation_label= " ",
    annotation_legend_param = list(   
        Group = list(title = "Group")
    ),  
    annotation_name_side = "bottom",  
    annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),  
    border = TRUE,  
    show_annotation_name = TRUE  
)  

##
heatdata=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.matrix.csv",row.names=1)
p = Heatmap(as.matrix(heatdata),
            cluster_rows = F ,
            cluster_columns = F ,
            show_column_dend = F,
            show_row_dend = F,
            show_column_names = F,
            show_row_names = F,
            row_title = NULL,
            column_title = NULL,
            row_gap = unit(0, "mm"),
            top_annotation = top_anno,  
            left_annotation = left_anno,
            heatmap_legend_param = list(title = ''),
            col = colorRampPalette(c("white", "steelblue"))(100),
            column_names_gp = gpar(fontsize = 8),
            border = "black",
            border_gp = gpar(col = "black", lwd = 2))
        
######
setwd("/data1/gy/ATAC_for_review/Figure3A&FigureS13/output")
pdf("95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.heatmap.pdf", width = 15, height = 13)  ##Figure3A
draw(p)  
dev.off()  
q()

#########################################################
############7.k=2 Alluvialplot for 3Cluster##############Figure13D
#########################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(forcats)
library(ggalluvial)
library(dplyr)
baseline_cluster=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.baseline.csv")[,c(1,21)]
baseline_group=read.csv("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap_adjust_cell_proportion/95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.baseline.csv")[,c(1,21)]
##
baseline=left_join(baseline_group,baseline_cluster)
##cluster in group
sankey_Cluster <- baseline %>%  
  mutate(  
    Cluster = fct_explicit_na(Cluster, na_level = "NA")  
  ) %>%  
  group_by(Group) %>%  
  count(Cluster) %>%  
  mutate(percentage = n / sum(n) * 100) %>%  
  ungroup() 

###################color
Cluster_colors <- c("Cluster1" = "#045A8D", "Cluster2" = "#016C59", "Cluster3" = "#B30000")

#
sankey_Cluster <- sankey_Cluster %>%  
  mutate(Cluster = factor(Cluster,  
                          levels = rev(c("Cluster1", "Cluster2", "Cluster3")),
                          labels = rev(c("Cluster1", "Cluster2", "Cluster3"))))
p_Cluster=ggplot(sankey_Cluster, aes(x = Group, y = percentage, fill = Cluster, stratum = Cluster, alluvium = Cluster)) + 
    geom_alluvium(width=0.5,alpha =0.3,knot.pos=0.2,color='white') +
    geom_col(width = 0.5,color='white') +
    scale_y_continuous(expand = c(0, 0)) +
    scale_x_discrete(limits = c("Group1","Group2")) +
    scale_fill_manual(values = Cluster_colors, breaks = c("Cluster1", "Cluster2", "Cluster3")) +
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
setwd("/data1/gy/ATAC_for_review/Figure3A&FigureS13/output")
ggsave(p_Cluster,
       filename="95sample_TMM_log2_residual_for_adjust_cell_proportion.exp.ConsensusClusterPlus.kmeans_2group.3Cluster.Alluvialplot.pdf",
       width=7, height=7) ##FigureS13D
q()

