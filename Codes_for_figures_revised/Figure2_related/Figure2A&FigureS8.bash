####################################################
################Figure2A&FigureS8###################
####################################################
#####################################################################
######1.PVE model (without adjustment for cellular composition)######
#####################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(relaimpo)
library(dplyr)
library(matrixStats)
library(openxlsx)
library(data.table)
###
system("mkdir -p /data1/gy/ATACseq_RWAS/ATACseq/PVE_analysis/result")
OUTPUTS_dir="/data1/gy/ATACseq_RWAS/ATACseq/PVE_analysis/result"
###
exp=as.data.frame(fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.TMM_qnorm"))
peakset=exp$Geneid
baseline=read.xlsx("/data1/gy/ATACseq_RWAS/ATACseq/baseline/95sample_baseline.final.xlsx")
rownames(baseline)=baseline$ID

#######remove NA
na_rows <- which(rowSums(is.na(baseline)) > 0)  
na_rows
#BYES02070
#4
##ID
na_ids <- baseline$ID[na_rows]  
na_ids
#[1] "BYES02070"
##
baseline=baseline[-na_rows,]
exp=exp[, !colnames(exp) %in% na_ids]  
###
rownames(exp)=exp$Geneid
exp=as.matrix(exp[,-c(1:6)])

###################################################
####age
baseline <- baseline %>%  
  mutate(age_group = case_when(  
    is.na(age) ~ NA_character_, 
    age < 50 & age >= 40 ~ "0",  
    age < 60 & age >= 50 ~ "1",
    age < 70 & age >= 60 ~ "2",
  ))

####BMI
baseline <- baseline %>%  
  mutate(BMI = case_when(  
    is.na(bmi_calc) ~ "NA", 
    bmi_calc <= 23.9 ~ "0",  
    bmi_calc > 23.9 ~ "1"  
  ))

####Gastric_lesion
baseline <- baseline %>%  
  mutate(Gastric_lesion_status = case_when(  
    is.na(Gastric_lesion) ~ NA_character_, 
    Gastric_lesion == 0|Gastric_lesion == 1 ~ "0",  
    Gastric_lesion == 2 ~ "1",
    Gastric_lesion == 3|Gastric_lesion == 4 ~ "2"
  ))
  
####smoke_status
baseline <- baseline %>%  
  mutate(smoke_status = case_when(  
    is.na(smoke) ~ "NA", 
    smoke < 2 ~ "0",  
    smoke >= 2 ~ "1"  
  ))
####drink_status
baseline <- baseline %>%  
  mutate(drink_status = case_when(  
    is.na(drink) ~ "NA", 
    drink < 3 ~ "0",  
    drink >= 3 ~ "1"  
  ))
####Tea_consumption
baseline <- baseline %>%  
  mutate(Tea_consumption = case_when(  
    is.na(Tea_consumption) ~ "NA", 
    Tea_consumption < 2 ~ "0",  
    Tea_consumption >= 2 ~ "1"  
  ))

####Speed of meal
baseline <- baseline %>%  
  mutate(Speed_of_meal = case_when(  
    is.na(Speed_of_meal) ~ "NA", 
    Speed_of_meal == 0 ~ "0",  
    Speed_of_meal == 1 ~ "1",
    Speed_of_meal == 2 ~ "2"
  ))

####Fried foods intake
baseline <- baseline %>%  
  mutate(Fried_foods_intake = case_when(  
    is.na(Fried_foods_intake) ~ "NA", 
    Fried_foods_intake < 2 ~ "0",  
    Fried_foods_intake >= 2 ~ "1"
  ))
####Pickled foods intake
baseline <- baseline %>%  
  mutate(Pickled_foods_intake = case_when(  
    is.na(Pickled_foods_intake) ~ "NA", 
    Pickled_foods_intake < 2 ~ "0",  
    Pickled_foods_intake >= 2 ~ "1"
  ))
####Consumption of fresh vegetables
baseline <- baseline %>%  
  mutate(Consumption_of_fresh_vegetables = case_when(  
    is.na(Consumption_of_fresh_vegetables) ~ "NA", 
    Consumption_of_fresh_vegetables < 4 ~ "0",  
    Consumption_of_fresh_vegetables >= 4 ~ "1"
  ))
####Consumption of fresh vegetables
baseline <- baseline %>%  
  mutate(Consumption_of_fresh_fruits = case_when(  
    is.na(Consumption_of_fresh_fruits) ~ "NA", 
    Consumption_of_fresh_fruits < 2 ~ "0",  
    Consumption_of_fresh_fruits >= 2 ~ "1"
  ))
####Spicy foods intake
baseline <- baseline %>%  
  mutate(Spicy_foods_intake = case_when(  
    is.na(Spicy_foods_intake) ~ "NA", 
    Spicy_foods_intake < 2 ~ "0",  
    Spicy_foods_intake >= 2 ~ "1"
  ))
####Meat intake
baseline <- baseline %>%
  mutate(Meat_intake = case_when(
    is.na(Meat_intake)                          ~ "NA",
    Meat_intake == 1 | Meat_intake == 2         ~ "1",
    Meat_intake < 1 | Meat_intake > 2           ~ "0"
  ))
####Cereal fiber intake
baseline <- baseline %>%  
  mutate(Cereal_fiber_intake = case_when(  
    is.na(Cereal_fiber_intake) ~ "NA", 
    Cereal_fiber_intake < 2 ~ "0",  
    Cereal_fiber_intake >= 2 ~ "1"
  ))

######
baseline=baseline[,c(21,3,22,4,23:25,19,9:18)] 
baseline=baseline[,-12]

####
baseline <- as.data.frame(lapply(baseline, function(x) as.numeric(as.character(x))), row.names = row.names(baseline)) 
####
#
baseline_row_names <- row.names(baseline)  
#
exp_column_names <- colnames(exp)  
#
if (all(baseline_row_names == exp_column_names)) {  
    print("行名和列名顺序一致")  
} else {  
    print("行名和列名顺序不一致")  
}  
#[1] "行名和列名顺序一致"

####
peak_model = lm(exp[1,] ~ ., data = baseline)
rel_impo = suppressWarnings(calc.relimp(peak_model, type = "lmg"))
## matrix to store
importances = data.frame(matrix(nrow = nrow(exp), ncol = length(rel_impo$lmg)))
rownames(importances) <- rownames(exp)
colnames(importances) <- names(rel_impo$lmg)
## loop over all peaks
for(i in 1:nrow(exp)){
    #
    if(i%%100 == 0) print(i)
    #
    peak_model = lm(exp[i,] ~ ., data = baseline)

     out <- tryCatch(
      {
      rel_impo = suppressWarnings(calc.relimp(peak_model, type = "lmg"))
      importances[i,] = rel_impo$lmg
          }, 
      error=function(cond) {
      message(cond)
      message(" - SKIPPED")
      importances[i,] = "NA"
        }
      )  
}
#
write.table(cbind("PeakID"=rownames(importances),importances), paste0(OUTPUTS_dir,"/95sample_peakset.PVE_perpeak.txt"), quote = FALSE,sep="\t",col.names=T,row.names=F)

## calculate col means
importances=read.delim(paste0(OUTPUTS_dir,"/95sample_peakset.PVE_perpeak.txt"),row.names=1)
means <- as.data.frame(colMeans(as.matrix(importances)))
colnames(means)[1] <- "means"
rownames(means) <- colnames(importances)
write.table(cbind("PeakID"=rownames(means),means), paste0(OUTPUTS_dir,"/95sample_peakset.PVE_means.txt"), quote = FALSE,sep="\t",col.names=T,row.names=F)
q()

##################################################################
######2.PVE model (with adjustment for cellular composition)######
##################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(relaimpo)
library(dplyr)
library(matrixStats)
library(openxlsx)
library(data.table)
###
system("mkdir -p /data1/gy/ATACseq_RWAS/ATACseq/PVE_analysis/result_adjust_inferred_celltype_proportion")
OUTPUTS_dir="/data1/gy/ATACseq_RWAS/ATACseq/PVE_analysis/result_adjust_inferred_celltype_proportion"
###
exp=as.data.frame(fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.TMM_qnorm"))
peakset=exp$Geneid
baseline=read.xlsx("/data1/gy/ATACseq_RWAS/ATACseq/baseline/95sample_baseline.final.xlsx")

######add celltype proportion
cell_proportion=fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")[,c(1:7)]
baseline=left_join(baseline, cell_proportion,by=c("ID"="sample"))
rownames(baseline)=baseline$ID

#######remove NA
na_rows <- which(rowSums(is.na(baseline)) > 0)  
na_rows
#BYES02070
#4
##ID
na_ids <- baseline$ID[na_rows]  
na_ids
#[1] "BYES02070"
#
baseline=baseline[-na_rows,]
exp=exp[, !colnames(exp) %in% na_ids]  
###
rownames(exp)=exp$Geneid
exp=as.matrix(exp[,-c(1:6)])

###################################################
####age
baseline <- baseline %>%  
  mutate(age_group = case_when(  
    is.na(age) ~ NA_character_, 
    age < 50 & age >= 40 ~ "0",  
    age < 60 & age >= 50 ~ "1",
    age < 70 & age >= 60 ~ "2",
  ))

####BMI
baseline <- baseline %>%  
  mutate(BMI = case_when(  
    is.na(bmi_calc) ~ "NA", 
    bmi_calc <= 23.9 ~ "0",  
    bmi_calc > 23.9 ~ "1"  
  ))

####Gastric_lesion
baseline <- baseline %>%  
  mutate(Gastric_lesion_status = case_when(  
    is.na(Gastric_lesion) ~ NA_character_, 
    Gastric_lesion == 0|Gastric_lesion == 1 ~ "0",  
    Gastric_lesion == 2 ~ "1",
    Gastric_lesion == 3|Gastric_lesion == 4 ~ "2"
  ))
  
####smoke_status
baseline <- baseline %>%  
  mutate(smoke_status = case_when(  
    is.na(smoke) ~ "NA", 
    smoke < 2 ~ "0",  
    smoke >= 2 ~ "1"  
  ))
####drink_status
baseline <- baseline %>%  
  mutate(drink_status = case_when(  
    is.na(drink) ~ "NA", 
    drink < 3 ~ "0",  
    drink >= 3 ~ "1"  
  ))
####Tea_consumption
baseline <- baseline %>%  
  mutate(Tea_consumption = case_when(  
    is.na(Tea_consumption) ~ "NA", 
    Tea_consumption < 2 ~ "0",  
    Tea_consumption >= 2 ~ "1"  
  ))

####Speed of meal
baseline <- baseline %>%  
  mutate(Speed_of_meal = case_when(  
    is.na(Speed_of_meal) ~ "NA", 
    Speed_of_meal == 0 ~ "0",  
    Speed_of_meal == 1 ~ "1",
    Speed_of_meal == 2 ~ "2"
  ))

####Fried foods intake
baseline <- baseline %>%  
  mutate(Fried_foods_intake = case_when(  
    is.na(Fried_foods_intake) ~ "NA", 
    Fried_foods_intake < 2 ~ "0",  
    Fried_foods_intake >= 2 ~ "1"
  ))
####Pickled foods intake
baseline <- baseline %>%  
  mutate(Pickled_foods_intake = case_when(  
    is.na(Pickled_foods_intake) ~ "NA", 
    Pickled_foods_intake < 2 ~ "0",  
    Pickled_foods_intake >= 2 ~ "1"
  ))
####Consumption of fresh vegetables
baseline <- baseline %>%  
  mutate(Consumption_of_fresh_vegetables = case_when(  
    is.na(Consumption_of_fresh_vegetables) ~ "NA", 
    Consumption_of_fresh_vegetables < 4 ~ "0",  
    Consumption_of_fresh_vegetables >= 4 ~ "1"
  ))
####Consumption of fresh vegetables
baseline <- baseline %>%  
  mutate(Consumption_of_fresh_fruits = case_when(  
    is.na(Consumption_of_fresh_fruits) ~ "NA", 
    Consumption_of_fresh_fruits < 2 ~ "0",  
    Consumption_of_fresh_fruits >= 2 ~ "1"
  ))
####Spicy foods intake
baseline <- baseline %>%  
  mutate(Spicy_foods_intake = case_when(  
    is.na(Spicy_foods_intake) ~ "NA", 
    Spicy_foods_intake < 2 ~ "0",  
    Spicy_foods_intake >= 2 ~ "1"
  ))
####Meat intake
baseline <- baseline %>%
  mutate(Meat_intake = case_when(
    is.na(Meat_intake)                          ~ "NA",
    Meat_intake == 1 | Meat_intake == 2         ~ "1",
    Meat_intake < 1 | Meat_intake > 2           ~ "0"
  ))
####Cereal fiber intake
baseline <- baseline %>%  
  mutate(Cereal_fiber_intake = case_when(  
    is.na(Cereal_fiber_intake) ~ "NA", 
    Cereal_fiber_intake < 2 ~ "0",  
    Cereal_fiber_intake >= 2 ~ "1"
  ))

######
baseline=baseline[,c(27,3,28,4,29:31,19,9:18,21:26)] 
baseline=baseline[,-12]

####
baseline <- as.data.frame(lapply(baseline, function(x) as.numeric(as.character(x))), row.names = row.names(baseline)) 
####
#
baseline_row_names <- row.names(baseline)  
#
exp_column_names <- colnames(exp)  
#
if (all(baseline_row_names == exp_column_names)) {  
    print("行名和列名顺序一致")  
} else {  
    print("行名和列名顺序不一致")  
}  
#[1] "行名和列名顺序一致"

#################
setwd("/data1/gy/ATACseq_RWAS/ATACseq/PVE_analysis/result_adjust_inferred_celltype_proportion")
library(doParallel)
library(foreach)
library(relaimpo)

#
npeak <- nrow(exp)
peak_ids <- rownames(exp)
if (is.null(peak_ids)) peak_ids <- as.character(seq_len(npeak))

cores <- 48
cl <- makePSOCKcluster(cores)
registerDoParallel(cl)
on.exit(stopCluster(cl), add = TRUE)

# lmg ncol
#p <- length(rel_impo$lmg)
p=23

chunk_size <- 1000

out_file <- file.path(
  OUTPUTS_dir,
  "95sample_peakset.PVE_perpeak.adjust_inferred_celltype_proportion.txt"
)

log_file <- file.path(
  OUTPUTS_dir,
  "95sample_peakset.PVE_perpeak.adjust_inferred_celltype_proportion.progress.log"
)

#
importances_mat <- matrix(NA_real_, nrow = npeak, ncol = p)

log_append <- function(...) {
  line <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste0(..., collapse = "")
  )
  cat(line, file = log_file, sep = "\n", append = TRUE)
}

dir.create(OUTPUTS_dir, showWarnings = FALSE, recursive = TRUE)

out_done <- 0
n_chunks <- ceiling(npeak / chunk_size)

for (chunk_id in seq_len(n_chunks)) {
  idx_start <- (chunk_id - 1) * chunk_size + 1
  idx_end <- min(chunk_id * chunk_size, npeak)
  idx <- idx_start:idx_end

  log_append("CHUNK START | chunk_id=", chunk_id, "/", n_chunks, " | peaks=", idx_start, "-", idx_end)

  res_list <- foreach(
    i = idx,
    .packages = c("relaimpo"),
    .errorhandling = "pass",
    .export = c("exp", "baseline", "p")
  ) %dopar% {

    y <- exp[i, ]
    tmp <- baseline
    tmp$y <- y

    peak_model <- lm(y ~ ., data = tmp)

    out <- tryCatch(
      suppressWarnings(calc.relimp(peak_model, type = "lmg")),
      error = function(e) NULL
    )

    if (is.null(out)) {
      rep(NA_real_, p)
    } else {
      out$lmg
    }
  }

  res_block_mat <- do.call(rbind, res_list)
  #
  importances_mat[idx, ] <- res_block_mat

  out_done <- idx_end

  #
  tmp_out <- paste0(out_file, ".tmp")

  tmp_df <- cbind(
    PeakID = peak_ids[1:out_done],
    importances_mat[1:out_done, , drop = FALSE]
  )

  write.table(
    tmp_df,
    file = tmp_out,
    quote = FALSE,
    sep = "\t",
    col.names = TRUE,
    row.names = FALSE
  )
  file.rename(tmp_out, out_file)

  log_append("CHUNK DONE | written peaks=", idx_start, "-", idx_end, " | out_file=", out_file)
  cat(sprintf("[master] saved peaks %d-%d to %s\n", idx_start, idx_end, out_file))
}

log_append("FINISH | all chunks completed | out_file=", out_file)
cat("[master] all finished.\n")

#
importances_mat <- do.call(rbind, res_list)
colnames(importances_mat)=colnames(baseline)
rownames(importances_mat) <- rownames(exp)
write.table(cbind("PeakID"=rownames(importances_mat),importances_mat), paste0(OUTPUTS_dir,"/95sample_peakset.PVE_perpeak.adjust_inferred_celltype_proportion.txt"), quote = FALSE,sep="\t",col.names=T,row.names=F)

##
importances=read.delim(paste0(OUTPUTS_dir,"/95sample_peakset.PVE_perpeak.adjust_inferred_celltype_proportion.txt"),row.names=1)

##
cell_cols <- c("Epithelium","Tcell","Bcell","Myelocyte","Mast","Fibroblasts")
importances$inferred_cell_proportion <- rowSums(
  importances[, cell_cols],
  na.rm = TRUE
)
##
means <- as.data.frame(colMeans(as.matrix(importances)))
colnames(means)[1] <- "means"
rownames(means) <- colnames(importances)
write.table(cbind("PeakID"=rownames(means),means), paste0(OUTPUTS_dir,"/95sample_peakset.PVE_means.adjust_inferred_celltype_proportion.txt"), quote = FALSE,sep="\t",col.names=T,row.names=F)
q()

####################
####3.ridge plot####
####################
/Public/gaoyun/software/R-4.2.0/bin/R
library(dplyr)
library(matrixStats)
library(openxlsx)
library(data.table)

## calculate col medians (median of all peaks for each covariate -- collapses matrix)
importances1=read.delim("/data1/gy/ATACseq_RWAS/ATACseq/PVE_analysis/result/95sample_peakset.PVE_perpeak.txt",row.names=1)
importances2=read.delim("/data1/gy/ATACseq_RWAS/ATACseq/PVE_analysis/result_adjust_inferred_celltype_proportion/95sample_peakset.PVE_perpeak.adjust_inferred_celltype_proportion.txt",row.names=1)

########
library(reshape2) 
library(ggplot2) 
library(ggridges)
options(scipen=999)
###############################
##########i.Figure2A###########
###############################
vars <- c("age_group", "sex", "HP_C14", "Gastric_lesion_status", "smoke_status", "drink_status", "Tea_consumption")
custom_colors <- rev(c("#377EB8", "#A65628", "#FF7F00", "#E41A1C", "#984EA3", "#FFFF33", "#4DAF4A"))
var_order <- rev(vars)
##
data1_scheme3 <- cbind(importances1[, vars], model = "Unadjusted", ID = rownames(importances1))
data2_scheme3 <- cbind(importances2[, vars], model = "Cell-type proportion adjusted", ID = rownames(importances2))
data_combined3 <- as.data.frame(rbind(data1_scheme3, data2_scheme3))
long_data3 <- melt(data_combined3, id.vars = c("ID", "model"), variable.name = "variable", value.name = "value")

#
long_data3$value_mirror <- ifelse(long_data3$model == "Unadjusted", -long_data3$value, long_data3$value)

#
mean_data3 <- long_data3 %>%
  group_by(model, variable) %>%
  summarise(mean_value = mean(value), mean_value_mirror = mean(value_mirror), .groups = "drop")

#
colors_map <- setNames(custom_colors, var_order)

##
dir.create("/data1/gy/ATAC_for_review/Figure2A&FigureS8/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure2A&FigureS8/output")
library(scales)
p1 <- ggplot(long_data3, aes(x = value_mirror, y = factor(variable, levels = var_order), fill = variable)) +
  geom_density_ridges(aes(alpha = model), scale = 1.8) +
  scale_alpha_manual(values = c("Unadjusted" = 0.5, "Cell-type proportion adjusted" = 1.0), name = "Model") +
  labs(x = "percent of variance explained (PVE)", y = "") +
  scale_fill_manual(values = colors_map) +
  guides(fill = "none") +
  scale_x_continuous(limits = c(-0.15, 0.15), breaks = c(-0.15,-0.10,-0.05,0,0.05,0.10,0.15)) +
  theme_minimal() +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.ticks = element_line(color = "black"),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(size = 12)
  ) +
  #
  geom_vline(xintercept = 0, color = "black", linetype = "solid", size = 0.5) +
  #
  geom_segment(data = filter(mean_data3, model == "Unadjusted"),
               aes(x = mean_value_mirror, xend = mean_value_mirror,
                   y = factor(variable, levels = var_order),
                   yend = as.numeric(factor(variable, levels = var_order)) + 0.2),
               color = "black", size = 1, inherit.aes = FALSE, alpha = 0.5) +
  geom_point(data = filter(mean_data3, model == "Unadjusted"),
             aes(x = mean_value_mirror, y = as.numeric(factor(variable, levels = var_order)) + 0.2),
             color = "black", size = 3, inherit.aes = FALSE, alpha = 0.5) +
  #
  geom_segment(data = filter(mean_data3, model == "Cell-type proportion adjusted"),
               aes(x = mean_value_mirror, xend = mean_value_mirror,
                   y = factor(variable, levels = var_order),
                   yend = as.numeric(factor(variable, levels = var_order)) + 0.2),
               color = "black", size = 1, inherit.aes = FALSE, alpha = 1) +
  geom_point(data = filter(mean_data3, model == "Cell-type proportion adjusted"),
             aes(x = mean_value_mirror, y = as.numeric(factor(variable, levels = var_order)) + 0.2),
             color = "black", size = 3, inherit.aes = FALSE, alpha = 1)
ggsave(p1,file="95sample_peakset.PVE_distribution.7main_vars.without_with_adjust_inferred_celltype_proportion.ridge_plot.pdf", height = 6, width = 10)

################################
##########ii.FigureS8###########
################################
vars=colnames(importances1)[!(colnames(importances1) %in% c("age_group","sex","HP_C14","Gastric_lesion_status","smoke_status","drink_status","Tea_consumption"))]
var_order <- rev(vars)
#
custom_colors <- c(
  "#8DD3C7",
  "#BEBADA",
  "#FB8072",
  "#80B1D3",
  "#FDB462",
  "#B3DE69",
  "#FCCDE5",
  "#D9D9D9",
  "#BC80BD",
  "#CCEBC5"
)
##
data1_scheme3 <- cbind(importances1[, vars], model = "Unadjusted", ID = rownames(importances1))
data2_scheme3 <- cbind(importances2[, vars], model = "Cell-type proportion adjusted", ID = rownames(importances2))
data_combined3 <- as.data.frame(rbind(data1_scheme3, data2_scheme3))
long_data3 <- melt(data_combined3, id.vars = c("ID", "model"), variable.name = "variable", value.name = "value")

#
long_data3$value_mirror <- ifelse(long_data3$model == "Unadjusted", -long_data3$value, long_data3$value)

#
mean_data3 <- long_data3 %>%
  group_by(model, variable) %>%
  summarise(mean_value = mean(value), mean_value_mirror = mean(value_mirror), .groups = "drop")

#
colors_map <- setNames(custom_colors, var_order)

##
dir.create("/data1/gy/ATAC_for_review/Figure2A&FigureS8/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure2A&FigureS8/output")
library(scales)
p2 <- ggplot(long_data3, aes(x = value_mirror, y = factor(variable, levels = var_order), fill = variable)) +
  geom_density_ridges(aes(alpha = model), scale = 1.8) +
  scale_alpha_manual(values = c("Unadjusted" = 0.5, "Cell-type proportion adjusted" = 1.0), name = "Model") +
  labs(x = "percent of variance explained (PVE)", y = "") +
  scale_fill_manual(values = colors_map) +
  guides(fill = "none") +
  scale_x_continuous(limits = c(-0.15, 0.15), breaks = c(-0.15,-0.10,-0.05,0,0.05,0.10,0.15)) +
  theme_minimal() +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.ticks = element_line(color = "black"),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(size = 12)
  ) +
  #
  geom_vline(xintercept = 0, color = "black", linetype = "solid", size = 0.5) +
  #
  geom_segment(data = filter(mean_data3, model == "Unadjusted"),
               aes(x = mean_value_mirror, xend = mean_value_mirror,
                   y = factor(variable, levels = var_order),
                   yend = as.numeric(factor(variable, levels = var_order)) + 0.2),
               color = "black", size = 1, inherit.aes = FALSE, alpha = 0.5) +
  geom_point(data = filter(mean_data3, model == "Unadjusted"),
             aes(x = mean_value_mirror, y = as.numeric(factor(variable, levels = var_order)) + 0.2),
             color = "black", size = 3, inherit.aes = FALSE, alpha = 0.5) +
  #
  geom_segment(data = filter(mean_data3, model == "Cell-type proportion adjusted"),
               aes(x = mean_value_mirror, xend = mean_value_mirror,
                   y = factor(variable, levels = var_order),
                   yend = as.numeric(factor(variable, levels = var_order)) + 0.2),
               color = "black", size = 1, inherit.aes = FALSE, alpha = 1) +
  geom_point(data = filter(mean_data3, model == "Cell-type proportion adjusted"),
             aes(x = mean_value_mirror, y = as.numeric(factor(variable, levels = var_order)) + 0.2),
             color = "black", size = 3, inherit.aes = FALSE, alpha = 1)
ggsave(p2,file="95sample_peakset.PVE_distribution.10extra_vars.without_with_adjust_inferred_celltype_proportion.ridge_plot.pdf", height = 8, width = 10)
q()
