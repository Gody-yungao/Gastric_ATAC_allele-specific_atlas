##########################
#######FigureS16G&H#######
##########################
####################################################
#####1.Enrichment of caSNPs in NJ-GaEpi stomach#####
####################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)  
library(dplyr)  
library(tidyr)  
############################caSNP
caSNP <- fread("../NJMU_stomach_output/89sample_caQTL_FDR0.1.SNP.intersected_with_NJMU_stomach_feature.final", header = F)  
colnames(caSNP) <- c("CHROM", "START", "END", "ID", "FEATURE", "VALUE")  
#
caSNP_wide <- caSNP %>%  
  pivot_wider(names_from = FEATURE, values_from = VALUE, values_fill = list(VALUE = 0))  
############################caSNP_vSampler
caSNP_vSampler <- fread("../NJMU_stomach_output/89sample_caQTL_FDR0.1.SNP.vSampler.intersected_with_NJMU_stomach_feature.final", header = F)  
colnames(caSNP_vSampler) <- c("CHROM", "START", "END", "ID", "FEATURE", "VALUE")  
#
caSNP_vSampler_wide <- caSNP_vSampler %>%  
  pivot_wider(names_from = FEATURE, values_from = VALUE, values_fill = list(VALUE = 0))  

#
results <- data.frame(FEATURE = character(),  
                      Odds_Ratio = numeric(),  
                      P_Value = numeric(),  
                      CI_Lower = numeric(),  
                      CI_Upper = numeric(),  
                      stringsAsFactors = FALSE)  

#
features <- colnames(caSNP_wide)[5:ncol(caSNP_wide)]

#
for (feature in features) {  
  #
  a <- sum(caSNP_wide[[feature]] == 1)
  b <- sum(caSNP_wide[[feature]] == 0)
  c <- sum(caSNP_vSampler_wide[[feature]] == 1)
  d <- sum(caSNP_vSampler_wide[[feature]] == 0)

  #
  contingency_table <- matrix(c(a, b, c, d), nrow = 2)  

  #
  fisher_test <- fisher.test(contingency_table, alternative = "two.sided", conf.int = TRUE)  

  #
  results <- rbind(results, data.frame(FEATURE = feature,  
                                        Odds_Ratio = fisher_test$estimate,  
                                        P_Value = fisher_test$p.value,  
                                        CI_Lower = fisher_test$conf.int[1],  
                                        CI_Upper = fisher_test$conf.int[2]))  
}  
#
results <- results %>% 
  mutate(  
      FEATURE = factor(FEATURE, levels = FEATURE[order(Odds_Ratio, decreasing = TRUE)]),
      bar_start = ifelse(Odds_Ratio >= 1, 1, Odds_Ratio),  
      bar_end = ifelse(Odds_Ratio>= 1,Odds_Ratio, 1),  
      Direction = ifelse(Odds_Ratio >= 1, "Above", "Below"),
      p_label = dplyr::case_when(
      P_Value < 1e-3 ~ "***",
      P_Value < 1e-2 ~ "**",
      P_Value < 5e-2 ~ "*",
      TRUE           ~ "ns")
  )  


#
library(ggplot2)
pad <- diff(range(results$CI_Lower, results$CI_Upper)) * 0.03

results <- results %>%
  mutate(
    #
    lbl_y = if_else(Odds_Ratio >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(Odds_Ratio >= 1, 0, 1)
  )

p <- ggplot(results, aes(x = FEATURE)) +
  geom_rect(aes(xmin = as.numeric(FEATURE) - 0.35,
                xmax = as.numeric(FEATURE) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = Direction)) +
  geom_errorbar(aes(x = as.numeric(FEATURE), ymin = CI_Lower, ymax = CI_Upper),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(FEATURE), y = lbl_y, label = p_label, vjust = lbl_vjust),
            size = 4, color = "black") +
  scale_x_discrete() +
  scale_fill_manual(values = c("Above" = "#E31A1C", "Below" = "#225EA8")) +
  scale_y_continuous(
  breaks = seq(0.5, max(results$CI_Upper)+1, by = 0.5),
  limits = c(min(results$CI_Lower)*0.88, max(results$CI_Upper)+1)) +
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
  labs(title = "", x = "Chromatin feature (from NJ-GaEpi stomach)", y = "OR (compared with non-caSNPs)")
#
dir.create("/data1/gy/ATAC_for_review/FigureS16G&H/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS16G&H/output")
ggsave(p, file="89sample_caQTL_FDR0.1.SNP.NJMU_feature.enrichment.barplot.pdf", width = 7, height = 6)  #FigureS16G
q()

##################################################
#####2.Enrichment of caSNPs in ENCODE stomach#####
##################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)  
library(dplyr)  
library(tidyr)  
############################caSNP
caSNP <- fread("../ENCODE_stomach_output/89sample_caQTL_FDR0.1.SNP.intersected_with_ENCODE_stomach_feature.final", header = F)  
colnames(caSNP) <- c("CHROM", "START", "END", "ID", "FEATURE", "VALUE")  
#
caSNP_wide <- caSNP %>%  
  pivot_wider(names_from = FEATURE, values_from = VALUE, values_fill = list(VALUE = 0))  
############################caSNP_vSampler
caSNP_vSampler <- fread("../ENCODE_stomach_output/89sample_caQTL_FDR0.1.SNP.vSampler.intersected_with_ENCODE_stomach_feature.final", header = F)  
colnames(caSNP_vSampler) <- c("CHROM", "START", "END", "ID", "FEATURE", "VALUE")  
#
caSNP_vSampler_wide <- caSNP_vSampler %>%  
  pivot_wider(names_from = FEATURE, values_from = VALUE, values_fill = list(VALUE = 0))  

#
results <- data.frame(FEATURE = character(),  
                      Odds_Ratio = numeric(),  
                      P_Value = numeric(),  
                      CI_Lower = numeric(),  
                      CI_Upper = numeric(),  
                      stringsAsFactors = FALSE)  

#
features <- colnames(caSNP_wide)[5:ncol(caSNP_wide)]

#
for (feature in features) {  
  #
  a <- sum(caSNP_wide[[feature]] == 1)
  b <- sum(caSNP_wide[[feature]] == 0)
  c <- sum(caSNP_vSampler_wide[[feature]] == 1)
  d <- sum(caSNP_vSampler_wide[[feature]] == 0)

  #
  contingency_table <- matrix(c(a, b, c, d), nrow = 2)  

  #
  fisher_test <- fisher.test(contingency_table, alternative = "two.sided", conf.int = TRUE)  

  #
  results <- rbind(results, data.frame(FEATURE = feature,  
                                        Odds_Ratio = fisher_test$estimate,  
                                        P_Value = fisher_test$p.value,  
                                        CI_Lower = fisher_test$conf.int[1],  
                                        CI_Upper = fisher_test$conf.int[2]))  
}  

#
results <- results %>% 
  mutate(  
      FEATURE = factor(FEATURE, levels = FEATURE[order(Odds_Ratio, decreasing = TRUE)]),
      bar_start = ifelse(Odds_Ratio >= 1, 1, Odds_Ratio),  
      bar_end = ifelse(Odds_Ratio>= 1,Odds_Ratio, 1),  
      Direction = ifelse(Odds_Ratio >= 1, "Above", "Below"),
      p_label = dplyr::case_when(
      P_Value < 1e-3 ~ "***",
      P_Value < 1e-2 ~ "**",
      P_Value < 5e-2 ~ "*",
      TRUE           ~ "ns")
  )  

#
library(ggplot2)
pad <- diff(range(results$CI_Lower, results$CI_Upper)) * 0.03

results <- results %>%
  mutate(
    #
    lbl_y = if_else(Odds_Ratio >= 1, bar_end + pad, bar_start - pad),
    lbl_vjust = if_else(Odds_Ratio >= 1, 0, 1)
  )

p <- ggplot(results, aes(x = FEATURE)) +
  geom_rect(aes(xmin = as.numeric(FEATURE) - 0.35,
                xmax = as.numeric(FEATURE) + 0.35,
                ymin = bar_start, ymax = bar_end, fill = Direction)) +
  geom_errorbar(aes(x = as.numeric(FEATURE), ymin = CI_Lower, ymax = CI_Upper),
                width = 0.1, color = "black") +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  geom_text(aes(x = as.numeric(FEATURE), y = lbl_y, label = p_label, vjust = lbl_vjust),
            size = 4, color = "black") +
  scale_x_discrete() + 
  scale_fill_manual(values = c("Above" = "#E31A1C", "Below" = "#225EA8")) +
  scale_y_continuous(
  breaks = seq(0.5, max(results$CI_Upper)+1, by = 0.5),
  limits = c(min(results$CI_Lower)*0.9, max(results$CI_Upper)+1)) +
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
  labs(title = "", x = "Chromatin feature (from ENCODE stomach)", y = "OR (compared with non-caSNPs)")

#
setwd("/data1/gy/ATAC_for_review/FigureS16G&H/output")
ggsave(p, file="89sample_caQTL_FDR0.1.SNP.ENCODE_feature.enrichment.barplot.pdf", width = 10, height = 6)  #FigureS16H
q()