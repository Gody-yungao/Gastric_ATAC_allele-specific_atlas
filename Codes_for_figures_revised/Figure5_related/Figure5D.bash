#########################
########Figure5D#########
#########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
distal_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_distal_result_anno/caQTL_eQTL_coloc_200kb_1MB_PPH4_0.5.all_pair.distal.TAD_loop_ABC_anno.csv")
distal_coloc_control=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_distal_result_anno/caQTL_eQTL_coloc_200kb_1MB_PPH4_below0.5.all_pair.distal.TAD_loop_ABC_anno.csv")
##
#
distal_coloc$group <- "colocalized"
distal_coloc_control$group <- "non-colocalized"
all_dat <- rbindlist(list(distal_coloc, distal_coloc_control), use.names = TRUE, fill = TRUE)
results=data.frame()
#
for (feature in c("loop_anno", "TAD_anno", "ABC_anno")) {
  #
  tab <- table(factor(all_dat[[feature]], levels = c(TRUE, FALSE)), all_dat$group)
  fisher_test <- fisher.test(tab)
  results <- rbind(results, data.frame(FEATURE = feature,  
                                        Odds_Ratio = fisher_test$estimate,  
                                        P_Value = fisher_test$p.value,  
                                        CI_Lower = fisher_test$conf.int[1],  
                                        CI_Upper = fisher_test$conf.int[2]))  
}
#
dir.create("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_distal_result_anno/enrichment")
write.csv(results, "/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_distal_result_anno/enrichment/enrichment_result.csv", row.names = F,quote=F) 
#
head(results)
#              FEATURE Odds_Ratio       P_Value CI_Lower CI_Upper
#odds ratio  loop_anno   2.460820  6.300664e-30 2.129912 2.832722
#odds ratio1  TAD_anno   4.860498 1.259133e-218 4.412037 5.355668
#odds ratio2  ABC_anno   6.640022 1.066631e-171 5.921470 7.435974

#
results[, FEATURE := factor(FEATURE, levels = FEATURE)]

#
results[, sig := fifelse(P_Value < 0.001, "***",
                  fifelse(P_Value < 0.01,  "**",
                  fifelse(P_Value < 0.05,  "*",  "ns")))]

#
rng <- range(results$CI_Upper, na.rm = TRUE)
y_margin <- diff(rng) * 0.05
results[, y_pos := CI_Upper + y_margin]

#
ann_dt <- results 

colors <- c(loop_anno="#FDD0A2", TAD_anno="#FDAE6B", ABC_anno="#FD8D3C")

##
dir.create("/data1/gy/ATAC_for_review/Figure5D/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/Figure5D/output")
##
p <- ggplot(results, aes(x = FEATURE, y = Odds_Ratio, fill = FEATURE)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper), width = 0.15, color = "black") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  #
  geom_text(data = ann_dt,
            aes(x = FEATURE, y = y_pos, label = sig),
            inherit.aes = FALSE, vjust = 0, size = 4) +
  #
  expand_limits(y = max(ann_dt$y_pos, na.rm = TRUE) * 1.05) +
  scale_fill_manual(values = colors, guide = "none") +
  labs(x = "Methods", y = "Odds Ratio (OR)") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )
ggsave(p,file="enrichment_result.barplot_forestplot.pdf",width=4,height=5.5) ##Figure5D
q()