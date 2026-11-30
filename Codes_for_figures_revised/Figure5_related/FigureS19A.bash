################################
###########FigureS19A###########
################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
####input
caQTL_eQTL_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/caQTL_eQTL_coloc_200kb_1MB_PPH4_0.5.chr1_22.csv")
caQTL_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.txt")
eQTL_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/262sample_ciseQTL_1MB_result.cis_qtl_pairs.chr1_22.with_symbol.for_caQTL_eQTL_coloc.txt")

####################caQTL
#
caQTL_coloc=subset(caQTL_coloc,OCR %in% caQTL_eQTL_coloc$Peak)
eQTL_coloc=subset(eQTL_coloc,gene_id %in% caQTL_eQTL_coloc$Geneid) 

#####################
caQTL_eQTL_coloc=left_join(caQTL_eQTL_coloc,caQTL_coloc,by=c("Peak"="OCR","coloc_topSNP_caqtlID"="caqtlID"))
caQTL_eQTL_coloc=left_join(caQTL_eQTL_coloc,eQTL_coloc,by=c("Geneid"="gene_id","coloc_topSNP_caqtlID"="caqtlID"))
dim(caQTL_eQTL_coloc)
#[1] 2006   22
caQTL_eQTL_coloc$pair=paste0(caQTL_eQTL_coloc$Peak,"~",caQTL_eQTL_coloc$Geneid)
dim(caQTL_eQTL_coloc)
#[1] 2006   23
#
caQTL_eQTL_coloc <- caQTL_eQTL_coloc[complete.cases(caQTL_eQTL_coloc), ]  
dim(caQTL_eQTL_coloc)
#[1] 2006   23

#
library(Rmpfr)
precise_cor_p <- function(x, y, prec = 256) {
  res <- cor.test(x, y, method = "pearson")
  t_mpfr <- mpfr(abs(res$statistic), precBits = prec)
  #
  p_mpfr <- 2 * pnorm(-t_mpfr, lower.tail = TRUE)
  list(r = res$estimate, t = res$statistic, df = res$parameter,
       p_precise = p_mpfr)
}
res=precise_cor_p(caQTL_eQTL_coloc$beta_caqtl, caQTL_eQTL_coloc$beta_eqtl_aligned)
format(res$p_precise, format = "e", digits = 3)
#[1] "2.32e-78"

#########################
library(ggplot2)  
library(ggpubr)  
pph_threshold=0.5
##
p1 <- ggplot(caQTL_eQTL_coloc, aes(x = beta_caqtl, y = beta_eqtl_aligned)) +  
    geom_point(color = "#D53E4F") +
    geom_smooth(method = 'lm', se = FALSE) +
    theme_bw() +  
    theme(  
      panel.grid = element_blank(),  
      panel.border = element_blank(),  
      axis.line = element_blank()  
    ) +  
    labs(x = "caQTL effect size of coloc top SNP", y = "eQTL effect size of coloc top SNP") +  
    stat_cor(method = "pearson", label.sep = "\n", r.digits = 3, p.digits = 3,   
             position = "identity", label.x = 1.0, label.y = 1.45) +  
    geom_vline(xintercept = 0, linetype = "solid", color = "black") +  
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +  
    coord_cartesian(xlim = c(-1.6, 1.6), ylim = c(-1.6, 1.6))
  
#
dir.create("/data1/gy/ATAC_for_review/FigureS19A/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS19A/output")
ggsave(filename = paste0("caQTL_eQTL_coloc_PPH4_", pph_threshold, ".coloc_top_SNP.caQTL_eQTL_beta.with_ambiguous.corplot.pdf"), plot = p1, width = 5, height = 5)  ##FigureS19A

##########################
#######2.concordance######
##########################
library(data.table)  

# Ensure the data is a data.table  
caQTL_eQTL_coloc <- as.data.table(caQTL_eQTL_coloc)   

# Define the function to analyze quadrants  
analyze_quadrants <- function(data) {  
  data[, quadrant := ifelse(beta_caqtl > 0 & beta_eqtl_aligned > 0, "Q1",  
                           ifelse(beta_caqtl > 0 & beta_eqtl_aligned < 0, "Q2",  
                                  ifelse(beta_caqtl < 0 & beta_eqtl_aligned < 0, "Q3",  
                                         ifelse(beta_caqtl < 0 & beta_eqtl_aligned > 0, "Q4",  
                                                "On Axis"))))]  
  
  # Count occurrences in each quadrant  
  quadrant_counts <- table(data$quadrant)  
  return(quadrant_counts)  
}  

# Analyze quadrants for each dataset  
quadrant_results <- analyze_quadrants(caQTL_eQTL_coloc)  

# Print the results  
print("Quadrant Results for Original Data:")  
print(quadrant_results)  
# Q1  Q2  Q3  Q4 
#549 181 876 400
q()
