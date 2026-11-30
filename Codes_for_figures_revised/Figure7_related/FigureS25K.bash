##########################
########FigureS25K########
##########################
#######################################################
########1.DiffBind: diff GATA6 binding analysis########
#######################################################
conda activate /Public/gaoyun/miniconda3/envs/diffbind
mkdir /data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/diff_peak/GATA6
R
library(DiffBind)
rm(list = ls())
setwd("/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/diff_peak/GATA6")

##############################
SampleID <- c(paste("MKN45",1:2,sep = "-"),paste("AGS",1:2,sep = "-"))
Tissue <- rep("cell",times = 4)
Factor <- rep(NA,times = 4)
Condition <- rep(NA,times = 4)
Treatment <- rep(c("MKN45","AGS"),c(2,2))
Replicate <- rep(1:2,length = 4)
PeakCaller <- rep("narrow",times = 4)

bam_file_path <- "/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/mapping"
bamReads <- c(paste(bam_file_path,"MKN45-CT-GATA6-rep1.last.sort.bam",sep = "/"),
              paste(bam_file_path,"MKN45-CT-GATA6-rep2.last.sort.bam",sep = "/"),
              paste(bam_file_path,"AGS-CT-GATA6-rep1.last.sort.bam",sep = "/"),
              paste(bam_file_path,"AGS-CT-GATA6-rep2.last.sort.bam",sep = "/"))

peak_file_path <- "/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/macs2_peak"
Peaks <- c(paste(peak_file_path,"MKN45-CT-GATA6-rep1_peaks.narrowPeak",sep = "/"),
           paste(peak_file_path,"MKN45-CT-GATA6-rep1_peaks.narrowPeak",sep = "/"),
           paste(peak_file_path,"AGS-CT-GATA6-rep1_peaks.narrowPeak",sep = "/"),
           paste(peak_file_path,"AGS-CT-GATA6-rep2_peaks.narrowPeak",sep = "/"))

samples <- data.frame(SampleID,Tissue,Factor,Condition,Treatment,Replicate,bamReads,Peaks,PeakCaller)

##############################
gata6 <- dba(sampleSheet = samples,minOverlap = 2)

##############################
gata6_count <- dba.count(gata6,minOverlap = 2,summits=250)
info = dba.show(gata6_count)
libsizes = cbind(LibReads=info$Reads, FRiP=info$FRiP,
                  PeakReads=round(info$Reads * info$FRiP))
rownames(libsizes) = info$ID

##############################
gata6_count_norm <- dba.normalize(gata6_count,normalize=DBA_NORM_LIB)
norm <- dba.normalize(gata6_count_norm, bRetrieve=TRUE)
normlibs <- cbind(FullLibSize=norm$lib.sizes, 
                  NormFacs=norm$norm.factors, 
                  NormLibSize=round(norm$lib.sizes/norm$norm.factors))
rownames(normlibs) <- info$ID

##############################
gata6_diff_contrast <- dba.contrast(gata6_count_norm,
                      minMembers=2,  
                      reorderMeta = list(Treatment="MKN45"))
gata6_diff_contrast
#Design: [~Treatment] | 1 Contrast:
#     Factor Group Samples Group2 Samples2
#1 Treatment   AGS       2  MKN45        2

##############################
gata6_diff <- dba.analyze(gata6_diff_contrast, bRetrieveAnalysis=F)
dba.show(gata6_diff, bContrasts=TRUE)
#Design: [~Treatment] | 3 Contrasts:
#     Factor Group Samples Group2 Samples2 DB.DESeq2
#1 Treatment   AGS       2  MKN45        2     36289
  
#
gata6_diff.DB <- dba.report(gata6_diff,contrast=1)
gata6_diff.DB.DF <- as.data.frame(gata6_diff.DB)

##########################################AGS vs. MKN45
gata6_diff.DB_all <- dba.report(gata6_diff,th=1,method=DBA_DESEQ2, contrast = 1,bCounts=TRUE,bNormalized=TRUE)
gata6_diff.DB_all.DF <- as.data.frame(gata6_diff.DB_all)
gata6_diff.DB_all.DF$peak=paste0(gata6_diff.DB_all.DF$seqnames,":",gata6_diff.DB_all.DF$start,"-",gata6_diff.DB_all.DF$end)
write.table(gata6_diff.DB_all.DF,file = "MKN45vsAGS_GATA6_diff_peaks_CUTTag_all_with_normreadcounts.txt",
            quote = F,sep = "\t",
            row.names = F,col.names = T)
write.table(gata6_diff.DB_all.DF[,c(1:3,16)],file = "MKN45vsAGS_GATA6_diff_peaks_CUTTag_all_with_normreadcounts.bed",
            quote = F,sep = "\t",
            row.names = F,col.names = F)
subset(gata6_diff.DB_all.DF,peak=="chr4:48073081-48073581")
#      seqnames    start      end width strand     Conc Conc_AGS Conc_MKN45
#35788     chr4 48073081 48073581   501      * 7.204817 8.073472   4.682317
#          Fold     p.value         FDR  AGS.1  AGS.2 MKN45.1 MKN45.2
#35788 3.345112 1.92489e-27 7.41898e-26 228.43 310.32   23.89   27.46
#                        peak
#35788 chr4:48073081-48073581
q()

########################################
########2. boxplot for MKN45 AGS########
########################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(ggplot2)
library(ggpubr)
#
dt <- data.frame(
  Group = c("MKN45", "MKN45", "AGS", "AGS"),
  Value = c( 23.89, 27.46, 228.43, 310.32)
)

#
dt$Group <- factor(dt$Group, levels = c("MKN45", "AGS"))

#
comparisons <- list( c("MKN45", "AGS"))

#######
p <- ggplot(dt, aes(x = Group, y = Value)) +  
  geom_boxplot(  
    aes(color = Group),   
    fill = "white",  
    width = 0.6,  
    outlier.shape = NA  
  ) +  
  stat_compare_means(  
    comparisons = comparisons,  
    method = "t.test",  
    label = "p.format",
    label.sep = " ", 
    step.increase = 0.15,
    size = 3.5,
    vjust = 0.5
  ) +  
 #
  scale_color_manual(values = c("MKN45" = "#398B70",
                                "AGS"  = "#61B096")) +  
#
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(  
    x = "",  
    y = "Normalized GATA6-binding read count"  
  ) 
  
p <- p +
    theme(  
    #
    panel.border = element_blank(),  
    
    #
    axis.line = element_line(color = "black", linewidth = 0.3),  
    axis.ticks = element_line(color = "black", linewidth = 0.3),  
    
    #
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.background = element_blank(),  
    strip.background = element_rect(fill = "#F0F0F0"),  
    strip.text = element_text(  
      size = 8.5,   
      face = "bold",  
      margin = margin(2,0,2,0)  
    ),  
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8),  
    axis.text.y = element_text(size = 8),  
    legend.position = "none"  
  ) 
##
dir.create("/data1/gy/ATAC_for_review/FigureS25K/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS25K/output")
ggsave(p,file="MKN45vsAGS_GATA6_diff_peaks_CUTTag.boxplot.pdf",width=3,height=4) ##FigureS25K
q()
