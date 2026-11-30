##########################
########FigureS25J########
##########################
#######################################################
########1.DiffBind: diff GATA4 binding analysis########
#######################################################
conda activate /Public/gaoyun/miniconda3/envs/diffbind
mkdir /data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/diff_peak/GATA4
R
library(DiffBind)
rm(list = ls())
setwd("/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/diff_peak/GATA4")

##############################
SampleID <- c(paste("MKN45",1:2,sep = "-"),paste("AGS",1:2,sep = "-"))
Tissue <- rep("cell",times = 4)
Factor <- rep(NA,times = 4)
Condition <- rep(NA,times = 4)
Treatment <- rep(c("MKN45","AGS"),c(2,2))
Replicate <- rep(1:2,length = 4)
PeakCaller <- rep("narrow",times = 4)

bam_file_path <- "/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/mapping"
bamReads <- c(paste(bam_file_path,"MKN45-CT-GATA4-rep1.last.sort.bam",sep = "/"),
              paste(bam_file_path,"MKN45-CT-GATA4-rep2.last.sort.bam",sep = "/"),
              paste(bam_file_path,"AGS-CT-GATA4-rep1.last.sort.bam",sep = "/"),
              paste(bam_file_path,"AGS-CT-GATA4-rep2.last.sort.bam",sep = "/"))

peak_file_path <- "/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/macs2_peak"
Peaks <- c(paste(peak_file_path,"MKN45-CT-GATA4-rep1_peaks.narrowPeak",sep = "/"),
           paste(peak_file_path,"MKN45-CT-GATA4-rep1_peaks.narrowPeak",sep = "/"),
           paste(peak_file_path,"AGS-CT-GATA4-rep1_peaks.narrowPeak",sep = "/"),
           paste(peak_file_path,"AGS-CT-GATA4-rep2_peaks.narrowPeak",sep = "/"))

samples <- data.frame(SampleID,Tissue,Factor,Condition,Treatment,Replicate,bamReads,Peaks,PeakCaller)

##############################
gata4 <- dba(sampleSheet = samples,minOverlap = 2)

##############################
gata4_count <- dba.count(gata4,minOverlap = 2,summits=250)
info = dba.show(gata4_count)
libsizes = cbind(LibReads=info$Reads, FRiP=info$FRiP,
                  PeakReads=round(info$Reads * info$FRiP))
rownames(libsizes) = info$ID

##############################
gata4_count_norm <- dba.normalize(gata4_count,normalize=DBA_NORM_LIB)
norm <- dba.normalize(gata4_count_norm, bRetrieve=TRUE)
normlibs <- cbind(FullLibSize=norm$lib.sizes, 
                  NormFacs=norm$norm.factors, 
                  NormLibSize=round(norm$lib.sizes/norm$norm.factors))
rownames(normlibs) <- info$ID

##############################
gata4_diff_contrast <- dba.contrast(gata4_count_norm,
                      minMembers=2,  
                      reorderMeta = list(Treatment="MKN45"))
gata4_diff_contrast
#Design: [~Treatment] | 1 Contrast:
#     Factor Group Samples Group2 Samples2
#1 Treatment   AGS       2  MKN45        2

##############################
gata4_diff <- dba.analyze(gata4_diff_contrast, bRetrieveAnalysis=F)
dba.show(gata4_diff, bContrasts=TRUE)
#Design: [~Treatment] | 3 Contrasts:
#     Factor Group Samples Group2 Samples2 DB.DESeq2
#1 Treatment   AGS       2  MKN45        2     15989
  
#
gata4_diff.DB <- dba.report(gata4_diff,contrast=1)
gata4_diff.DB.DF <- as.data.frame(gata4_diff.DB)

##########################################AGS vs. MKN45
gata4_diff.DB_all <- dba.report(gata4_diff,th=1,method=DBA_DESEQ2, contrast = 1,bCounts=TRUE,bNormalized=TRUE)
gata4_diff.DB_all.DF <- as.data.frame(gata4_diff.DB_all)
gata4_diff.DB_all.DF$peak=paste0(gata4_diff.DB_all.DF$seqnames,":",gata4_diff.DB_all.DF$start,"-",gata4_diff.DB_all.DF$end)
write.table(gata4_diff.DB_all.DF,file = "MKN45vsAGS_GATA4_diff_peaks_CUTTag_all_with_normreadcounts.txt",
            quote = F,sep = "\t",
            row.names = F,col.names = T)
write.table(gata4_diff.DB_all.DF[,c(1:3,16)],file = "MKN45vsAGS_GATA4_diff_peaks_CUTTag_all_with_normreadcounts.bed",
            quote = F,sep = "\t",
            row.names = F,col.names = F)
subset(gata4_diff.DB_all.DF,peak=="chr4:48073108-48073608")  ##rs875179 local peak
#      seqnames    start      end width strand     Conc Conc_AGS Conc_MKN45
#26134     chr4 48073108 48073608   501      * 5.664552 6.574203   2.622499
#         Fold      p.value          FDR AGS.1  AGS.2 MKN45.1 MKN45.2
#26134 3.79751 1.154367e-14 3.728911e-13 79.24 111.34    5.26    7.06
#                        peak
#26134 chr4:48073108-48073608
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
  Value = c( 5.26, 7.06, 79.24, 111.34)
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
    y = "Normalized GATA4-binding read count"  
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
dir.create("/data1/gy/ATAC_for_review/FigureS25J/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS25J/output")
ggsave(p,file="MKN45vsAGS_GATA4_diff_peaks_CUTTag.boxplot.pdf",width=3,height=4) ##FigureS25J
q()
