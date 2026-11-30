####################
######Figure2G######
####################
##############################
###1. Cluster1-3 bam config###
##############################
mkdir -p /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/IGV_track/merged_bam
cd /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/IGV_track/merged_bam
##
/Public/gaoyun/software/R-4.2.0/bin/R
rm(list = ls())
library(data.table)
baseline=fread("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM_consensus_heatmap/95sample_TMM_log2.exp.ConsensusClusterPlus.kmeans_3cluster.baseline.csv")
baseline$bam=paste0("/data1/gy/ATACseq_RWAS/ATACseq/bam/",baseline$ID,".last.shift.sort.bam")
table(baseline$Cluster)
#Cluster1 Cluster2 Cluster3 
#      32       39       24
baseline_cluster1=subset(baseline,Cluster == "Cluster1")
baseline_cluster2=subset(baseline,Cluster == "Cluster2")
baseline_cluster3=subset(baseline,Cluster == "Cluster3")
write.table(baseline_cluster1[,22],"Cluster1.last.shift.sort.bam.config",sep="\t",quote=F,row.names=F,col.names=F)
write.table(baseline_cluster2[,22],"Cluster2.last.shift.sort.bam.config",sep="\t",quote=F,row.names=F,col.names=F)
write.table(baseline_cluster3[,22],"Cluster3.last.shift.sort.bam.config",sep="\t",quote=F,row.names=F,col.names=F)
q()



######################################
###2.subsample ~240M pair-end reads###
######################################
cd /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/IGV_track/merged_bam
conda activate /Public/gaoyun/miniconda3/envs/ATACseq
##Cluster1
samtools merge \
32sample_Cluster1.merged.last.shift.bam \
$(cat Cluster1.last.shift.sort.bam.config)
##Cluster2
samtools merge \
39sample_Cluster2.merged.last.shift.bam \
$(cat Cluster2.last.shift.sort.bam.config)
##Cluster3
samtools merge \
24sample_Cluster3.merged.last.shift.bam \
$(cat Cluster3.last.shift.sort.bam.config)


##################
##Cluster1
samtools flagstat 32sample_Cluster1.merged.last.shift.bam
#2211807570 + 0 paired in sequencing
##Cluster2
samtools flagstat 39sample_Cluster2.merged.last.shift.bam
#2681503412 + 0 paired in sequencing
##Cluster3
samtools flagstat 24sample_Cluster3.merged.last.shift.bam
#1673274688 + 0 paired in sequencing


##################~240M pair-end reads
##Cluster1
samtools view -bs 0.109 32sample_Cluster1.merged.last.shift.bam > 32sample_Cluster1.sub0.109.merged.last.shift.bam
samtools sort -@ 10 32sample_Cluster1.sub0.109.merged.last.shift.bam -o 32sample_Cluster1.sub0.109.merged.last.shift.sort.bam
samtools index 32sample_Cluster1.sub0.109.merged.last.shift.sort.bam
rm 32sample_Cluster1.merged.last.shift.bam
rm 32sample_Cluster1.sub0.109.merged.last.shift.bam
samtools flagstat 32sample_Cluster1.sub0.109.merged.last.shift.sort.bam
#241068474 + 0 paired in sequencing
##Cluster2
samtools view -bs 0.09 39sample_Cluster2.merged.last.shift.bam > 39sample_Cluster2.sub0.09.merged.last.shift.bam
samtools sort -@ 10 39sample_Cluster2.sub0.09.merged.last.shift.bam -o 39sample_Cluster2.sub0.09.merged.last.shift.sort.bam
samtools index 39sample_Cluster2.sub0.09.merged.last.shift.sort.bam
rm 39sample_Cluster2.merged.last.shift.bam
rm 39sample_Cluster2.sub0.09.merged.last.shift.bam
samtools flagstat 39sample_Cluster2.sub0.09.merged.last.shift.sort.bam
#239498262 + 0 paired in sequencing
##Cluster3
samtools view -bs 0.143 24sample_Cluster3.merged.last.shift.bam > 24sample_Cluster3.sub0.143.merged.last.shift.bam
samtools sort -@ 5 24sample_Cluster3.sub0.143.merged.last.shift.bam -o 24sample_Cluster3.sub0.143.merged.last.shift.sort.bam
samtools index 24sample_Cluster3.sub0.143.merged.last.shift.sort.bam
rm 24sample_Cluster3.merged.last.shift.bam
rm 24sample_Cluster3.sub0.143.merged.last.shift.bam
samtools flagstat 24sample_Cluster3.sub0.143.merged.last.shift.sort.bam
#239309318 + 0 paired in sequencing

##bigwig
cd /data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/IGV_track/merged_bam
mkdir -p ../bigwig
bamCoverage -p 20 --normalizeUsing CPM -b 32sample_Cluster1.sub0.109.merged.last.shift.sort.bam -o ../bigwig/32sample_Cluster1.sub0.109.merged.last.shift.sort.bw
bamCoverage -p 20 --normalizeUsing CPM -b 39sample_Cluster2.sub0.09.merged.last.shift.sort.bam -o ../bigwig/39sample_Cluster2.sub0.09.merged.last.shift.sort.bw
bamCoverage -p 20 --normalizeUsing CPM -b 24sample_Cluster3.sub0.143.merged.last.shift.sort.bam -o ../bigwig/24sample_Cluster3.sub0.143.merged.last.shift.sort.bw
########################WashU genome track