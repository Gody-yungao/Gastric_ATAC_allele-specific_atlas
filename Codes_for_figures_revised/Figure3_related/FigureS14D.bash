##############################
##########FigureS14D##########
##############################
##############################################################
#############GSEA in 230sample scRNAseq epithelium############
##############################################################
mkdir -p /data1/gy/multistage_RNAseq/2study_scRNA/GSEA
conda activate GSVA
R
library(data.table)
library(GSEABase)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
#################################
#############i.IMvsSG############
#################################
data <- read.delim("/data1/gy/multistage_RNAseq/2study_scRNA/IM_vs_NAG.NJMU_230sample.minpct0.05.celllevel.diffresult.txt",header=T)
dim(data)
#[1] 8887    6
data <- na.omit(data)
dim(data)
#[1] 8887    6
##
IDs_SYMBOL_and_ENTREZID <- bitr(geneID = data$gene, 
                                fromType = "SYMBOL", 
                                toType = "ENTREZID", 
                                OrgDb = "org.Hs.eg.db")

data$EZTREZID <- IDs_SYMBOL_and_ENTREZID[match(data$gene,IDs_SYMBOL_and_ENTREZID$SYMBOL),2]
dim(data)
#[1] 8887    7
data <- na.omit(data)
dim(data)
#[1] 8300    7

########
#
duplicated_rows <- duplicated(data$EZTREZID) | duplicated(data$gene)
#
data_unique <- data[!duplicated_rows, ]
dim(data_unique)
#[1] 8300    7

####
data_unique <- data_unique[order(data_unique$avg_log2FC,decreasing = T),]
####
gene_list <- data_unique$avg_log2FC
names(gene_list) <- data_unique$EZTREZID
gene_list <- gene_list[!is.na(names(gene_list))]
length(gene_list)
#[1] 8300

#########################HALLMARK
Hallmark <- read.gmt("/data1/gy/public/GSEA_geneset_new/h.all.v2024.1.Hs.entrez.gmt")
Hallmark_list = split(Hallmark$gene, Hallmark$term)
#
GSEA_enrichment_hallmark <- GSEA(gene_list,
                        TERM2GENE = Hallmark,
                        pvalueCutoff = 1,
                        minGSSize = 10,
                        maxGSSize = 500,
                        eps = 0,
                        pAdjustMethod = "BH")
GSEA_enrichment_hallmark_final = setReadable(GSEA_enrichment_hallmark, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")

##
GSEA_enrichment_hallmark_final_table <- GSEA_enrichment_hallmark_final@result
dim(GSEA_enrichment_hallmark_final_table)
#[1] 50 11
write.csv(GSEA_enrichment_hallmark_final_table,"/data1/gy/multistage_RNAseq/2study_scRNA/GSEA/IM_vs_NAG.NJMU_230sample.HALLMARK.GSEA_result.csv",row.names=F)

##################HALLMARK_APICAL_JUNCTION
p=gseaplot2(GSEA_enrichment_hallmark_final, geneSetID = "HALLMARK_APICAL_JUNCTION", pvalue_table = T,color = "#66A61E",subplots = 1:2,rel_heights = c(1.5, 0.3))
dir.create("/data1/gy/ATAC_for_review/FigureS14D/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS14D/output")
ggsave(p,filename="IM_vs_NAG.NJMU_230sample.HALLMARK_APICAL_JUNCTION.GSEAplot.pdf",height=2.5,width=4)   ##FigureS14D(left)

##################################
#############ii.IMvsAG############
##################################
data <- read.delim("/data1/gy/multistage_RNAseq/2study_scRNA/IM_vs_CAG.NJMU_230sample.minpct0.05.celllevel.diffresult.txt",header=T)
dim(data)
#[1] 9076    6
data <- na.omit(data)
dim(data)
#[1] 9076    6

##
IDs_SYMBOL_and_ENTREZID <- bitr(geneID = data$gene, 
                                fromType = "SYMBOL", 
                                toType = "ENTREZID", 
                                OrgDb = "org.Hs.eg.db")

data$EZTREZID <- IDs_SYMBOL_and_ENTREZID[match(data$gene,IDs_SYMBOL_and_ENTREZID$SYMBOL),2]
dim(data)
#[1] 9076    7
data <- na.omit(data)
dim(data)
#[1] 8423    7

########
#
duplicated_rows <- duplicated(data$EZTREZID) | duplicated(data$gene)
#
data_unique <- data[!duplicated_rows, ]
dim(data_unique)
#[1] 8423    7

####
data_unique <- data_unique[order(data_unique$avg_log2FC,decreasing = T),]
####
gene_list <- data_unique$avg_log2FC
names(gene_list) <- data_unique$EZTREZID
gene_list <- gene_list[!is.na(names(gene_list))]
length(gene_list)
#[1] 8423

#########################HALLMARK
Hallmark <- read.gmt("/data1/gy/public/GSEA_geneset_new/h.all.v2024.1.Hs.entrez.gmt")
Hallmark_list = split(Hallmark$gene, Hallmark$term)
#
GSEA_enrichment_hallmark <- GSEA(gene_list,
                        TERM2GENE = Hallmark,
                        pvalueCutoff = 1,
                        minGSSize = 10,
                        maxGSSize = 500,
                        eps = 0,
                        pAdjustMethod = "BH")
GSEA_enrichment_hallmark_final = setReadable(GSEA_enrichment_hallmark, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")

##
GSEA_enrichment_hallmark_final_table <- GSEA_enrichment_hallmark_final@result
dim(GSEA_enrichment_hallmark_final_table)
#[1] 50 11
write.csv(GSEA_enrichment_hallmark_final_table,"/data1/gy/multistage_RNAseq/2study_scRNA/GSEA/IM_vs_CAG.NJMU_230sample.HALLMARK.GSEA_result.csv",row.names=F)

##################HALLMARK_APICAL_JUNCTION
p=gseaplot2(GSEA_enrichment_hallmark_final, geneSetID = "HALLMARK_APICAL_JUNCTION", pvalue_table = T,color = "#66A61E",subplots = 1:2,rel_heights = c(1.5, 0.3))
setwd("/data1/gy/ATAC_for_review/FigureS14D/output")
ggsave(p,filename="IM_vs_CAG.NJMU_230sample.HALLMARK_APICAL_JUNCTION.GSEAplot.pdf",height=2.5,width=4)   ##FigureS14D(right)
q()
