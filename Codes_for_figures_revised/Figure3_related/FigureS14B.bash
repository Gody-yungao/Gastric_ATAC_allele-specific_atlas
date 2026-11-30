##############################
##########FigureS14B##########
##############################
##############################################
#############GSEA in YES 262sample############
##############################################
mkdir -p /data1/gy/multistage_RNAseq/yangzhou262/GSEA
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
data <- read.delim("/data1/gy/multistage_RNAseq/yangzhou262/diff_gene_result.txt",header=T)
data=subset(data,class1=="IM" & class2=="SG")
data$gene_id=substr(data$gene_id,1,15)
head(data)
dim(data)
#[1] 20051     8
data <- na.omit(data)
dim(data)
#[1] 20051     8

##
IDs_ENSEMBL_and_ENTREZID <- bitr(geneID = data$gene_id, 
                                fromType = "ENSEMBL", 
                                toType = "ENTREZID", 
                                OrgDb = "org.Hs.eg.db")
IDs_ENSEMBL_and_SYMBOL <- bitr(geneID = data$gene_id, 
                                fromType = "ENSEMBL", 
                                toType = "SYMBOL", 
                                OrgDb = "org.Hs.eg.db")

data$EZTREZID <- IDs_ENSEMBL_and_ENTREZID[match(data$gene_id,IDs_ENSEMBL_and_ENTREZID$ENSEMBL),2]
data$SYMBOL <- IDs_ENSEMBL_and_SYMBOL[match(data$gene_id,IDs_ENSEMBL_and_SYMBOL$ENSEMBL),2]
dim(data)
#[1] 20051    10
data <- na.omit(data)
dim(data)
#[1] 16974    10

########
#
duplicated_rows <- duplicated(data$EZTREZID) | duplicated(data$SYMBOL)
#
data_unique <- data[!duplicated_rows, ]
dim(data_unique)
#[1] 16956    10

####
data_unique <- data_unique[order(data_unique$log2FoldChange,decreasing = T),]
####
gene_list <- data_unique$log2FoldChange
names(gene_list) <- data_unique$EZTREZID
gene_list <- gene_list[!is.na(names(gene_list))]
length(gene_list)
#[1] 16956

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
write.csv(GSEA_enrichment_hallmark_final_table,"/data1/gy/multistage_RNAseq/yangzhou262/GSEA/IMvsSG.HALLMARK.GSEA_result.csv",row.names=F)

##################HALLMARK_APICAL_JUNCTION
p=gseaplot2(GSEA_enrichment_hallmark_final, geneSetID = "HALLMARK_APICAL_JUNCTION", pvalue_table = T,color = "#66A61E",subplots = 1:2,rel_heights = c(1.5, 0.3))
dir.create("/data1/gy/ATAC_for_review/FigureS14B/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS14B/output")
ggsave(p,filename="IMvsSG.HALLMARK_APICAL_JUNCTION.GSEAplot.pdf",height=2.5,width=4) ##FigureS14B(left)

##################################
#############ii.IMvsAG############
##################################
data <- read.delim("/data1/gy/multistage_RNAseq/yangzhou262/diff_gene_result.txt",header=T)
data=subset(data,class1=="IM" & class2=="AG")
data$gene_id=substr(data$gene_id,1,15)
head(data)
dim(data)
#[1] 20051     8
data <- na.omit(data)
dim(data)
#[1] 20051     8

##
IDs_ENSEMBL_and_ENTREZID <- bitr(geneID = data$gene_id, 
                                fromType = "ENSEMBL", 
                                toType = "ENTREZID", 
                                OrgDb = "org.Hs.eg.db")
IDs_ENSEMBL_and_SYMBOL <- bitr(geneID = data$gene_id, 
                                fromType = "ENSEMBL", 
                                toType = "SYMBOL", 
                                OrgDb = "org.Hs.eg.db")

data$EZTREZID <- IDs_ENSEMBL_and_ENTREZID[match(data$gene_id,IDs_ENSEMBL_and_ENTREZID$ENSEMBL),2]
data$SYMBOL <- IDs_ENSEMBL_and_SYMBOL[match(data$gene_id,IDs_ENSEMBL_and_SYMBOL$ENSEMBL),2]
dim(data)
#[1] 20051    10
data <- na.omit(data)
dim(data)
#[1] 16974    10

########
#
duplicated_rows <- duplicated(data$EZTREZID) | duplicated(data$SYMBOL)
#
data_unique <- data[!duplicated_rows, ]
dim(data_unique)
#[1] 16956    10

####
data_unique <- data_unique[order(data_unique$log2FoldChange,decreasing = T),]
####
gene_list <- data_unique$log2FoldChange
names(gene_list) <- data_unique$EZTREZID
gene_list <- gene_list[!is.na(names(gene_list))]
length(gene_list)
#[1] 16956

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
write.csv(GSEA_enrichment_hallmark_final_table,"/data1/gy/multistage_RNAseq/yangzhou262/GSEA/IMvsAG.HALLMARK.GSEA_result.csv",row.names=F)

##################HALLMARK_APICAL_JUNCTION
p=gseaplot2(GSEA_enrichment_hallmark_final, geneSetID = "HALLMARK_APICAL_JUNCTION", pvalue_table = T,color = "#66A61E",subplots = 1:2,rel_heights = c(1.5, 0.3))
setwd("/data1/gy/ATAC_for_review/FigureS14B/output")
ggsave(p,filename="IMvsAG.HALLMARK_APICAL_JUNCTION.GSEAplot.pdf",height=2.5,width=4) ##FigureS14B(right)
q()