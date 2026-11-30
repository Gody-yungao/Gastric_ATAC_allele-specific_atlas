#####################################################
############caQTL-bulk eQTL colocalization###########
#####################################################
#######################
####1.bulk eQTL file###
#############/3########
bcftools query -f '%ID\t%REF\t%ALT\n' /data1/RNAseq/262samples/262geno.all.chr.Rsq03.MAF01.G05.M05.Hwe6e.vcf.gz > /data1/gy/262_eQTL_final_result/262geno.all.chr.Rsq03.MAF01.G05.M05.Hwe6e.snp_info.txt
#########
/Public/gaoyun/software/R-4.2.0/bin/R
###################GTF
gtf <- rtracklayer::import('/data1/gy/public/gtf/gencode.v29lift37.annotation.gtf')
gtf <- as.data.frame(gtf)
gtf<- dplyr::select(gtf,c(gene_name,gene_id))#,gene_biotype
gtf<-unique(gtf)

###################eQTL
library(tidyfst) 
library(fst) 
data <- read_fst("/data1/gy/262_eQTL_final_result/262sample_eqtl.cis_qtl_pairs.all.chr.fst")  
library(data.table)
data=as.data.table(data)
###################symbol
library(dplyr)  
#
gtf <- gtf %>%  
  mutate(gene_id = sub("_.*$", "", gene_id))
#
data <- data %>%  
  left_join(gtf, by = c("phenotype_id" = "gene_id"))
###################SNP REF&ALT
snp_info=fread("/data1/gy/262_eQTL_final_result/262geno.all.chr.Rsq03.MAF01.G05.M05.Hwe6e.snp_info.txt",header=F) 
colnames(snp_info)=c("SNPid","REF","ALT")
data <- data %>%  
  left_join(snp_info, by = c("variant_id" = "SNPid")) 
data=data[,c(1,2,11,12,3:10)]
####################
fwrite(data,"/data1/gy/262_eQTL_final_result/262sample_eqtl.cis_qtl_pairs.with_symbol.all.chr.txt",col.names=T,row.names=F,quote=F,sep="\t")
data_maf0.01=subset(data,data$af<=0.99 & data$af>=0.01)
data_maf0.01$FDR=p.adjust(data_maf0.01$pval_nominal,method="BH")
fwrite(data_maf0.01,"/data1/gy/262_eQTL_final_result/262sample_eqtl.cis_qtl_pairs.maf0.01.with_FDR.with_symbol.all.chr.txt",col.names=T,row.names=F,quote=F,sep="\t")
data_maf0.01_FDR0.05=subset(data_maf0.01,data_maf0.01$FDR<0.05)
dim(data_maf0.01_FDR0.05)
#[1] 882465     13
length(unique(data_maf0.01_FDR0.05$phenotype_id)) ##eGene
#[1] 11232
fwrite(data_maf0.01_FDR0.05,"/data1/gy/262_eQTL_final_result/262sample_eqtl.cis_qtl_pairs.maf0.01.with_FDR0.05.with_symbol.all.chr.txt",col.names=T,row.names=F,quote=F,sep="\t")
q()

################################################################
######2.Extract SNPs shared by the eQTL and caQTL datasets######
################################################################
mkdir -p /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input
mkdir -p /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/per_chr
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
#########################################eQTL
eqtl=fread("/data1/gy/262_eQTL_final_result/262sample_eqtl.cis_qtl_pairs.maf0.01.with_FDR.with_symbol.all.chr.txt")
eqtl=eqtl[,c("variant_id","af")]
eqtl=unique(eqtl)
dim(eqtl)
#[1] 6543340       2
eqtl[, c("chr", "bp", "Allele1", "Allele2") := tstrsplit(variant_id, ":", fixed = TRUE)]  
eqtl$chrbp=paste0("chr",eqtl$chr,":",eqtl$bp)
colnames(eqtl)[1:2]=c("eqtlID","MAF_eqtl")
##
info=fread("/data1/gy/262_eQTL_final_result/262geno.all.chr.Rsq03.MAF01.G05.M05.Hwe6e.snp_info.txt",header=F)
eqtl=left_join(eqtl,info,by=c("eqtlID"="V1"))
##
eqtl=subset(eqtl,nchar(eQTL_ref)==1 & nchar(eQTL_alt)==1) 
dim(eqtl)
#[1] 6009223       9
eqtl = eqtl[,c('chrbp','eQTL_ref','eQTL_alt','MAF_eqtl','eqtlID')]

###########################################caQTL freq
freq = fread('/data1/gy/ATACseq_RWAS/genotype/from_ASA_CHN100K/ASA_imputed/plink/90sample.ATACseq_noDup_chr1_22_R2_above_0.3.maf0.05_HWE0.000001.IndID.withSNPID.hg19.final.biallelic.SNP.frq')
freq$caqtlID = freq$SNP
freq[, c("chr", "bp", "caQTL_ref", "caQTL_alt") := tstrsplit(SNP, ":", fixed = TRUE)]  
freq$MAF_caqtl=pmin(freq$MAF,1-freq$MAF)
freq = freq[,c('chr','bp','caQTL_ref','caQTL_alt','MAF_caqtl','caqtlID')]
###
freq$chrbp = paste(freq$chr,freq$bp,sep=':')
freq = freq[,c('chrbp','caQTL_ref','caQTL_alt','MAF_caqtl','caqtlID')]

###########################################merge
eqtl = merge(eqtl,freq,by='chrbp')
dim(eqtl)
#[1] 4589687       9
#######
eqtl1 = eqtl[which((eqtl$eQTL_ref == eqtl$caQTL_ref & eqtl$eQTL_alt == eqtl$caQTL_alt) | (eqtl$eQTL_ref == eqtl$caQTL_alt & eqtl$eQTL_alt == eqtl$caQTL_ref)),]
dim(eqtl1)
#[1] 4463066       9
#######
eqtl2 = eqtl[!which((eqtl$eQTL_ref == eqtl$caQTL_ref & eqtl$eQTL_alt == eqtl$caQTL_alt) | (eqtl$eQTL_ref == eqtl$caQTL_alt & eqtl$eQTL_alt == eqtl$caQTL_ref)),]
dim(eqtl2)
#[1] 126621      9
#######
eqtl2$nchar1 = nchar(eqtl2$eQTL_ref) + nchar(eqtl2$eQTL_alt)
eqtl2$nchar2 = nchar(eqtl2$caQTL_ref) + nchar(eqtl2$caQTL_alt)
eqtl2 = eqtl2[which(eqtl2$nchar1 == eqtl2$nchar2),]
eqtl2_1 = eqtl2[which(eqtl2$nchar1 == 2),] 
eqtl2_2 = eqtl2[which(eqtl2$nchar1 > 2),] 
eqtl2_1 = eqtl2_1[which(eqtl2_1$eQTL_ref != eqtl2_1$caQTL_ref & eqtl2_1$eQTL_alt != eqtl2_1$caQTL_alt & 
                        eqtl2_1$eQTL_ref != eqtl2_1$caQTL_alt & eqtl2_1$eQTL_alt != eqtl2_1$caQTL_ref),]
eqtl2_1 = eqtl2_1[,c(1:9)] 
dim(eqtl2_1 )
#[1] 126430      9
#######
eqtl = rbind(eqtl1,eqtl2_1)
dim(eqtl)
#[1] 4589496       9
fwrite(eqtl,"/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/caQTL_eQTL_intersected_SNPlist.txt",col.names=T,row.names=F,quote=F)
q()

##############################################################################
######3.Prepare the caQTL and eQTL coloc input files for the shared SNPs######
##############################################################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
snplist=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/caQTL_eQTL_intersected_SNPlist.txt")
##caqtl
caqtl=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal_withse/90sample_caQTL_200kb_nominal_result.txt")
colnames(caqtl)=c("pheno_id","pheno_chr","pheno_start","pheno_end","pheno_strand","n_proximal_var","pheno_var_dist","var_id","var_chr","var_start","var_end","p_nominal","r_squared","beta","se","top_proximal_var")
caqtl=subset(caqtl,caqtl$var_id %in% snplist$caqtlID)
snplist_sub=snplist[,c("MAF_caqtl","caqtlID")]
caqtl=merge(caqtl,snplist_sub,by.x="var_id",by.y="caqtlID")
caqtl=caqtl[,c("var_id","pheno_id","p_nominal","beta","se","MAF_caqtl")]
colnames(caqtl)=c("caqtlID","OCR","p_caqtl","beta_caqtl","se_caqtl","MAF_caqtl")
fwrite(caqtl,"/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.txt",col.names=T,row.names=F,quote=F)

##eqtl
eqtl=fread("/data1/gy/262_eQTL_final_result/262sample_eqtl.cis_qtl_pairs.maf0.01.with_FDR.with_symbol.all.chr.txt")
eqtl=subset(eqtl,eqtl$variant_id %in% snplist$eqtlID)
eqtl=eqtl[,c("variant_id","phenotype_id","gene_name","pval_nominal","slope","slope_se","af")]
colnames(eqtl)=c("eqtlID","gene_id","gene_name","p_eqtl","beta_eqtl","se_eqtl","MAF_eqtl")
snplist_sub2=snplist[,c("eQTL_ref","eQTL_alt","eqtlID","caQTL_ref","caQTL_alt","caqtlID")]
eqtl=merge(eqtl,snplist_sub2,by="eqtlID")
#
comp <- c(A="T", T="A", C="G", G="C")
eqtl[, `:=`(
  eQTL_ref_c = comp[eQTL_ref],
  eQTL_alt_c = comp[eQTL_alt]
)]
eqtl[, match_type := fifelse(eQTL_ref == caQTL_ref   & eQTL_alt == caQTL_alt,   "same",
                      fifelse(eQTL_ref == caQTL_alt   & eQTL_alt == caQTL_ref,   "flip",
                       fifelse(eQTL_ref_c == caQTL_ref & eQTL_alt_c == caQTL_alt, "comp_same",
                        fifelse(eQTL_ref_c == caQTL_alt & eQTL_alt_c == caQTL_ref, "comp_flip",
                                "mismatch"))))]
eqtl[, beta_eqtl_aligned := fifelse(match_type %in% c("same","comp_same"), beta_eqtl,
                             fifelse(match_type %in% c("flip","comp_flip"), -beta_eqtl,
                                     NA_real_))]
eqtl[, eQTL_ref_c := NULL][, eQTL_alt_c := NULL]
table(eqtl$match_type)
#comp_flip comp_same      flip     same 
#   511548   1611469  17540053  4737173
eqtl=eqtl[,c("caqtlID","gene_id","gene_name","p_eqtl","beta_eqtl_aligned","se_eqtl","MAF_eqtl")]
fwrite(eqtl,"/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/262sample_ciseQTL_1MB_result.cis_qtl_pairs.chr1_22.with_symbol.for_caQTL_eQTL_coloc.txt",col.names=T,row.names=F,quote=F)
q()

################################################################################
###4.Prepare the caQTL and eQTL coloc input files per chr for the shared SNPs###
################################################################################
######caQTL
mkdir -p /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/caQTL_input_per_chr
cd /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/caQTL_input_per_chr
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
caqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.txt")
#
caqtl[, c("pheno_chr", "region") := tstrsplit(OCR, ":", fixed = TRUE)]  
#
for (i in 1:22) {  
  #
  subset_data <- subset(caqtl, pheno_chr == paste0("chr",i))  
  subset_data = subset_data[,1:6]
  #
  file_name <- paste0("90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.chr", i,".txt")
  #
  fwrite(subset_data, file_name,sep="\t",col.names=T,row.names=F,quote=F)  
}  
q()

######eQTL
mkdir -p /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/eQTL_input_per_chr
cd /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/eQTL_input_per_chr
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
eqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/262sample_ciseQTL_1MB_result.cis_qtl_pairs.chr1_22.with_symbol.for_caQTL_eQTL_coloc.txt")
#
eqtl[, c("chrom", "bp", "Allele1", "Allele2") := tstrsplit(caqtlID, ":", fixed = TRUE)]  
#
for (i in 1:22) {  
  #
  subset_data <- subset(eqtl, chrom == paste0("chr",i))  
  subset_data = subset_data[,1:7]
  #
  file_name <- paste0("262sample_ciseQTL_1MB_result.cis_qtl_pairs.with_symbol.for_caQTL_eQTL_coloc.chr", i,".txt")
  #
  fwrite(subset_data, file_name,sep="\t",col.names=T,row.names=F,quote=F)  
}  
q()

###########################################################################################################
###5.Generate OCR-gene pairs for colocalization analysis (caOCR boundaries ±200kb within eGene TSS ±1Mb)###
###########################################################################################################
mkdir -p /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/peak_gene_pair_per_chr
################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)

############caqtl
caqtl=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt")
caqtl=dplyr::select(caqtl,c(pheno_id,pheno_chr,pheno_start,pheno_end))
caqtl=unique(caqtl)
dim(caqtl)
#[1] 10504     4

#############eqtl
eqtl=fread("/data1/gy/262_eQTL_final_result/262sample_eqtl.cis_qtl_pairs.maf0.01.with_FDR.with_symbol.all.chr.txt")
eqtl=subset(eqtl,FDR<0.05)
eqtl=dplyr::select(eqtl,c(phenotype_id,gene_name))
eqtl=unique(eqtl)
dim(eqtl)
#[1] 11232     2
gtf=fread("/data1/gy/262_eQTL_final_result/262sample_Stomach.expression.bed.gz")[,c(1,3,4)]
colnames(gtf)=c("seqnames","TSS","gene_id")
gtf$seqnames=paste0("chr",gtf$seqnames)
eqtl <- dplyr::left_join(eqtl, gtf, by = c("phenotype_id"="gene_id")) 
dim(eqtl)
#[1] 11232     4

##################
library(dplyr)  
#
result_list <- lapply(1:nrow(eqtl), function(i) {  
  eqtl_row <- eqtl[i,]  
  #
  matching_caqtl <- caqtl %>%  
    filter(  
      pheno_chr == as.character(eqtl_row$seqnames),  
      (pheno_start - 200000 >= (eqtl_row$TSS - 1000000) & pheno_start <= eqtl_row$TSS) |   
        (pheno_end + 200000 <= (eqtl_row$TSS + 1000000) & pheno_end >= eqtl_row$TSS)
    )  
  # 
  if (nrow(matching_caqtl) > 0) {  
    return(bind_cols(eqtl_row, matching_caqtl))  
  } else {  
    return(NULL)  
  }  
}) 
# 
filtered_eqtl_caqtl <- do.call(bind_rows, result_list[!sapply(result_list, is.null)])  
dim(filtered_eqtl_caqtl)
#[1] 152934      8
fwrite(filtered_eqtl_caqtl, "/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/peak_gene_pair.for_caQTL_eQTL_coloc.txt",sep="\t",col.names=T,row.names=F,quote=F)

#############
dir.create("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/peak_gene_pair_per_chr")
for (i in 1:22) {  
  #
  subset_data <- subset(filtered_eqtl_caqtl, pheno_chr == paste0("chr",i))  
  #
  outdir="/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/peak_gene_pair_per_chr/"
  file_name <- paste0(outdir,"peak_gene_pair.for_caQTL_eQTL_coloc.chr", i,".txt")
  #
  fwrite(subset_data, file_name,sep="\t",col.names=T,row.names=F,quote=F)  
}  
q()

##########################################
###6.caQTL-eQTL colocalization analysis###
##########################################
mkdir -p /data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/per_chr
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(coloc)
#############
for (chr_num in 1:22) {  
chr <- paste0("chr", chr_num) 
####
inputdir="/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/"
caqtl_file=paste0(inputdir,"caQTL_input_per_chr/","90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.",chr,".txt")
eqtl_file=paste0(inputdir,"eQTL_input_per_chr/","262sample_ciseQTL_1MB_result.cis_qtl_pairs.with_symbol.for_caQTL_eQTL_coloc.",chr,".txt")
peak_gene_file=paste0(inputdir,"peak_gene_pair_per_chr/","peak_gene_pair.for_caQTL_eQTL_coloc.",chr,".txt")
##
caqtl=as.data.table(fread(caqtl_file))
##
eqtl=as.data.table(fread(eqtl_file))
##
peak_gene=as.data.table(fread(peak_gene_file))

#
library(dplyr)
peak_gene <- peak_gene %>%  
  mutate(  
    #
    distance = case_when(  
      TSS >= pheno_start & TSS <= pheno_end ~ 0,
      TSS < pheno_start ~ pheno_start - TSS,
      TSS > pheno_end ~  pheno_end - TSS
  )  
)  

####################
smy_list <- list()  
#
for (i in 1:nrow(peak_gene)) {  
  #
  print(paste("Processing Peak-Gene index:", i))  
  #
  current_peakid <- peak_gene$pheno_id[i]  
  current_geneid <- peak_gene$phenotype_id[i]  
  current_genename <- peak_gene$gene_name[i]  
  current_chr <- peak_gene$pheno_chr[i]  
  current_dis <- peak_gene$distance[i] 
  
  #
  caqtl_summary <- caqtl[OCR == current_peakid]  
  #
  eqtl_summary <- eqtl[gene_id == current_geneid]  
  #
  summary <- merge(caqtl_summary, eqtl_summary, by='caqtlID')
  #
  if (nrow(summary) > 0) {  
    result <- coloc.abf(  
      dataset1 = list(snp = summary$caqtlID, beta = summary$beta_eqtl_aligned, varbeta = summary$se_eqtl^2, type = "quant", N = 262, MAF = summary$MAF_eqtl),  
      dataset2 = list(snp = summary$caqtlID, beta = summary$beta_caqtl, varbeta = summary$se_caqtl^2, type = "quant", N = 90, MAF = summary$MAF_caqtl)  
    )  
    #
    max_snp_row <- result$results[which.max(result$results$SNP.PP.H4), ]
    max_snp <- max_snp_row$snp
    max_snp.PPH4 <- max_snp_row$SNP.PP.H4
    #
    colocout <- data.frame(  
      Peak = current_peakid,
      Geneid = current_geneid,
      Symbol = current_genename,
      Distance = current_dis,
      PPH4 = result$summary[['PP.H4.abf']],  
      PPH3 = result$summary[['PP.H3.abf']],  
      PPH2 = result$summary[['PP.H2.abf']],  
      PPH1 = result$summary[['PP.H1.abf']],  
      HitSNP = length(unique(summary$caqtlID)),  
      mineqtlP = min(summary$p_eqtl),
      mincaQTLP = min(summary$p_caqtl),
      coloc_topSNP_caqtlID = max_snp,
      coloc_topSNP_PPH4 = max_snp.PPH4
    )  
    smy_list[[i]] <- colocout
  }  
 }  
#
smy_all <- do.call(rbind, smy_list)
smy_all_df=as.data.frame(smy_all)
outdir="/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/per_chr/"
write.csv(smy_all_df,file=paste0(outdir,'caQTL_eQTL_coloc_200kb_1MB_PPH4.',chr,'.csv'),quote=F,row.names=F)
}

#####################
dir <- "/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/per_chr"  
csv_files <- list.files(path = dir, pattern = "\\.csv$", full.names = TRUE)  
#
all_data <- do.call(rbind, lapply(csv_files, function(file) {  
  read.csv(file, stringsAsFactors = FALSE)  
}))  
##
dim(all_data)
#[1] 152928     13
all_data_0.5=subset(all_data,all_data$PPH4>=0.5)

##########colocalized caOCR-eGene pair
dim(unique(all_data_0.5))
#[1] 2006   13
##########colocalized caOCR num
length(unique(all_data_0.5$Peak))
#[1] 1339
##########colocalized eGene num
length(unique(all_data_0.5$Geneid))
#[1] 1220
##
write.csv(all_data, "/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/caQTL_eQTL_coloc_200kb_1MB_PPH4.chr1_22.csv", row.names = F,quote=F) 
write.csv(all_data_0.5, "/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/caQTL_eQTL_coloc_200kb_1MB_PPH4_0.5.chr1_22.csv", row.names = F,quote=F) 

####################add COLOC top SNP rsid
all_data_0.5=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/caQTL_eQTL_coloc_200kb_1MB_PPH4_0.5.chr1_22.csv")

EAS=fread("/data1/gy/public/1kg/plinkfile_EAS_rsid/chr_all_1kgv3_2015_EAS.bim")
EAS <- EAS[
  nchar(V5) == 1L & nchar(V6) == 1L &
  V5 %chin% c("A","C","G","T") & V6 %chin% c("A","C","G","T") &
  V5 != V6
]
#
EAS1 <- copy(EAS)[, .(
  id = paste0("chr", V1,":",V4,":",V5,":",V6),
  rsid  = as.character(V2)
)]
EAS2 <- copy(EAS)[, .(
  id = paste0("chr", V1,":",V4,":",V6,":",V5),
  rsid  = as.character(V2)
)]
EAS_both <- rbind(EAS1, EAS2)
setkey(EAS_both, id)

##add rsid
#
coloc <- copy(all_data_0.5)

#
coloc[EAS_both, rsid := i.rsid, on = .(coloc_topSNP_caqtlID = id)]

#
all_data_0.5_with_rsid <- coloc
write.csv(all_data_0.5_with_rsid, "/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/coloc_result/caQTL_eQTL_coloc_200kb_1MB_PPH4_0.5.chr1_22.with_rsID.csv", row.names = F,quote=F) 
q()
