##################################################################################
###########caQTL-GWAS colocalization analysis for RWAS significant OCRs###########
##################################################################################
######################
##1.coloc.abf method##
######################
#######################################################
###########i.caQTL-GWAS colocalization input###########
#######################################################
mkdir -p /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input
cd /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc
#
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
#########################################GWAS
gwas = fread('/data1/gy/EAS_GWAS_meta/GWAS_QCandFilter.new.metaResult')
gwas = gwas[,c('chr','bp','RSID','Freq1',"Effect","StdErr",'P-value','Allele1','Allele2')]
colnames(gwas) = c('chr','bp','SNP','Freq1',"Effect","StdErr",'Pgwas','ALT','REF')
gwas1 = gwas[which(gwas$Freq1 > 0.5),]
gwas2 = gwas[which(gwas$Freq1 <= 0.5),]
gwas1$MAF_gwas = 1 - gwas1$Freq1
gwas2$MAF_gwas  = gwas2$Freq1
gwas = rbind(gwas1,gwas2)
gwas1 = NULL
gwas2 = NULL
###
gwas$chrbp = paste(gwas$chr,gwas$bp,sep=':')

###########################################caQTL freq
freq = data.frame(fread('/data1/gy/ATACseq_RWAS/genotype/from_ASA_CHN100K/ASA_imputed/plink/90sample.ATACseq_noDup_chr1_22_R2_above_0.3.maf0.05_HWE0.000001.IndID.withSNPID.hg19.final.biallelic.SNP.frq'))
freq$caqtlID = freq$SNP
library(tidyr)
freq = separate(freq,SNP,into=c('chr','bp','ref','alt'),sep=':')
freq$MAF_caqtl <- pmin(freq$MAF, 1 - freq$MAF)
freq = freq[,c('CHR','bp','ref','alt','MAF_caqtl','caqtlID')]
##
freq$chrbp = paste(freq$CHR,freq$bp,sep=':')
freq = freq[,c('chrbp','ref','alt','MAF_caqtl','caqtlID')]

###########################################merge
gwas = merge(gwas,freq,by='chrbp')
dim(gwas)
#[1]  4760494      15
#######
gwas1 = gwas[which((gwas$REF == gwas$ref & gwas$ALT == gwas$alt) | (gwas$REF == gwas$alt & gwas$ALT == gwas$ref)),]
dim(gwas1)
#[1] 4758965      15
#######
gwas2 = gwas[!which((gwas$REF == gwas$ref & gwas$ALT == gwas$alt) | (gwas$REF == gwas$alt & gwas$ALT == gwas$ref)),]
dim(gwas2)
#[1] 1529   15
#######
gwas2$nchar1 = nchar(gwas2$REF) + nchar(gwas2$ALT)
gwas2$nchar2 = nchar(gwas2$a1) + nchar(gwas2$a2)
gwas2 = gwas2[which(gwas2$nchar1 == gwas2$nchar2),]
gwas2_1 = gwas2[which(gwas2$nchar1 == 2),]
gwas2_2 = gwas2[which(gwas2$nchar1 > 2),]
gwas2_1 = gwas2_1[which(gwas2_1$REF != gwas2_1$a1 & gwas2_1$ALT != gwas2_1$a2 & 
                        gwas2_1$REF != gwas2_1$a2 & gwas2_1$ALT != gwas2_1$a1),]
gwas2_1 = gwas2_1[,c(1:15)]
gwas = rbind(gwas1,gwas2_1)
##
gwas[, eff_allele := ALT]
gwas[, oth_allele := REF]
gwas[, match_type := fifelse(eff_allele == alt & oth_allele == ref, "same",
                     fifelse(eff_allele == ref & oth_allele == alt, "flip",
                             "mismatch"))]
gwas[, Effect_aligned := fifelse(match_type == "same",  Effect,
                         fifelse(match_type == "flip", -Effect, NA_real_))]
gwas[, Freq1_aligned   := fifelse(match_type == "same",  Freq1,
                         fifelse(match_type == "flip", 1 - Freq1, NA_real_))]
##
gwas = gwas[,c('chr','bp','SNP',"oth_allele","eff_allele","Effect_aligned","StdErr",'Pgwas','MAF_gwas','caqtlID','MAF_caqtl')]
colnames(gwas)[4:6]=c("REF","ALT","Effect")
####
freq = NULL

#########################################
caqtl = data.frame(fread('/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal_withse/90sample_caQTL_200kb_nominal_result.txt'))
colnames(caqtl)=c("pheno_id","pheno_chr","pheno_start","pheno_end","pheno_strand","n_proximal_var","pheno_var_dist","var_id","var_chr","var_start","var_end","p_nominal","r_squared","beta","se","top_proximal_var")
caqtl = caqtl[,c(1,8,12,14,15)]
colnames(caqtl) = c('Peakid','caqtlID','Pcaqtl',"beta","se")
caqtl=data.table(caqtl)
caqtl[, c("chr", "bp", "ref", "alt") := tstrsplit(caqtlID, ":", fixed = TRUE)]    
caqtl=as.data.frame(caqtl)
caqtl=caqtl[,c('Peakid','caqtlID','ref','alt',"beta","se",'Pcaqtl')]

########
Peak = data.frame(fread('/data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz'))
Peak$X.Chr=substr(Peak$X.Chr,4,nchar(Peak$X.Chr))

########
caqtl <- as.data.table(caqtl)  
gwas <- as.data.table(gwas)  
Peak <- as.data.table(Peak)  
fwrite(caqtl,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/90sample_caQTL_200kb_nominal_result.for_coloc",row.names=F,col.names=T,quote=F,sep="\t")
fwrite(gwas,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/GWAS_QCandFilter.metaResult_new.for_coloc",row.names=F,col.names=T,quote=F,sep="\t")
fwrite(Peak,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/Peak_file.for_coloc",row.names=F,col.names=T,quote=F,sep="\t")

######################################################
###########ii.RWAS significant peak snplist###########
######################################################
dir.create("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/snplist_for_RWAS_significant_peaks")
sig=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/sig/RWAS.fdr0.1.sig.result.txt")
for (peakID in sig$ID){
  caqtl_peak=subset(caqtl,Peakid==peakID)
fwrite(as.data.frame(caqtl_peak$caqtlID),paste0("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/snplist_for_RWAS_significant_peaks/",peakID,".caqtlID.for_coloc.snplist"),row.names=F,col.names=F,sep="\t",quote=F)
}
q()

########################################################################
###########iii.RWAS significant OCR colocalization(coloc.abf)###########
########################################################################
mkdir -p /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result
/Public/gaoyun/software/R-4.2.0/bin/R
library(coloc)
library(dplyr)
library(data.table)
# input
caqtl=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/90sample_caQTL_200kb_nominal_result.for_coloc")
gwas=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/GWAS_QCandFilter.metaResult_new.for_coloc")
Peak=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/Peak_file.for_coloc")
sig=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/sig/RWAS.fdr0.1.sig.result.txt")
Peak=subset(Peak,Peak$Geneid %in% sig$ID)
#
smy_list <- list()  
# 
for (i in 1:nrow(sig)) {  
  # 
  print(paste("Processing Peak index:", i))  
  #
  current_peakid <- Peak$Geneid[i]  
  current_chr <- Peak$X.Chr[i]  
  current_start <- Peak$Start[i]+1  
  current_end <- Peak$End[i]  
  #
  caqtl_summary <- caqtl[Peakid == current_peakid]  
  #
  gwas_summary <- gwas[chr == current_chr & bp >= current_start - 210000 & bp <= current_end + 210000]  
  #
  summary <- inner_join(caqtl_summary, gwas_summary, by=c('caqtlID'='caqtlID'))
  #
  if (nrow(summary) > 0) {  
    result <- coloc.abf(  
      dataset1 = list(snp = summary$caqtlID, beta = summary$Effect, varbeta = summary$StdErr^2, type = "cc", s = 16817/223476, N = 223476, MAF = summary$MAF_gwas),  
      dataset2 = list(snp = summary$caqtlID, beta = summary$beta, varbeta = summary$se^2, type = "quant", N = 90, MAF = summary$MAF_caqtl)  
    )  
    #
    max_snp_row <- result$results[which.max(result$results$SNP.PP.H4), ]
    max_snp <- max_snp_row$snp
    max_snp.PPH4 <- max_snp_row$SNP.PP.H4
    #
    colocout <- data.frame(  
      Peak = current_peakid,  
      Start = current_start,  
      End = current_end,  
      PPH4 = result$summary[['PP.H4.abf']],  
      PPH3 = result$summary[['PP.H3.abf']],  
      PPH2 = result$summary[['PP.H2.abf']],  
      PPH1 = result$summary[['PP.H1.abf']],  
      HitSNP = length(unique(summary$SNP)),  
      minGWASP = min(summary$Pgwas),
      mincaQTLP = min(summary$Pcaqtl),
      coloc_topSNP_caqtlID = max_snp,
      coloc_topSNP_PPH4 = max_snp.PPH4
    )  
    
    smy_list[[i]] <- colocout
  }  
}  

#
smy_all <- do.call(rbind, smy_list)
smy_all_df=as.data.frame(smy_all)
smy_all_df_0.5=subset(smy_all_df,smy_all_df$PPH4>=0.5)
###
write.csv(smy_all_df_0.5,'/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PPH4_0.5.csv',quote=F,row.names=F)
write.csv(smy_all_df,'/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PPH4.csv',quote=F,row.names=F)

####################add COLOC top SNP rsid
all_data=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PPH4.csv")

##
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
EAS1=NULL
EAS2=NULL
setkey(EAS_both, id)

##
coloc <- copy(all_data)
coloc[EAS_both, rsid := i.rsid, on = .(coloc_topSNP_caqtlID = id)]
all_data_with_rsid <- coloc
write.csv(all_data_with_rsid, "/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/coloc.abf_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PPH4.chr1_22.with_rsID.csv", row.names = F,quote=F) 
q()

###################
##2.PWCoCo method##
###################
#######################################################
###########i.caQTL-GWAS colocalization input###########
#######################################################
mkdir -p /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input
cd /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc
#
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
#########################################GWAS
gwas = fread('/data1/gy/EAS_GWAS_meta/GWAS_QCandFilter.new.metaResult')
gwas = gwas[,c('chr','bp','RSID','Freq1',"Effect","StdErr",'P-value','Allele1','Allele2')]
colnames(gwas) = c('chr','bp','SNP','Freq1',"Effect","StdErr",'Pgwas','ALT','REF')
###
gwas$chrbp = paste0("chr",gwas$chr,":",gwas$bp)

###########################################caQTL freq
freq = data.frame(fread('/data1/gy/ATACseq_RWAS/genotype/from_ASA_CHN100K/ASA_imputed/plink/90sample.ATACseq_noDup_chr1_22_R2_above_0.3.maf0.05_HWE0.000001.IndID.withSNPID.hg19.final.biallelic.SNP.frq'))
freq$caqtlID = freq$SNP
library(tidyr)
freq = separate(freq,SNP,into=c('chr','bp','ref','alt'),sep=':')
colnames(freq)[8]="AF_caqtl"
freq = freq[,c('CHR','bp','alt','ref','AF_caqtl','caqtlID')]
###
freq$chrbp = paste0("chr",freq$CHR,':',freq$bp)
freq = freq[,c('chrbp','alt','ref','AF_caqtl','caqtlID')]

###########################################merge
gwas = merge(gwas,freq,by='chrbp')
dim(gwas)
#[1] 4760494      14
#######
gwas1 = gwas[which((gwas$REF == gwas$ref & gwas$ALT == gwas$alt) | (gwas$REF == gwas$alt & gwas$ALT == gwas$ref)),]
dim(gwas1)
#[1] 4758965      14
#######
gwas2 = gwas[!which((gwas$REF == gwas$ref & gwas$ALT == gwas$alt) | (gwas$REF == gwas$alt & gwas$ALT == gwas$ref)),]
dim(gwas2)
#[1] 1529   14
#######
gwas2$nchar1 = nchar(gwas2$REF) + nchar(gwas2$ALT)
gwas2$nchar2 = nchar(gwas2$ref) + nchar(gwas2$alt)
gwas2 = gwas2[which(gwas2$nchar1 == gwas2$nchar2),]
gwas2_1 = gwas2[which(gwas2$nchar1 == 2),]
gwas2_2 = gwas2[which(gwas2$nchar1 > 2),]
gwas2_1 = gwas2_1[which(gwas2_1$REF != gwas2_1$ref & gwas2_1$ALT != gwas2_1$alt & 
                        gwas2_1$REF != gwas2_1$alt & gwas2_1$ALT != gwas2_1$ref),]
gwas2_1 = gwas2_1[,c(1:14)]
gwas = rbind(gwas1,gwas2_1)
gwas = gwas[,c('chr','bp','SNP',"REF","ALT","Effect","StdErr",'Pgwas','Freq1','caqtlID')]

#########################################caQTL
caqtl = data.frame(fread('/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal_withse/90sample_caQTL_200kb_nominal_result.txt'))
colnames(caqtl)=c("pheno_id","pheno_chr","pheno_start","pheno_end","pheno_strand","n_proximal_var","pheno_var_dist","var_id","var_chr","var_start","var_end","p_nominal","r_squared","beta","se","top_proximal_var")
caqtl = caqtl[,c(1,8,12,14,15)]
colnames(caqtl) = c('Peakid','caqtlID','Pcaqtl',"beta","se")
caqtl=data.table(caqtl)
caqtl[, c("chr", "bp", "ref", "alt") := tstrsplit(caqtlID, ":", fixed = TRUE)]    
caqtl=as.data.frame(caqtl)
caqtl=caqtl[,c('Peakid','caqtlID','ref','alt',"beta","se",'Pcaqtl')]
caqtl = left_join(caqtl,freq[,c(5,4)],by='caqtlID')

########################################Update the GWAS and caQTL beta estimates using the 1KG EAS files
## These files were preprocessed to include the overlap between caQTL and GWAS variants used in the RWAS analysis.
EAS=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/ldref/1KG_EAS_no_indel_shared.bim",header=F)
EAS=EAS[,c(2,5,6)]
colnames(EAS)=c("caqtlID","A1","A2")
gwas=inner_join(gwas,EAS,by=c("caqtlID"="caqtlID"))
caqtl=inner_join(caqtl,EAS,by=c("caqtlID"="caqtlID"))
#
gwas <- gwas %>%  
  mutate(Freq1_1kg = case_when(  
    (REF == A1 & ALT == A2) ~ 1-Freq1,
    (REF == A2 & ALT == A1) ~ Freq1,
    TRUE ~ NA_real_
  ))  
#
gwas <- gwas %>%  
  mutate(Effect_1kg = case_when(  
    (REF == A1 & ALT == A2) ~ -Effect,
    (REF == A2 & ALT == A1) ~ Effect,
    TRUE ~ NA_real_
  ))  
#
caqtl <- caqtl %>%  
  mutate(AF_caqtl_1kg = case_when(  
    (ref == A1 & alt == A2) ~ 1-AF_caqtl,
    (ref == A2 & alt == A1) ~ AF_caqtl,
    TRUE ~ NA_real_
  ))  
#
caqtl <- caqtl %>%  
  mutate(beta_1kg = case_when(  
    (ref == A1 & alt == A2) ~ -beta,
    (ref == A2 & alt == A1) ~ beta,
    TRUE ~ NA_real_
  ))  

########
Peak = data.frame(fread('/data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz'))
Peak$X.Chr=substr(Peak$X.Chr,4,nchar(Peak$X.Chr))

#
caqtl <- as.data.table(caqtl)  
gwas <- as.data.table(gwas)  
Peak <- as.data.table(Peak)  
fwrite(caqtl,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/90sample_caQTL_200kb_nominal_result.in_EAS.for_PWCoCo",row.names=F,col.names=T,quote=F,sep="\t")
fwrite(gwas,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/GWAS_QCandFilter.metaResult_new.in_EAS.for_PWCoCo",row.names=F,col.names=T,quote=F,sep="\t")
fwrite(Peak,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/Peak_file.for_PWCoCo",row.names=F,col.names=T,quote=F,sep="\t")
q()

#####################################################################
###########ii.caQTL-GWAS colocalization input for each OCR###########
#####################################################################
mkdir -p /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/input_perOCR_PWCoCo/GWAS
mkdir -p /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/input_perOCR_PWCoCo/caQTL
##
/Public/gaoyun/software/R-4.2.0/bin/R
library(dplyr)
library(data.table)
# input
caqtl=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/90sample_caQTL_200kb_nominal_result.in_EAS.for_PWCoCo")
gwas=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/GWAS_QCandFilter.metaResult_new.in_EAS.for_PWCoCo")
Peak=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/Peak_file.for_PWCoCo")
sig=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/sig/RWAS.fdr0.1.sig.result.txt")
Peak=subset(Peak,Peak$Geneid %in% sig$ID)

#
for (i in 1:nrow(sig)) {  
  #
  print(paste("Processing Peak index:", i))  
  #
  current_peakid <- Peak$Geneid[i]  
  current_chr <- Peak$X.Chr[i]  
  current_start <- Peak$Start[i]+1  
  current_end <- Peak$End[i]  
  #
  caqtl_summary <- caqtl[Peakid == current_peakid]  
  caqtl_summary = caqtl_summary[,c(2,9:12,6:7)]
  caqtl_summary$n_caqtl = 95
  #
  gwas_summary <- gwas[chr == current_chr & bp >= current_start - 210000 & bp <= current_end + 210000]  
  gwas_summary = gwas_summary[,c(10:14,7:8)]
  gwas_summary$n_gwas = 223476
  gwas_summary$case = 16817
  #
  summary <- left_join(caqtl_summary, gwas_summary, by=c('caqtlID'='caqtlID'))
  ##
  fwrite(summary[,c(1,9:16)],paste0("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/input_perOCR_PWCoCo/GWAS/GWAS_QCandFilter.metaResult_new.in_EAS.for_PWCoCo.",current_peakid,".txt"),
         row.names=F,col.names=T,quote=F,sep="\t")
  fwrite(summary[,c(1:8)],paste0("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/input_perOCR_PWCoCo/caQTL/90sample_caQTL_200kb_nominal_result.in_EAS.for_PWCoCo.",current_peakid,".txt"),
         row.names=F,col.names=T,quote=F,sep="\t")
}
q()

#####################################################################
###########iii.RWAS significant OCR colocalization(PWCoCo)###########
#####################################################################
mkdir -p /data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/per_OCR
/Public/gaoyun/software/R-4.2.0/bin/R
library(dplyr)
library(data.table)
Peak=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/Peak_file.for_PWCoCo")
sig=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/sig/RWAS.fdr0.1.sig.result.txt")
Peak=subset(Peak,Peak$Geneid %in% sig$ID)
##
pwcoco.path="/data1/gy/software/pwcoco-master/build/pwcoco"
ref.bfile.path="/data1/gy/ATACseq_RWAS/RWAS_CHN100K/ldref/1KG_EAS_no_indel_shared"
gwas.file.path="/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/input_perOCR_PWCoCo/GWAS/GWAS_QCandFilter.metaResult_new.in_EAS.for_PWCoCo."
caqtl.file.path="/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/input_perOCR_PWCoCo/caQTL/90sample_caQTL_200kb_nominal_result.in_EAS.for_PWCoCo."
output_dir="/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/per_OCR/"
##
for (i in 1:nrow(sig)) {  
  current_peakid <- Peak$Geneid[i]
  system(paste0(pwcoco.path,
               ' --bfile ', ref.bfile.path,
               ' --sum_stats1 ', gwas.file.path, current_peakid,".txt",
               ' --sum_stats2 ', caqtl.file.path, current_peakid,".txt",
               ' --top_snp 5 --maf 0.01 --p_cutoff1 5e-4 --p_cutoff2 5e-4 --init_h4 75',
               ' --out_cond',
               ' --out ', output_dir, current_peakid, ".PWCoCo_result"))
}
##整理对应结果
files <- paste0(output_dir, Peak$Geneid, ".PWCoCo_result.coloc")
names(files) <- Peak$Geneid
result_all <- rbindlist(lapply(names(files), function(pid) {
  f <- paste0(output_dir, pid, ".PWCoCo_result.coloc")
  if (!file.exists(f)) return(NULL)
  tmp <- fread(f)
  tmp[, PeakID := pid]
  tmp
}), use.names = TRUE, fill = TRUE)
fwrite(result_all,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PP4.PWCoCo.csv")
##
result_all_maxH4 <- result_all[,
  .SD[which.max(H4)],
  by = PeakID
]
fwrite(result_all_maxH4,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PP4.maxH4.PWCoCo.csv")
result_all_maxH4_0.5=subset(result_all_maxH4,H4>=0.5)
fwrite(result_all_maxH4_0.5,"/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/PWCoCo_result/RWAS_sig_Peak.caQTL_GWAS_coloc_200kb_withRegion_PP4.maxH4_0.5.PWCoCo.csv")
q()
