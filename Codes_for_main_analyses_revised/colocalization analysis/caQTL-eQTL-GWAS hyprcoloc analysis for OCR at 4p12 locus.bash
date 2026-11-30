##############################################################################
###########caQTL-eQTL-GWAS hyprcoloc analysis for OCR at 4p12 locus###########
##############################################################################
#######################################################################################################
###########1.4p12 locus chr4:48072992-48073492 caQTL-NFXL1 bulk eQTL-GWAS hyprcoloc analysis###########
#######################################################################################################
mkdir -p /data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/caQTL_262eQTL_GWAS_hyprcoloc
conda activate R_base
R
library(data.table)
library(hyprcoloc)
library(dplyr)

#################################
#############i.input#############
#################################
#######caqtl
peakID="chr4:48072992-48073492"
caqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/caQTL_input_per_chr/90sample_caQTL_200kb_nominal_result.for_caQTL_eQTL_coloc.chr4.txt")
caqtl=subset(caqtl,OCR == peakID)

#######262eqtl
symbol="NFXL1"
eqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/eQTL_input_per_chr/262sample_ciseQTL_1MB_result.cis_qtl_pairs.with_symbol.for_caQTL_eQTL_coloc.chr4.txt")
eqtl=subset(eqtl,gene_name == symbol)

#######GWAS
GWAS=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/GWAS_QCandFilter.metaResult_new.for_coloc")

#######merge
input=inner_join(caqtl,eqtl,by="caqtlID")
input=inner_join(input,GWAS,by="caqtlID")
dim(input)
#[1] 840  22

###########################################
#############ii.hyprcoloc test#############
###########################################
##beta
betas=as.data.frame(input[,c("caqtlID","beta_caqtl","beta_eqtl_aligned","Effect")])
rownames(betas)=betas$caqtlID
betas=betas[,-1]
colnames(betas)=c("caQTL","eQTL","GWAS")
##se
ses=as.data.frame(input[,c("caqtlID","se_caqtl","se_eqtl","StdErr")])
rownames(ses)=ses$caqtlID
ses=ses[,-1]
colnames(ses)=c("caQTL","eQTL","GWAS")
##
traits <- c("caQTL","eQTL","GWAS")
rsid <- rownames(betas)
##
result=hyprcoloc(effect.est=as.matrix(betas), effect.se=as.matrix(ses), trait.names = traits, snp.id = rsid,bb.alg =F )
#
hyprcoloc_out <- data.frame(  
      Peak = peakID,
      Geneid = input$gene_id[1],
      Symbol = symbol,
      posterior_prob = result$results[['posterior_prob']], 
      regional_prob =  result$results[['regional_prob']],
      candidate_snp = result$results[['candidate_snp']],
      posterior_explained_by_snp = result$results[['posterior_explained_by_snp']],
      HitSNP = length(unique(input$caqtlID)),  
      mincaQTLP = min(input$p_caqtl),
      mineQTLP = min(input$p_eqtl),
      minGWASP = min(input$Pgwas)
    )  

##
outdir="/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/caQTL_262eQTL_GWAS_hyprcoloc/"
write.csv(hyprcoloc_out,file=paste0(outdir,'caQTL_eQTL_GWAS_hyprcoloc_200kb_1MB_PP.result.csv'),quote=F,row.names=F)
q()

##############################################################################################################
###########2.4p12 locus chr4:48072992-48073492 caQTL-NIPAL1 epithelium eQTL-GWAS hyprcoloc analysis###########
##############################################################################################################
mkdir -p /data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/caQTL_sceQTL_GWAS_hyprcoloc
conda activate R_base
R
library(data.table)
library(hyprcoloc)
library(dplyr)

#################################
#############i.input#############
#################################
#######caqtl
peakID="chr4:48072992-48073492"
caqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc/epi/input/caQTL_input_per_chr/90sample_caQTL_200kb_nominal_result.for_caQTL_sceQTL_coloc.chr4.txt")
caqtl=subset(caqtl,OCR == peakID)

#######sceqtl
symbol="NIPAL1"
eqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc/epi/input/eQTL_input_per_chr/epi_sceQTL_result.allpairs.withsymbol.for_caQTL_sceQTL_coloc.chr4.txt")
eqtl=subset(eqtl,gene_name == symbol)

#######GWAS
GWAS=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/GWAS_QCandFilter.metaResult_new.for_coloc")

#######merge
input=inner_join(caqtl,eqtl,by="caqtlID")
input=inner_join(input,GWAS,by="caqtlID")
dim(input)
#[1] 863  22

###########################################
#############ii.hyprcoloc test#############
###########################################
##beta
betas=as.data.frame(input[,c("caqtlID","beta_caqtl","beta_eqtl_aligned","Effect")])
rownames(betas)=betas$caqtlID
betas=betas[,-1]
colnames(betas)=c("caQTL","sceQTL","GWAS")
##se
ses=as.data.frame(input[,c("caqtlID","se_caqtl","se_eqtl","StdErr")])
rownames(ses)=ses$caqtlID
ses=ses[,-1]
colnames(ses)=c("caQTL","sceQTL","GWAS")
##
traits <- c("caQTL","sceQTL","GWAS")
rsid <- rownames(betas)
##
result=hyprcoloc(effect.est=as.matrix(betas), effect.se=as.matrix(ses), trait.names = traits, snp.id = rsid,bb.alg =F )
#
hyprcoloc_out <- data.frame(  
      Peak = peakID,
      Geneid = input$gene_id[1],
      Symbol = symbol,
      posterior_prob = result$results[['posterior_prob']], 
      regional_prob =  result$results[['regional_prob']],
      candidate_snp = result$results[['candidate_snp']],
      posterior_explained_by_snp = result$results[['posterior_explained_by_snp']],
      HitSNP = length(unique(input$caqtlID)),  
      mincaQTLP = min(input$p_caqtl),
      minsceQTLP = min(input$p_eqtl),
      minGWASP = min(input$Pgwas)
    )  

##
outdir="/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/caQTL_sceQTL_GWAS_hyprcoloc/"
write.csv(hyprcoloc_out,file=paste0(outdir,'caQTL_sceQTL_GWAS_hyprcoloc_200kb_1MB_PP.result.csv'),quote=F,row.names=F)
q()