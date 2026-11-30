###########################################
###############caQTL mapping###############
###########################################
################################################
##1.OCR accessibility bed.gz file for QTLtools##
################################################
mkdir -p /data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp
#####chr start end name strand length
/Public/gaoyun/software/R-4.2.0/bin/R
#####################################
TMM_95sample <- read.delim("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.TMM_qnorm",header = T)
fam = read.delim("/data1/gy/ATACseq_RWAS/genotype/90sample_ASA_onchip_hg19/PCA/90sample.ATACseq_batch_all_raw_passed-updated.MAF0.1_HWE001_G01.noLR.hg19.IndID.fam",header = F)
sample_id <- fam$V2
TMM <- TMM_95sample[, c(1:6, which(names(TMM_95sample) %in% sample_id))]
TMM_bed=TMM[,c(2:4,1,5:96)]
TMM_bed$Start=TMM_bed$Start-1
colnames(TMM_bed)[1]="#Chr"
write.table(TMM_bed,"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed",sep="\t",col.names=T,row.names=F,quote=F)
q()
#
cd /data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp
bgzip 90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed
tabix 90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz

#############################
##2.PEER factor calculation##
##############################
############################################
mkdir -p /data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/covar
/Public/gaoyun/software/R-4.2.0/bin/R 
library(openxlsx)
library(data.table)
##
PCA=fread("/data1/gy/ATACseq_RWAS/genotype/90sample_ASA_onchip_hg19/PCA/90sample.ATACseq_batch_all_raw_passed-updated.MAF0.1_HWE001_G01.noLR_noLD.hg19.IndID.PCA.eigenvec")
PCA=PCA[,2:7]
##
baseline=read.xlsx("/data1/gy/ATACseq_RWAS/ATACseq/baseline/95sample_baseline.final.xlsx")
baseline=baseline[,c(1,3,2,4,7)]
library(dplyr)
baseline=right_join(baseline,PCA,by=c("ID"="IID"))

##
baseline <- baseline %>%
  mutate(Gastric_lesion = case_when(
    Gastric_lesion %in% c(0, 1) ~ 0,
    Gastric_lesion == 2 ~ 1,
    Gastric_lesion == 3 ~ 2,
    TRUE ~ NA_real_
  ))
table(baseline$Gastric_lesion)
# 0  1  2 
#46 35  9
##
celltype_proportion=fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt")
baseline=left_join(baseline,celltype_proportion[,-8],by=c("ID"="sample"))
rownames(baseline)=baseline[,1]
baseline=baseline[,-1]
##
baseline_trans=as.data.frame(t(baseline))
baseline_trans$SampleID=rownames(baseline_trans)
baseline_trans=baseline_trans[,c(1:90)]
##
covar=baseline_trans
covar_trans=t(covar)
write.table(cbind(SampleID=rownames(covar),covar),"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/covar/90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5.txt",sep="\t",col.names=T,row.names=F,quote=F)
write.table(cbind(SampleID=rownames(covar_trans),covar_trans),"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/covar/90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5.transpose.txt",sep="\t",col.names=T,row.names=F,quote=F)
q()
############################################
mkdir -p /data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/exp
/Public/gaoyun/software/R-4.2.0/bin/R 
library(data.table)
TMM_95sample=read.delim("/data1/gy/ATACseq_RWAS/ATACseq/peak_exp/95sample/TMM/95sample_IterativeOverlapPeakSet.final.TMM_qnorm",header=T)
fam = read.delim("/data1/gy/ATACseq_RWAS/genotype/90sample_ASA_onchip_hg19/PCA/90sample.ATACseq_batch_all_raw_passed-updated.MAF0.1_HWE001_G01.noLR.hg19.IndID.fam",header = F)
sample_id <- fam$V2
TMM <- TMM_95sample[, c(1:6, which(names(TMM_95sample) %in% sample_id))]
TMM=TMM[,-c(2:6)]
write.table(TMM,"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.txt",sep = "\t",quote = F,col.names = T,row.names = F)
q()

##########################################
##https://github.com/PMBio/peer/wiki/Tutorial
##https://github.com/broadinstitute/gtex-pipeline/blob/master/qtl/src/run_PEER.R
##https://www.biostars.org/p/9463502/
#conda create -n peer -c conda-forge -c bioconda r-peer
conda activate /Public/gaoyun/miniconda3/envs/peer
#conda install -c bioconda -c conda-forge r-argparser
mkdir -p /data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/peer_output_TMM_qnorm
for peer_num in $(seq 1 15); do
  Rscript \
  /data1/gy/code/R_script/run_PEER.R \
  /data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.txt \
  --covariates /data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/covar/90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5.transpose.txt \
  90sample_IterativeOverlapPeakSet.${peer_num}peer.final.TMM_qnorm \
  ${peer_num} \
  --output_dir /data1/gy/ATACseq_RWAS/caQTL_CHN100K/peer/peer_output_TMM_qnorm
done


####################################################################################################################################################
##3.Loop over covariate sets including fixed sex_age_Hp_lesion_celltype-proportion_PC1_5 and 0 to 15 PEER factors for caQTL mapping(200kb nominal)##
####################################################################################################################################################
########directory
base="/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp"
#
for i in $(seq 0 15); do
    model=$((10 + i))

    if [ "$i" -eq 0 ]; then
        peer_suffix=""
    elif [ "$i" -eq 1 ]; then
        peer_suffix="_peer1"
    else
        peer_suffix="_peer1_${i}"
    fi

    mkdir -p "${base}/${model}.sex_age_Hp_lesion_celltype-proportion_PC1_5${peer_suffix}/200kb_nominal"
done

#########covar
base="/data1/gy/ATACseq_RWAS/caQTL_CHN100K"
out="${base}/multiple_model_covar_all/TMM"
mkdir -p "$out"
#
cp "${base}/peer/covar/90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5.txt" \
   "${out}/10.90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5.covar"
#
for i in $(seq 1 15); do
    model=$((10 + i))

    if [ "$i" -eq 1 ]; then
        peer_suffix="peer1"
    else
        peer_suffix="peer1_${i}"
    fi

    cp "${base}/peer/peer_output_TMM_qnorm/90sample_IterativeOverlapPeakSet.${i}peer.final.TMM_qnorm.PEER_covariates.txt" \
       "${out}/${model}.90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5_${peer_suffix}.covar"
done

#########caQTL mapping using QTLtools 
conda activate /Public/gaoyun/miniconda3/envs/ATACseq_ASE
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH
###
base="/data1/gy/ATACseq_RWAS/caQTL_CHN100K"

vcf="/data1/gy/ATACseq_RWAS/genotype/from_ASA_CHN100K/ASA_imputed/90sample.ATACseq_noDup_chr1_22_R2_above_0.3.maf0.05_HWE0.000001.IndID.withSNPID.hg19.final.biallelic.SNP.vcf.gz"
bed="${base}/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz"
covar_dir="${base}/multiple_model_covar_all/TMM"
result_dir="${base}/caQTL_model_result/TMM_exp"
qtltools="/data1/gy/software/qtltools_v1.2/QTLtools_1.2_source/bin/QTLtools"

for i in $(seq 0 15); do
    model=$((10 + i))

    if [ "$i" -eq 0 ]; then
        model_type="${model}.sex_age_Hp_lesion_celltype-proportion_PC1_5"
    elif [ "$i" -eq 1 ]; then
        model_type="${model}.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1"
    else
        model_type="${model}.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_${i}"
    fi

    covar="${model}.90sample_${model_type#*.}.covar"
    out_dir="${result_dir}/${model_type}/200kb_nominal"
    mkdir -p "$out_dir"

    echo "Running model: ${model_type}"

    "$qtltools" cis \
        --vcf "$vcf" \
        --bed "$bed" \
        --cov "${covar_dir}/${covar}" \
        --nominal 1 \
        --window 200000 \
        --out "${out_dir}/90sample_caQTL_200kb_nominal_result.txt"
done

######################################################################################################################
##4.Perform FDR correction and summarize statistics for 200 kb caQTL results across different covariate combinations##
######################################################################################################################
#######################################TMM
mkdir -p /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/all_model_result_statistics
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
#
model_types <- c("10.sex_age_Hp_lesion_celltype-proportion_PC1_5", "11.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1",
                 "12.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_2", "13.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_3", "14.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_4",
                 "15.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_5", "16.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_6", "17.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_7",
                 "18.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_8", "19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9", "20.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_10",
                 "21.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_11", "22.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_12", "23.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_13",
                 "24.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_14", "25.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_15")

#####################################FDR<0.1
# 
statistic_list <- list()
# 
for (model_type in model_types) {
  # 
  caQTL <- fread(paste0("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/", model_type, "/200kb_nominal/90sample_caQTL_200kb_nominal_result.txt"), header = FALSE)
  colnames(caQTL)=c("pheno_id","pheno_chr","pheno_start","pheno_end","pheno_strand","n_proximal_var","pheno_var_dist","var_id","var_chr","var_start","var_end","p_nominal","beta","top_proximal_var")
  caQTL$FDR=p.adjust(caQTL$p_nominal,"BH")
  fwrite(caQTL,paste0("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/", model_type, "/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt"),sep="\t",col.names=T,row.names=F,quote=F)
  caQTL_0.1=subset(caQTL,caQTL$FDR<0.1)
  fwrite(caQTL_0.1,paste0("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/", model_type, "/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.FDR0.1.txt"),sep="\t",col.names=T,row.names=F,quote=F)
  caQTL_0.1_dis0=subset(caQTL_0.1,caQTL_0.1$pheno_var_dist==0)
  caQTL_0.1_dis1kb=subset(caQTL_0.1,abs(caQTL_0.1$pheno_var_dist)<=1000)
  ###
  num_sigSNPpeak_pair=length(caQTL_0.1$var_id)
  num_sigSNPpeak_pair_dis1kb=length(caQTL_0.1_dis1kb$var_id)
  num_sigSNPpeak_pair_dis0=length(caQTL_0.1_dis0$var_id)
  num_uniquesigSNP=length(unique(caQTL_0.1$var_id))
  num_uniquesigSNP_dis1kb=length(unique(caQTL_0.1_dis1kb$var_id))
  num_uniquesigSNP_dis0=length(unique(caQTL_0.1_dis0$var_id))
  num_uniquesigpeak=length(unique(caQTL_0.1$pheno_id))
  num_uniquesigpeak_dis1kb=length(unique(caQTL_0.1_dis1kb$pheno_id))
  num_uniquesigpeak_dis0=length(unique(caQTL_0.1_dis0$pheno_id))
  ratio_sigSNPpeak_pair_dis1kb_all=num_sigSNPpeak_pair_dis1kb/num_sigSNPpeak_pair
  ratio_sigSNPpeak_pair_dis0_all=num_sigSNPpeak_pair_dis0/num_sigSNPpeak_pair
  ratio_uniquesigSNP_dis1kb_all=num_uniquesigSNP_dis1kb/num_uniquesigSNP
  ratio_uniquesigSNP_dis0_all=num_uniquesigSNP_dis0/num_uniquesigSNP
  ratio_uniquesigpeak_dis1kb_all=num_uniquesigpeak_dis1kb/num_uniquesigpeak
  ratio_uniquesigpeak_dis0_all=num_uniquesigpeak_dis0/num_uniquesigpeak
  #
  statistic_list[[model_type]]=list(model_type=model_type,
            num_sigSNPpeak_pair=num_sigSNPpeak_pair,num_sigSNPpeak_pair_dis1kb=num_sigSNPpeak_pair_dis1kb,num_sigSNPpeak_pair_dis0=num_sigSNPpeak_pair_dis0,
            num_uniquesigSNP=num_uniquesigSNP,num_uniquesigSNP_dis1kb=num_uniquesigSNP_dis1kb,num_uniquesigSNP_dis0=num_uniquesigSNP_dis0,
            num_uniquesigpeak=num_uniquesigpeak,num_uniquesigpeak_dis1kb=num_uniquesigpeak_dis1kb,num_uniquesigpeak_dis0=num_uniquesigpeak_dis0,
            ratio_sigSNPpeak_pair_dis1kb_all=ratio_sigSNPpeak_pair_dis1kb_all,ratio_sigSNPpeak_pair_dis0_all=ratio_sigSNPpeak_pair_dis0_all,
            ratio_uniquesigSNP_dis1kb_all=ratio_uniquesigSNP_dis1kb_all,ratio_uniquesigSNP_dis0_all=ratio_uniquesigSNP_dis0_all,
            ratio_uniquesigpeak_dis1kb_all=ratio_uniquesigpeak_dis1kb_all,ratio_uniquesigpeak_dis0_all=ratio_uniquesigpeak_dis0_all)
}

#######################
statistic_list_final <- do.call(rbind, statistic_list)
fwrite(statistic_list_final,"/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/all_model_result_statistics/allmodel_type_90sample_caQTL_nominal_200kb_result.FDR0.1.statistics",sep = "\t", col.names = T, row.names = FALSE, quote = FALSE)
q()

# The covariate combination including 9 PEER factors yielded the largest number of caOCRs, (see FigureS6C and code of FigureS6C-E.sh)
# so this model was used for downstream analyses.

#####################################################
##5.QTLtools v1.3 export se for caQTL main analysis##
#####################################################
conda activate /Public/gaoyun/miniconda3/envs/ATACseq_ASE
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH
###########################################QTLtools v1.3 export se
mkdir -p /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal_withse
##################19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9
covar=19.90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9.covar
model_type=19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9
/data1/gy/software/qtltools/bin/QTLtools cis \
--vcf /data1/gy/ATACseq_RWAS/genotype/from_ASA_CHN100K/ASA_imputed/90sample.ATACseq_noDup_chr1_22_R2_above_0.3.maf0.05_HWE0.000001.IndID.withSNPID.hg19.final.biallelic.SNP.vcf.gz \
--bed /data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz \
--cov /data1/gy/ATACseq_RWAS/caQTL_CHN100K/multiple_model_covar_all/TMM/${covar} \
--nominal 1 \
--window 200000 \
--std-err \
--out /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/${model_type}/200kb_nominal_withse/90sample_caQTL_200kb_nominal_result.txt

########################################################
##6.Permutation-based FDR<0.05 for caQTL main analysis##
########################################################
conda activate /Public/gaoyun/miniconda3/envs/ATACseq_ASE
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH
##################19.90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9
covar=19.90sample_sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9.covar
model_type=19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9
mkdir -p /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/${model_type}/200kb_permutation
/data1/gy/software/qtltools_v1.2/QTLtools_1.2_source/bin/QTLtools cis \
--permute 1000 \
--vcf /data1/gy/ATACseq_RWAS/genotype/from_ASA_CHN100K/ASA_imputed/90sample.ATACseq_noDup_chr1_22_R2_above_0.3.maf0.05_HWE0.000001.IndID.withSNPID.hg19.final.biallelic.SNP.vcf.gz \
--bed /data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp/90sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz \
--cov /data1/gy/ATACseq_RWAS/caQTL_CHN100K/multiple_model_covar_all/TMM/${covar} \
--seed 123 \
--window 200000 \
--out /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/${model_type}/200kb_permutation/90sample_caQTL_200kb_permutation_result.txt
################permutation result
cd /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_permutation
echo "pheno_id pheno_chr pheno_start pheno_end pheno_strand n_proximal_var pheno_var_dist var_id var_chr var_start var_end p_degree_freedom dummy beta_dist_par1 beta_dist_par2 p_nominal beta p_empirical p_adjust_beta_dist" \
| sed s/" "/"\t"/g | gzip -c > 90sample_caQTL_200kb_permutation_result.tsv.gz
cat 90sample_caQTL_200kb_permutation_result.txt | sed s/" "/"\t"/g | gzip -c >> 90sample_caQTL_200kb_permutation_result.tsv.gz

####I.FDR adjustment of permutation-based p-values for chromatin QTLs
####usage> Rscript runFDR.R INPUT FDR OUTPUT
/Public/gaoyun/software/R-4.2.0/bin/Rscript /data1/gy/code/cwas_script/qtltools-runFDR_cis.R \
90sample_caQTL_200kb_permutation_result.tsv.gz \
0.05 \
90sample_caQTL_200kb_permutation_result
####II.check the beta approximation used by qtltools
####usage> Rscript qtltools-check_beta_approx.R INPUT_FILE OUTPUT
/Public/gaoyun/software/R-4.2.0/bin/Rscript /data1/gy/code/cwas_script/qtltools-check_beta_approx.R \
90sample_caQTL_200kb_permutation_result.tsv.gz \
90sample_caQTL_200kb_permutation_result

############################################################################
##7.caQTL mapping(200kb nominal) with adjustment for additional covariates##
############################################################################
##############One individual had missing data for smoking, alcohol consumption, and tea consumption; 89 individuals were included in caQTL mapping
covar=19.89sample_sex_age_Hp_lesion_smoke_drink_teadrink_celltype-proportion_PC1_5_TSSenrich_FRiP_depth_peer1_9.covar
model_type=19.sex_age_Hp_lesion_smoke_drink_teadrink_celltype-proportion_PC1_5_TSSenrich_FRiP_depth_peer1_9
/data1/gy/software/qtltools_v1.2/QTLtools_1.2_source/bin/QTLtools cis \
--vcf /data1/gy/ATACseq_RWAS/genotype/from_ASA_CHN100K/ASA_imputed/90sample.ATACseq_noDup_chr1_22_R2_above_0.3.maf0.05_HWE0.000001.IndID.withSNPID.hg19.final.biallelic.SNP.vcf.gz \
--bed /data1/gy/ATACseq_RWAS/caQTL_CHN100K/exp/89sample_IterativeOverlapPeakSet.final.TMM_qnorm.bed.gz \
--cov /data1/gy/ATACseq_RWAS/caQTL_CHN100K/multiple_model_covar_all_add/TMM/${covar} \
--nominal 1 \
--window 200000 \
--out /data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result_add/TMM_exp/${model_type}/200kb_nominal/89sample_caQTL_200kb_nominal_result.txt
