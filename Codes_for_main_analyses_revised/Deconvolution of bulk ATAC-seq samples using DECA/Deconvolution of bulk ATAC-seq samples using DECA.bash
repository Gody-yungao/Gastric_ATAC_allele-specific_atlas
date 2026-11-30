#############################################################
######Deconvolution of bulk ATAC-seq samples using DECA######
#############################################################
##########################################################################################################
##1.Export the peak accessibility matrix and cell annotations for scATAC-seq, grouped by major cell type##
##########################################################################################################
conda activate scATACseq_Signac1.9.0_final
R
setwd("/home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/integrated_data")
set.seed(123456)
#
library(Signac)
library(Seurat)
library(GenomeInfoDb)
library(EnsDb.Hsapiens.v75)
library(BSgenome.Hsapiens.UCSC.hg19) ##hg19
library(ggplot2)
library(dplyr)
library(stringr)
library(rlang)
library(tidyr)
library(purrr)
library(tidyverse)
library(GenomicRanges)
library(IRanges)
library(ggpubr)
library(patchwork)
library(data.table)
library(biovizBase)
library(Matrix)
##
load("/home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/integrated_data/integrated1_updated.RData")
##
outdir <- "/home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/data"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# peak × cell sparse count matrix
counts <- GetAssayData(
  object = integrated1,
  assay = "ATAC_new",
  slot = "counts"
)

#
peak_gr <- granges(integrated1[["ATAC_new"]])

#
peak_id <- paste0(
  as.character(seqnames(peak_gr)), "_",
  start(peak_gr), "_",
  end(peak_gr)
)

stopifnot(length(peak_id) == nrow(counts))

rownames(counts) <- peak_id

#
writeMM(counts, file.path(outdir, "sparse_matrix.mtx"))

write.csv(
  data.frame(x = rownames(counts)),
  file.path(outdir, "index.csv"),
  row.names = FALSE, quote = FALSE
)

write.table(
  data.frame(x = colnames(counts)),
  file.path(outdir, "colnames.txt"),
  row.names = FALSE, quote = FALSE, sep="\t"
)

#
meta <- integrated1@meta.data

meta_deca <- data.frame(
  ID = seq_len(nrow(meta)),
  Cell = rownames(meta),
  celltype = meta$type02
)

write.csv(
  meta_deca,
  file.path(outdir, "submeta.csv"),
  row.names = FALSE, quote = FALSE
)
q()

###########################
######2.DECA Training######
###########################
conda activate /home/data/private/miniconda3/envs/DECA
cd /home/data/private/software/DECA/code
python3
import os
from Deformer import devide_chr,Deformer
########################
###i.Creating Folders###
########################
workpath = '/home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/'
paths = [
    f'{workpath}/single-cell_simu/devide_chr_data/simu_groundtruth/simu_h5ad/train/',
    f'{workpath}/single-cell_simu/devide_chr_data/simu_groundtruth/simu_h5ad/test/',
    f'{workpath}/single-cell_simu/devide_chr_data/simu_groundtruth/test/',
    f'{workpath}/single-cell_simu/devide_chr_data/simu_groundtruth/train/',
    f'{workpath}/single-cell_simu/devide_chr_data/simu_input_pkl/',
    f'{workpath}/single-cell_simu/devide_chr_data/model/100samples/',
    f'{workpath}/single-cell_simu/devide_chr_data/predict_output/train',
    f'{workpath}/single-cell_simu/devide_chr_data/predict_output/test',
    f'{workpath}/single-cell_simu/devide_chr_data/devide_chr/'
]
for path_to_check in paths:
    if not os.path.exists(path_to_check):
        os.makedirs(path_to_check)

######################
###ii.Setting Folder###
######################
sparse_filepath = f'{workpath}/data/sparse_matrix.mtx'
index_path = f'{workpath}/data/index.csv'
colnames_path = f'{workpath}/data/colnames.txt'
output_path = f'{workpath}/single-cell_simu/devide_chr_data/devide_chr/'
patch_num=100

folder_path = f'{workpath}/single-cell_simu/devide_chr_data/devide_chr/'
workpath = '/home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/'
metapath = f'{workpath}/data/submeta.csv'

#############################
###iii.Deviding Chromosome###
#############################
file_list=devide_chr(sparse_filepath,index_path,colnames_path,output_path,patch_num)
print('Files have been saved into:',end="")
print(file_list)

####################################
###iv.Running Deformer (Training)###
####################################
Results=Deformer(workpath,metapath,file_list,samplenum=1000,patch_size=100,variance_threshold=1,batch_size=1,epochs=50)
quit()

#######################################################
######3.Bulk ATAC count in scATAC peaks(95sample)######
#######################################################
#####################################
###i.scATAC peak featurecounts saf###
#####################################
mkdir -p /data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
peakset=fread("/data1/gy/scATACseq_multi/scATACseq_5Nsample_integrated/Signac_pipeline/MACS2_call_peaks/MACS2_call_peaks_type.chr1_22.bed",header=F)
peakset$V2=peakset$V2+1
peakset$ID=paste0(substr(peakset$V1,4,nchar(peakset$V1)),"_",peakset$V2,"_",peakset$V3)
peakset$Strand="+"
peakset=peakset[,c(6,1,2,3,7)]
colnames(peakset)=c("#ID","Chr","Start","End","Strand")
write.table(peakset,"/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/scATACseq_5Nsample_integrated.MACS2_call_peaks_type.chr1_22.saf",col.names=T,row.names=F,quote=F,sep="\t")
q()

##############
###ii.count###
##############
conda activate /Public/gaoyun/miniconda3/envs/total_RNAseq
saf=/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/scATACseq_5Nsample_integrated.MACS2_call_peaks_type.chr1_22.saf
featureCounts \
-a $saf \
-F SAF \
-p \
-T 15 \
-o /data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/95sample_ATACseq.scATACseq_5Nsample_integrated.MACS2_call_peaks_type.chr1_22.readcount \
/data1/gy/ATACseq_RWAS/ATACseq/bam/*.last.shift.sort.bam
###
awk 'BEGIN { OFS = "\t" }
     NR == 1 { if ($0 ~ /^#/) { next } }
     NR == 2 { for (i = 1; i <= NF; ++i) { sub(".*/", "", $i); sub("\\.last\\.shift\\.sort\\.bam", "", $i) } }
     { print }' /data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/95sample_ATACseq.scATACseq_5Nsample_integrated.MACS2_call_peaks_type.chr1_22.readcount \
> /data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/95sample_ATACseq.scATACseq_5Nsample_integrated.MACS2_call_peaks_type.chr1_22.final.readcount

############################################
###iii.separate the count files by sample###
############################################
mkdir -p /data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/per_sample
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
count=fread("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/95sample_ATACseq.scATACseq_5Nsample_integrated.MACS2_call_peaks_type.chr1_22.final.readcount",header=T)
count=count[,-c(2:6)]
for (i in 2:ncol(count)){
  sampleid=colnames(count)[i]
  cols <- c("Geneid", sampleid)
  count_sub <- count[, ..cols]
  dir.create(paste0("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/per_sample/95sample/",sampleid),recursive=T)
  write.table(count_sub,
              paste0("/data1/gy/ATACseq_RWAS/ATACseq/DECA/95sample/readcount_in_5scATAC/per_sample/95sample/",sampleid,"/95sample_matrix.csv"),col.names=T,row.names=F,quote=F, sep='\t')
}
q()

#######################################
######4.DECA prediction(95sample)######require GPU
#######################################
conda activate /home/data/private/miniconda3/envs/DECA
mkdir -p /home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/output

#######################################################python
cd /home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/script
vim run_deca_bulk.py
###############################
#!/usr/bin/env python3

import os
import sys
import argparse
import pickle

#
DECA_CODE_DIR = "/home/data/private/software/DECA/code"
if DECA_CODE_DIR not in sys.path:
    sys.path.insert(0, DECA_CODE_DIR)

from Deformer import devide_chr, Deformer_Predict


def main():
    parser = argparse.ArgumentParser(
        description="Run DECA prediction for one bulk ATAC-seq sample."
    )
    parser.add_argument(
        "--sample",
        required=True,
        help="Sample ID, e.g. BYES02091"
    )
    parser.add_argument(
        "--batch",
        default="95sample",
        help="Batch name; default: 95sample"
    )
    parser.add_argument(
        "--variance_threshold",
        type=float,
        default=1,
        help="Variance threshold; default: 1"
    )
    args = parser.parse_args()

    batch = args.batch
    sample = args.sample

    deca_root = (
        "/home/data/private/scATACseq_5Nsample_integrated/"
        "Signac_pipeline/DECA"
    )

    #
    workpath = f"{deca_root}/output/{batch}"

    input_file = f"{deca_root}/bulk_data/{batch}/{sample}"

    ref_file = (
        f"{deca_root}/single-cell_simu/"
        "devide_chr_data/devide_chr"
    )

    sample_output_dir = f"{workpath}/bulk_pred/{sample}"
    output_file = f"{sample_output_dir}/devide_chr"

    reference_pkl = (
        f"{deca_root}/single-cell_simu/devide_chr_data/"
        "predict_output/test/out_chr1.pkl"
    )

    #
    if not os.path.isdir(input_file):
        raise FileNotFoundError(
            f"未找到当前样本的输入目录：\n{input_file}"
        )

    if not os.path.isdir(ref_file):
        raise FileNotFoundError(
            f"未找到单细胞参考目录：\n{ref_file}"
        )

    if not os.path.isfile(reference_pkl):
        raise FileNotFoundError(
            f"未找到用于读取 cell type 的 pkl 文件：\n{reference_pkl}"
        )

    #
    os.makedirs(workpath, exist_ok=True)
    os.makedirs(f"{workpath}/test_devide_chr/{sample}", exist_ok=True)
    os.makedirs(sample_output_dir, exist_ok=True)
    os.makedirs(f"{sample_output_dir}/figure", exist_ok=True)
    os.makedirs(output_file, exist_ok=True)

    print("=" * 60)
    print(f"Batch: {batch}")
    print(f"Sample: {sample}")
    print(f"Input: {input_file}")
    print(f"Output: {sample_output_dir}")
    print("=" * 60)

    #
    print("Step 1: dividing bulk data by chromosome...")

    file_list = devide_chr(
        input_file,
        ref_file,
        workpath,
        output_path=output_file,
        mode="predict",
        batch=batch,
        sample=sample
    )

    print("Chromosome division finished.")

    # 
    print("Step 2: reading cell types...")

    with open(reference_pkl, "rb") as file:
        data = pickle.load(file)

    celltypes = data[2].columns

    print("Cell types:")
    print(celltypes.tolist())

    #
    print("Step 3: running Deformer prediction...")

    os.chdir(deca_root)

    prediction_results = Deformer_Predict(
        workpath,
        sample,
        file_list,
        celltypes,
        variance_threshold=args.variance_threshold
    )

    print("=" * 60)
    print(f"DECA prediction finished: {sample}")
    print(f"Results directory: {sample_output_dir}")
    print("=" * 60)

    return prediction_results


if __name__ == "__main__":
    main()
##############################

###############################run script
cd /home/data/private/software/DECA/code
samples=$(ls /home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/bulk_data/95sample)
for sample in ${samples}; do
  python3 /home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/script/run_deca_bulk.py \
    --sample ${sample} \
    --batch 95sample
done

#################################################################
######5.Combine DECA inferred celltype proportion(95sample)######
#################################################################
conda activate R_base
R
library(data.table)
base_dir <- "/home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/output/95sample/bulk_pred"

#
samples <- list.dirs(base_dir, full.names = FALSE, recursive = FALSE)
samples <- samples[startsWith(samples, "BYES")]

read_one <- function(sample) {
  f <- file.path(base_dir, sample, paste0(sample, "_celltype_proportions.txt"))
  dt <- fread(f, header = TRUE)

  #
  out <- dt[, c(1, 3)]
  colnames(out)[1] <- colnames(dt)[1]
  colnames(out)[2] <- sample
  out
}

lst <- lapply(samples, read_one)

#
res <- Reduce(function(x, y) merge(x, y, by = colnames(x)[1], all = TRUE), lst)

###
celltype_col <- colnames(res)[1]
setcolorder(res, c(celltype_col, setdiff(names(res), celltype_col)))

###
order_vec <- c("Epithelium","Tcell","Bcell","Myelocyte","Mast","Fibroblasts","ECs")
cell_col <- names(res)[1]
#
res[, (cell_col) := factor(get(cell_col), levels = order_vec)]
res_sorted <- res[order(get(cell_col), na.last = TRUE)]

###sample×celltype_prop matrix
res_long <- melt(res_sorted, id.vars = names(res_sorted)[1],
                  variable.name = "sample", value.name = "proportion")
res_t <- dcast(res_long, sample ~ get(names(res_sorted)[1]), value.var = "proportion")

fwrite(res_t,"/home/data/private/scATACseq_5Nsample_integrated/Signac_pipeline/DECA/output/95sample/bulk_pred/95sample_BYES_ATACseq.DECA_inferred_celltype_proportion.scATACseq_5Nsample_integrated.txt",
       col.names=T,row.names=F,quote=F,sep="\t")
q()
