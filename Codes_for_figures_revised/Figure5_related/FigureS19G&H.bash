#####################################
#############FigureS19G&H#############
#####################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
###################################################
#############1.caQTL eQTL GWAS SNPlist#############
###################################################
#######caqtl
peakID="chr14:34896054-34896554"
caqtl=fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")  
caqtl=subset(caqtl,pheno_id %in% peakID)
caqtl=caqtl[,c("pheno_id","var_id","p_nominal")]
colnames(caqtl)[2:3]=c("caqtlID","p_caqtl")

#######262eqtl
symbol="SPTSSA"
eqtl=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_eQTL_coloc/input/262sample_ciseQTL_1MB_result.cis_qtl_pairs.chr1_22.with_symbol.for_caQTL_eQTL_coloc.txt")  
eqtl=subset(eqtl,gene_name %in% symbol)
eqtl=eqtl[,c("gene_id","gene_name","caqtlID","p_eqtl")]

#######sceqtl
symbol="SPTSSA"
type="epi"
sceqtl <- fread(paste0("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc/",type,"/input/",type,"_sceQTL_result.allpairs.withsymbol.for_caQTL_sceQTL_coloc.txt"))
sceqtl=subset(sceqtl,gene_name %in% symbol)
sceqtl=sceqtl[,c("gene_id","gene_name","caqtlID","p_eqtl")]
colnames(sceqtl)[4]="p_sceqtl"

############################################
#############2.file for plot#############
############################################
##LDr2 file
LDr2=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc_celltype_specific_OCR/chr14:34896054-34896554/LDr2/chr14:34896054-34896554.ld")
LDr2=LDr2[,c(6,7)]

#########################################
##########i.caqtl_262eqtl_coloc##########
#########################################
caqtl_eqtl_coloc=merge(caqtl,eqtl,by="caqtlID")
dim(caqtl_eqtl_coloc)
#[1] 794   6
##
caqtl_eqtl_coloc=merge(caqtl_eqtl_coloc,LDr2,by.x="caqtlID",by.y="SNP_B")
dim(caqtl_eqtl_coloc)
#[1] 789   7
fwrite(caqtl_eqtl_coloc,"/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc_celltype_specific_OCR/chr14:34896054-34896554/colocalization_plot/caqtl_eqtl_coloc.SPTSSA.txt",col.names=T,row.names=F,quote=F,sep="\t")

#########################################
##########ii.caqtl_sceqtl_coloc##########
#########################################
caqtl_sceqtl_coloc=merge(caqtl,sceqtl,by="caqtlID")
dim(caqtl_sceqtl_coloc)
#[1] 868   6
##
caqtl_sceqtl_coloc=merge(caqtl_sceqtl_coloc,LDr2,by.x="caqtlID",by.y="SNP_B")
dim(caqtl_sceqtl_coloc)
#[1] 856   7
fwrite(caqtl_sceqtl_coloc,"/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc_celltype_specific_OCR/chr14:34896054-34896554/colocalization_plot/caqtl_sceqtl_coloc.SPTSSA.txt",col.names=T,row.names=F,quote=F,sep="\t")

################################
#############3.plot#############
################################
suppressMessages(library(ggplot2))
suppressMessages(library(cowplot))
dir.create("/data1/gy/ATAC_for_review/FigureS19G&H/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS19G&H/output")
######################################
##########i.caqtl_eqtl_coloc##########
######################################
caqtl_eqtl_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc_celltype_specific_OCR/chr14:34896054-34896554/colocalization_plot/caqtl_eqtl_coloc.SPTSSA.txt")
###
ref1 <- "chr14:34890846:T:C"
ref2 <- "chr14:34896315:G:A"
shape = ifelse(caqtl_eqtl_coloc$caqtlID == ref1|caqtl_eqtl_coloc$caqtlID == ref2, 23, 21)
names(shape) = caqtl_eqtl_coloc$caqtlID
###
size = ifelse(caqtl_eqtl_coloc$caqtlID == ref1|caqtl_eqtl_coloc$caqtlID == ref2, 3, 2)
names(size) = caqtl_eqtl_coloc$caqtlID
###
caqtl_eqtl_coloc$label = ifelse(caqtl_eqtl_coloc$caqtlID == ref1|caqtl_eqtl_coloc$caqtlID == ref2, caqtl_eqtl_coloc$caqtlID, '')
###
color = as.character(cut(caqtl_eqtl_coloc$R2,breaks=c(0,0.2,0.4,0.6,0.8,1), labels=c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"), include.lowest=TRUE))
names(color) = caqtl_eqtl_coloc$caqtlID
###
title = "COLOC.PP4 = 0.21"
p_caqtl_eqtl_coloc = ggplot(caqtl_eqtl_coloc,aes(x=-log10(p_eqtl),y=-log10(p_caqtl)))+
          geom_point(aes(fill=caqtlID,size=caqtlID,shape=caqtlID),alpha=0.8)+
          geom_point(data=caqtl_eqtl_coloc[caqtl_eqtl_coloc$label!='',],aes(x=-log10(p_eqtl),y=-log10(p_caqtl),fill=caqtlID,size=caqtlID,shape=caqtlID))+
          scale_fill_manual(values=color,guide='none')+
          scale_shape_manual(values=shape,guide='none')+
          scale_size_manual(values=size,guide='none')+
          ggrepel::geom_text_repel(aes(label=label), max.overlaps = Inf)+
          xlab("Bulk eQTL -log10(P)")+
          ylab("caQTL -log10(P)")+
          labs(title = title)+
          theme_classic()+
          theme(plot.margin=unit(c(0.5, 1, 0.5, 0.5), "lines"),
          plot.title = element_text(
              hjust = 1e-2, 
              margin = margin(b = -12 * (stringr::str_count(title, "\n") + 1)))
          )
# 
ref1_eqtlP <- -log10(caqtl_eqtl_coloc[caqtl_eqtl_coloc$caqtlID == ref1, ]$p_eqtl)  
ref1_caqtlP <- -log10(caqtl_eqtl_coloc[caqtl_eqtl_coloc$caqtlID == ref1, ]$p_caqtl)  
ref2_eqtlP <- -log10(caqtl_eqtl_coloc[caqtl_eqtl_coloc$caqtlID == ref2, ]$p_eqtl)  
ref2_caqtlP <- -log10(caqtl_eqtl_coloc[caqtl_eqtl_coloc$caqtlID == ref2, ]$p_caqtl)  
#
p_caqtl_eqtl_coloc <- p_caqtl_eqtl_coloc +
  geom_point(data = data.frame(x = ref1_eqtlP, y = ref1_caqtlP),
             aes(x = x, y = y), shape = 23, size = 3, fill = "purple", inherit.aes = FALSE) +
  geom_point(data = data.frame(x = ref2_eqtlP, y = ref2_caqtlP),
             aes(x = x, y = y), shape = 23, size = 3, fill = "#D7261C", inherit.aes = FALSE)
  
###
legend_box = data.frame(x = 0.25, y = seq(0.85, 0.69, -0.04))
p_caqtl_eqtl_coloc_withlegend = ggdraw(p_caqtl_eqtl_coloc)+
              geom_rect(data = legend_box,
              aes(xmin = x, xmax = x + 0.04, ymin = y, ymax = y + 0.04),
              color = "black",
              fill = rev(c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"))) +
              draw_label("1", x = legend_box$x[1] + 0.04, y = legend_box$y[1]+0.04, hjust = -0.7, size = 7) +
              draw_label("0.8", x = legend_box$x[1] + 0.04, y = legend_box$y[1], hjust = -0.3, size = 7) +
              draw_label("0.6", x = legend_box$x[2] + 0.04, y = legend_box$y[2], hjust = -0.3, size = 7) +
              draw_label("0.4", x = legend_box$x[3] + 0.04, y = legend_box$y[3], hjust = -0.3, size = 7) +
              draw_label("0.2", x = legend_box$x[4] + 0.04, y = legend_box$y[4], hjust = -0.3, size = 7) +
              draw_label("0", x = legend_box$x[5] + 0.04, y = legend_box$y[5], hjust = -0.7, size = 7) +
              draw_label(parse(text = "r^2"), x = legend_box$x[1] + 0.02, y = legend_box$y[1], vjust = -2, size = 7) 
ggsave(p_caqtl_eqtl_coloc_withlegend,
       filename="caqtl_eqtl_coloc.SPTSSA.scatterplot.pdf",
       width=4,height=4)  ##FigureS19G

#########################################
##########ii.caqtl_sceqtl_coloc##########
#########################################
caqtl_sceqtl_coloc=fread("/data1/gy/ATACseq_RWAS/colocalization_final_262_CHN100K/caQTL_sceQTL_coloc_celltype_specific_OCR/chr14:34896054-34896554/colocalization_plot/caqtl_sceqtl_coloc.SPTSSA.txt")
###
ref1 <- "chr14:34890846:T:C"
ref2 <- "chr14:34896315:G:A"
shape = ifelse(caqtl_sceqtl_coloc$caqtlID == ref1|caqtl_sceqtl_coloc$caqtlID == ref2, 23, 21)
names(shape) = caqtl_sceqtl_coloc$caqtlID
###
size = ifelse(caqtl_sceqtl_coloc$caqtlID == ref1|caqtl_sceqtl_coloc$caqtlID == ref2, 3, 2)
names(size) = caqtl_sceqtl_coloc$caqtlID
###
caqtl_sceqtl_coloc$label = ifelse(caqtl_sceqtl_coloc$caqtlID == ref1|caqtl_sceqtl_coloc$caqtlID == ref2, caqtl_sceqtl_coloc$caqtlID, '')
###
color = as.character(cut(caqtl_sceqtl_coloc$R2,breaks=c(0,0.2,0.4,0.6,0.8,1), labels=c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"), include.lowest=TRUE))
names(color) = caqtl_sceqtl_coloc$caqtlID
###
title = "COLOC.PP4 = 0.95"
p_caqtl_sceqtl_coloc = ggplot(caqtl_sceqtl_coloc,aes(x=-log10(p_sceqtl),y=-log10(p_caqtl)))+
          geom_point(aes(fill=caqtlID,size=caqtlID,shape=caqtlID),alpha=0.8)+
          geom_point(data=caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$label!='',],aes(x=-log10(p_sceqtl),y=-log10(p_caqtl),fill=caqtlID,size=caqtlID,shape=caqtlID))+
          scale_fill_manual(values=color,guide='none')+
          scale_shape_manual(values=shape,guide='none')+
          scale_size_manual(values=size,guide='none')+
          ggrepel::geom_text_repel(aes(label=label), max.overlaps = Inf)+
          xlab("Bulk eQTL -log10(P)")+
          ylab("caQTL -log10(P)")+
          labs(title = title)+
          theme_classic()+
          theme(plot.margin=unit(c(0.5, 1, 0.5, 0.5), "lines"),
          plot.title = element_text(
              hjust = 1e-2, 
              margin = margin(b = -12 * (stringr::str_count(title, "\n") + 1)))
          )
#
ref1_sceqtlP <- -log10(caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$caqtlID == ref1, ]$p_sceqtl)  
ref1_caqtlP <- -log10(caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$caqtlID == ref1, ]$p_caqtl)  
ref2_sceqtlP <- -log10(caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$caqtlID == ref2, ]$p_sceqtl)  
ref2_caqtlP <- -log10(caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$caqtlID == ref2, ]$p_caqtl)  
#
p_caqtl_sceqtl_coloc <- p_caqtl_sceqtl_coloc +
  geom_point(data = data.frame(x = ref1_sceqtlP, y = ref1_caqtlP),
             aes(x = x, y = y), shape = 23, size = 3, fill = "purple", inherit.aes = FALSE) +
  geom_point(data = data.frame(x = ref2_sceqtlP, y = ref2_caqtlP),
             aes(x = x, y = y), shape = 23, size = 3, fill = "#D7261C", inherit.aes = FALSE)
  
###
legend_box = data.frame(x = 0.25, y = seq(0.85, 0.69, -0.04))
p_caqtl_sceqtl_coloc_withlegend = ggdraw(p_caqtl_sceqtl_coloc)+
              geom_rect(data = legend_box,
              aes(xmin = x, xmax = x + 0.04, ymin = y, ymax = y + 0.04),
              color = "black",
              fill = rev(c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"))) +
              draw_label("1", x = legend_box$x[1] + 0.04, y = legend_box$y[1]+0.04, hjust = -0.7, size = 7) +
              draw_label("0.8", x = legend_box$x[1] + 0.04, y = legend_box$y[1], hjust = -0.3, size = 7) +
              draw_label("0.6", x = legend_box$x[2] + 0.04, y = legend_box$y[2], hjust = -0.3, size = 7) +
              draw_label("0.4", x = legend_box$x[3] + 0.04, y = legend_box$y[3], hjust = -0.3, size = 7) +
              draw_label("0.2", x = legend_box$x[4] + 0.04, y = legend_box$y[4], hjust = -0.3, size = 7) +
              draw_label("0", x = legend_box$x[5] + 0.04, y = legend_box$y[5], hjust = -0.7, size = 7) +
              draw_label(parse(text = "r^2"), x = legend_box$x[1] + 0.02, y = legend_box$y[1], vjust = -2, size = 7) 
ggsave(p_caqtl_sceqtl_coloc_withlegend,
       filename="caqtl_sceqtl_coloc.SPTSSA.scatterplot.pdf",
       width=4,height=4) ##FigureS19H
q()