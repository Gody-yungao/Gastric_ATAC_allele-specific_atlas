######################
######FigureS21D######
######################
######################
########1.LD r2#######
######################
targetPeak="chr6:41024758-41025258"
ref="chr6:41007835:A:T"
plink --bfile /data1/gy/ATACseq_RWAS/RWAS_CHN100K/ldref/1KG_EAS_no_indel \
      --r2 \
      --ld-snp $ref \
      --ld-window-kb 400 \
      --ld-window 99999 \
      --ld-window-r2 0 \
      --out /data1/gy/ATACseq_RWAS/RWAS_subtype_CHN100K/GC_candidate_region/chr6:41024758-41025258/LDr2/${targetPeak}

###############################
########2.locuszoom plot#######
###############################
conda activate R_base
R
suppressMessages(library(data.table))  
suppressMessages(library(dplyr))  
suppressMessages(library(ggplot2))
suppressMessages(library(dplyr))
suppressMessages(library(cowplot))
suppressMessages(library(data.table))
suppressMessages(library(AnnotationDbi))
suppressMessages(library(ggbio))
suppressMessages(library(GenomicRanges))
suppressMessages(library(patchwork))
suppressMessages(library(stringr))  
suppressMessages(library(scales))
suppressMessages(library(TxDb.Hsapiens.UCSC.hg19.knownGene))

##
targetPeak <- "chr6:41024758-41025258"
ref1 <- "chr6:41007835:A:T"  
ref2 <- "chr6:41025081:C:A"
outdir <- "/data1/gy/ATAC_for_review/FigureS21D/output"
dir.create(outdir, recursive=T)

#
chr <- sub("^(chr\\d+):.*", "\\1", ref1)
ref1_1 <- sub("chr(\\d+):(\\d+):.*", "\\1:\\2", ref1)  
ref1_pos <- as.numeric(sub(".*:", "", ref1_1))
ref2_1 <- sub("chr(\\d+):(\\d+):.*", "\\1:\\2", ref2)  
ref2_pos <- as.numeric(sub(".*:", "", ref2_1))
#
start_end <- sub(".*:(\\d+)-(\\d+)", "\\1 \\2", targetPeak)  
start <- as.numeric(unlist(strsplit(start_end, " "))[1])  
end <- as.numeric(unlist(strsplit(start_end, " "))[2])  

##caQTL
caQTL <- fread("/data1/gy/ATACseq_RWAS/caQTL_CHN100K/caQTL_model_result/TMM_exp/19.sex_age_Hp_lesion_celltype-proportion_PC1_5_peer1_9/200kb_nominal/90sample_caQTL_200kb_nominal_result.withFDR.txt")  
caQTL = caQTL %>% filter(pheno_id == targetPeak)
caQTL <- caQTL %>% mutate(bp = str_extract(var_id, "(?<=:)[^:]+"))  
caQTL$bp <- as.numeric(caQTL$bp)  
caQTL$logP = -log10(caQTL$p_nominal)

##GWAS meta
GWAS <- fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/caQTL_GWAS_coloc/input/GWAS_QCandFilter.metaResult_new.for_coloc")  
chr_target <- as.integer(substr(chr, 4, nchar(chr)))
GWAS = GWAS %>% filter(chr == chr_target)
GWAS$logP = -log10(GWAS$Pgwas)

##cardia
cardia <- fread("/data1/gy/ATACseq_RWAS/RWAS_subtype_CHN100K/caQTL_GWAS_coloc/cardia/input/GWAS_QCandFilter.cardia.metaResult.for_coloc")  
chr_target <- as.integer(substr(chr, 4, nchar(chr)))
cardia = cardia %>% filter(chr == chr_target)
cardia$logP = -log10(cardia$Pgwas)

##noncardia
noncardia <- fread("/data1/gy/ATACseq_RWAS/RWAS_subtype_CHN100K/caQTL_GWAS_coloc/noncardia/input/GWAS_QCandFilter.noncardia.metaResult.for_coloc")  
chr_target <- as.integer(substr(chr, 4, nchar(chr)))
noncardia = noncardia %>% filter(chr == chr_target)
noncardia$logP = -log10(noncardia$Pgwas)

##
Peak <- fread("/data1/gy/ATACseq_RWAS/ATACseq/macs2/iterative_peak_filtering/7.combined_extend_peak_501bp_rmBlacklist_Iteratively_filter_Nomarlized_Iteratively_filter_2rep_SPM4/95sample/95sample_IterativeOverlapPeakSet.sort.bed", header = FALSE)  
Peak$name <- paste0(Peak$V1, ":", Peak$V2 + 1, "-", Peak$V3)  

#
LDr2 <- fread(paste0("/data1/gy/ATACseq_RWAS/RWAS_subtype_CHN100K/GC_candidate_region/", targetPeak, "/LDr2/",targetPeak,".ld"))  
LDr2 <- LDr2[, c(6,7)]  
color = as.character(cut(LDr2$R2,breaks=c(0,0.2,0.4,0.6,0.8,1), labels=c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"), include.lowest=TRUE))
names(color) = LDr2$SNP_B

#
caQTL <- subset(caQTL, var_id %in% LDr2$SNP_B)
GWAS <- subset(GWAS, caqtlID %in% LDr2$SNP_B)  
cardia <- subset(cardia, caqtlID %in% LDr2$SNP_B)  
noncardia <- subset(noncardia, caqtlID %in% LDr2$SNP_B)  

###
region_start <- start-200000
region_end <- end+200000

txdb <- AnnotationDbi::loadDb("/data1/gy/public/genome/hg19/txdb_v19_hg19.sqlite")
gr = GenomicRanges::GRanges(seqnames = chr, ranges = IRanges(region_start, region_end))
gr_Peak=with(Peak, GRanges(V1, IRanges(start = V2 + 1, end = V3, name = name)))  

################
##
p_gene <- ggplot() + theme_classic() +
  geom_alignment(
    txdb,
    which = gr,
    cds.rect.h = 0.1,
    color = "black",
    fill = "black",
    label.size = 3,
    arrow.rate = 0.015,
    length = unit(0.2, "cm"),
    gap.geom = 'arrow'
  ) +
  ylim(c(0.75,1.25)) +
  theme(axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        axis.line.y=element_blank(),
        axis.title.x = element_text(size=14), axis.text.x = element_text(size=12)
  ) +ylab("") + xlab(paste0(chr,' (Mb)'))+
  scale_x_continuous(labels=function(x){sprintf('%.1f',x/1e6)}, expand = expansion(mult = c(0, 0)), limit=c(region_start,region_end)) +
  geom_vline(xintercept = ref1_pos, linetype=2) +
  geom_vline(xintercept = ref2_pos, linetype=2) +
  geom_point(aes(x=ref1_pos, y=1), shape=23, size=3, fill="purple") +
  geom_point(aes(x=ref2_pos, y=1), shape=23, size=3, fill="#D7261C")

###############
gr_Peak_sub = gr_Peak[gr_Peak %within% gr]
# convert to data.frame
df_loc = as.data.frame(gr_Peak_sub) 
df_loc$status = 0
df_loc$status[which(df_loc$start==start)] = 1
##color
col = c()
if( any(df_loc$status==0)){
    col = append(col, "black")
}
if( any(df_loc$status==1)){
    col = append(col, "red")
}
#
df_loc$status <- as.factor(df_loc$status)  
#
p_Peak = ggplot(df_loc) +   
  geom_segment(aes(x = start, y = 0, xend = end, yend = 0, color = status), size = 8) +   
  scale_x_continuous(expand = c(0, 0), limits = c(region_start, region_end)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1)) +   
  scale_color_manual(values = col) +   
  theme_bw() +   
  theme(  
    legend.position = "none",   
    axis.title = element_blank(),   
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.y = element_blank(),   
    axis.line.y = element_blank(),   
    panel.grid = element_blank(),   
    axis.text.y = element_blank(),  
    panel.background = element_blank(),   
    strip.background = element_blank(),   
    rect = element_rect(fill = "white", linetype = 0)  
  ) 

############### caQTL plot
###
shape_caQTL = ifelse(caQTL$var_id == ref1|caQTL$var_id == ref2, 23, 21)
names(shape_caQTL) = caQTL$var_id
###
size_caQTL = ifelse(caQTL$var_id == ref1|caQTL$var_id == ref2, 3, 2)
names(size_caQTL) = caQTL$var_id
###
caQTL$label = ifelse(caQTL$var_id == ref1|caQTL$var_id == ref2, caQTL$var_id, '')
###
caQTL_title = paste0(targetPeak," caQTL")
p_caQTL = ggplot(caQTL,aes(x=bp,y=logP))+
          geom_point(aes(fill=var_id,size=var_id,shape=var_id),alpha=0.8)+
          geom_point(data=caQTL[caQTL$label!='',],aes(x=bp,logP,fill=var_id,size=var_id,shape=var_id))+
          scale_fill_manual(values=color,guide='none')+
          scale_shape_manual(values=shape_caQTL,guide='none')+
          scale_size_manual(values=size_caQTL,guide='none')+
          scale_x_continuous(labels=function(x){sprintf('%.1f',x/1e6)}, expand = expansion(mult = c(0, 0)), limit=c(region_start,region_end))+
          ggrepel::geom_text_repel(aes(label=label), max.overlaps = Inf)+
          xlab(paste0(chr,' (Mb)'))+
          ylab(bquote(-log[10]*'(P)'))+
          labs(title = caQTL_title)+
          theme_classic()+
          theme(plot.margin=unit(c(0.5, 1, 0.5, 0.5), "lines"),
          plot.title = element_text(
              hjust = 1e-2, 
              margin = margin(b = -12 * (stringr::str_count(caQTL_title, "\n") + 1)))
          ) + 
         scale_y_continuous(limits = c(-0.1, max(caQTL$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0, 0.05)))
p_caQTL =p_caQTL + geom_vline(xintercept = ref1_pos, linetype=2) +
          geom_point(aes(x=ref1_pos, y=caQTL[caQTL$bp ==ref1_pos,]$logP), shape=23, size=3, fill="purple")  
p_caQTL =p_caQTL + geom_vline(xintercept = ref2_pos, linetype=2) +
          geom_point(aes(x=ref2_pos, y=caQTL[caQTL$bp ==ref2_pos,]$logP), shape=23, size=3, fill="#D7261C")  

############### GWAS plot
###
shape_GWAS = ifelse(GWAS$caqtlID == ref1|GWAS$caqtlID == ref2, 23, 21)
names(shape_GWAS) = GWAS$caqtlID
###
size_GWAS = ifelse(GWAS$caqtlID == ref1|GWAS$caqtlID == ref2, 3, 2)
names(size_GWAS) = GWAS$caqtlID
###
GWAS$label = ifelse(GWAS$caqtlID == ref1|GWAS$caqtlID == ref2, GWAS$caqtlID, '')
###
GWAS_title = "GC GWAS"
p_GWAS = ggplot(GWAS,aes(x=bp,y=logP))+
          geom_point(aes(fill=caqtlID,size=caqtlID,shape=caqtlID),alpha=0.8)+
          geom_point(data=GWAS[GWAS$label!='',],aes(x=bp,logP,fill=caqtlID,size=caqtlID,shape=caqtlID))+
          scale_fill_manual(values=color,guide='none')+
          scale_shape_manual(values=shape_GWAS,guide='none')+
          scale_size_manual(values=size_GWAS,guide='none')+
          scale_x_continuous(labels=function(x){sprintf('%.1f',x/1e6)}, expand = expansion(mult = c(0, 0)), limit=c(region_start,region_end))+
          ggrepel::geom_text_repel(aes(label=label), max.overlaps = Inf)+
          xlab(paste0(chr,' (Mb)'))+
          ylab(bquote(-log[10]*'(P)'))+
          labs(title = GWAS_title)+
          theme_classic()+
          theme(plot.margin=unit(c(0.5, 1, 0.5, 0.5), "lines"),
          plot.title = element_text(
              hjust = 1e-2, 
              margin = margin(b = -12 * (stringr::str_count(GWAS_title, "\n") + 1)))
          ) + 
          scale_y_continuous(limits = c(-0.1, max(GWAS$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0, 0.05)))
p_GWAS =p_GWAS + geom_vline(xintercept = ref1_pos, linetype=2) +
          geom_point(aes(x=ref1_pos, y=GWAS[GWAS$bp ==ref1_pos,]$logP), shape=23, size=3, fill="purple") 
p_GWAS =p_GWAS + geom_vline(xintercept = ref2_pos, linetype=2) +
          geom_point(aes(x=ref2_pos, y=GWAS[GWAS$bp ==ref2_pos,]$logP), shape=23, size=3, fill="#D7261C") 
		  
############### cardia plot
###
shape_cardia = ifelse(cardia$caqtlID == ref1|cardia$caqtlID == ref2, 23, 21)
names(shape_cardia) = cardia$caqtlID
###
size_cardia = ifelse(cardia$caqtlID == ref1|cardia$caqtlID == ref2, 3, 2)
names(size_cardia) = cardia$caqtlID
###
cardia$label = ifelse(cardia$caqtlID == ref1|cardia$caqtlID == ref2, cardia$caqtlID, '')
###
cardia_title = "Cardia GC GWAS"
p_cardia = ggplot(cardia,aes(x=bp,y=logP))+
          geom_point(aes(fill=caqtlID,size=caqtlID,shape=caqtlID),alpha=0.8)+
          geom_point(data=cardia[cardia$label!='',],aes(x=bp,logP,fill=caqtlID,size=caqtlID,shape=caqtlID))+
          scale_fill_manual(values=color,guide='none')+
          scale_shape_manual(values=shape_cardia,guide='none')+
          scale_size_manual(values=size_cardia,guide='none')+
          scale_x_continuous(labels=function(x){sprintf('%.1f',x/1e6)}, expand = expansion(mult = c(0, 0)), limit=c(region_start,region_end))+
          ggrepel::geom_text_repel(aes(label=label), max.overlaps = Inf)+
          xlab(paste0(chr,' (Mb)'))+
          ylab(bquote(-log[10]*'(P)'))+
          labs(title = cardia_title)+
          theme_classic()+
          theme(plot.margin=unit(c(0.5, 1, 0.5, 0.5), "lines"),
          plot.title = element_text(
              hjust = 1e-2, 
              margin = margin(b = -12 * (stringr::str_count(cardia_title, "\n") + 1)))
          ) + 
          scale_y_continuous(limits = c(-0.1, max(cardia$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0, 0.05)))
p_cardia =p_cardia + geom_vline(xintercept = ref1_pos, linetype=2) +
          geom_point(aes(x=ref1_pos, y=cardia[cardia$bp ==ref1_pos,]$logP), shape=23, size=3, fill="purple") 
p_cardia =p_cardia + geom_vline(xintercept = ref2_pos, linetype=2) +
          geom_point(aes(x=ref2_pos, y=cardia[cardia$bp ==ref2_pos,]$logP), shape=23, size=3, fill="#D7261C") 
		  

############### noncardia plot
###
shape_noncardia = ifelse(noncardia$caqtlID == ref1|noncardia$caqtlID == ref2, 23, 21)
names(shape_noncardia) = noncardia$caqtlID
###
size_noncardia = ifelse(noncardia$caqtlID == ref1|noncardia$caqtlID == ref2, 3, 2)
names(size_noncardia) = noncardia$caqtlID
###
noncardia$label = ifelse(noncardia$caqtlID == ref1|noncardia$caqtlID == ref2, noncardia$caqtlID, '')
###
noncardia_title = "Non-cardia GC GWAS"
p_noncardia = ggplot(noncardia,aes(x=bp,y=logP))+
          geom_point(aes(fill=caqtlID,size=caqtlID,shape=caqtlID),alpha=0.8)+
          geom_point(data=noncardia[noncardia$label!='',],aes(x=bp,logP,fill=caqtlID,size=caqtlID,shape=caqtlID))+
          scale_fill_manual(values=color,guide='none')+
          scale_shape_manual(values=shape_noncardia,guide='none')+
          scale_size_manual(values=size_noncardia,guide='none')+
          scale_x_continuous(labels=function(x){sprintf('%.1f',x/1e6)}, expand = expansion(mult = c(0, 0)), limit=c(region_start,region_end))+
          ggrepel::geom_text_repel(aes(label=label), max.overlaps = Inf)+
          xlab(paste0(chr,' (Mb)'))+
          ylab(bquote(-log[10]*'(P)'))+
          labs(title = noncardia_title)+
          theme_classic()+
          theme(plot.margin=unit(c(0.5, 1, 0.5, 0.5), "lines"),
          plot.title = element_text(
              hjust = 1e-2, 
              margin = margin(b = -12 * (stringr::str_count(noncardia_title, "\n") + 1)))
          ) + 
          scale_y_continuous(limits = c(-0.1, max(noncardia$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0, 0.05)))  # 设置 y 轴下限为 -0.1
p_noncardia =p_noncardia + geom_vline(xintercept = ref1_pos, linetype=2) +
          geom_point(aes(x=ref1_pos, y=noncardia[noncardia$bp ==ref1_pos,]$logP), shape=23, size=3, fill="purple") 
p_noncardia =p_noncardia + geom_vline(xintercept = ref2_pos, linetype=2) +
          geom_point(aes(x=ref2_pos, y=noncardia[noncardia$bp ==ref2_pos,]$logP), shape=23, size=3, fill="#D7261C") 
		  

###############together
p_together <- p_caQTL + scale_y_continuous(limits = c(-0.1, max(caQTL$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0.05, 0.15))) + theme(axis.text.x = element_blank(), axis.title.x = element_blank()) + 
              p_GWAS + scale_y_continuous(limits = c(-0.1, max(GWAS$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0.05, 0.15))) + theme(axis.text.x = element_blank(), axis.title.x = element_blank()) + 
              p_cardia + scale_y_continuous(limits = c(-0.1, max(cardia$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0.05, 0.15))) + theme(axis.text.x = element_blank(), axis.title.x = element_blank()) + 
              p_noncardia + scale_y_continuous(limits = c(-0.1, max(noncardia$logP, na.rm = TRUE) * 1.05), expand = expansion(mult = c(0.05, 0.15))) + theme(axis.text.x = element_blank(), axis.title.x = element_blank()) + 
              p_Peak +
              p_gene +
              plot_layout(nrow = 6, heights = c(0.7, 0.7, 0.7, 0.7, 0.2, 0.4))
###
legend_box = data.frame(x = 0.9, y = seq(0.95, 0.87, -0.02))
p_together_withlegend = ggdraw(p_together)+
              geom_rect(data = legend_box,
              aes(xmin = x, xmax = x + 0.02, ymin = y, ymax = y + 0.02),
              color = "black",
              fill = rev(c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"))) +
              draw_label("1", x = legend_box$x[1] + 0.02, y = legend_box$y[1]+0.02, hjust = -0.7, size = 7) +
              draw_label("0.8", x = legend_box$x[1] + 0.02, y = legend_box$y[1], hjust = -0.3, size = 7) +
              draw_label("0.6", x = legend_box$x[2] + 0.02, y = legend_box$y[2], hjust = -0.3, size = 7) +
              draw_label("0.4", x = legend_box$x[3] + 0.02, y = legend_box$y[3], hjust = -0.3, size = 7) +
              draw_label("0.2", x = legend_box$x[4] + 0.02, y = legend_box$y[4], hjust = -0.3, size = 7) +
              draw_label("0", x = legend_box$x[5] + 0.02, y = legend_box$y[5], hjust = -0.7, size = 7) +
              draw_label(parse(text = "r^2"), x = legend_box$x[1]+0.01, y = legend_box$y[1], vjust = -2, size = 7)
ggplot2::ggsave(p_together_withlegend,filename=paste0(outdir,"/",targetPeak,".caQTL_GWAS_entire_subtype.locuszoomplot.pdf"),width=150, height=250, units="mm") ##FigureS21D
q()
