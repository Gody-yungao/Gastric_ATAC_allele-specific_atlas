##################################
###########FigureS23E&G###########
##################################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(dplyr)
library(ggplot2)
library(cowplot)
dir.create("/data1/gy/ATAC_for_review/FigureS23E&G/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS23E&G/output")
######################################
##########i.caqtl_sceqtl_coloc########
######################################
caqtl_sceqtl_coloc=fread("/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/colocalization_plot/NIPAL1/caqtl_sceqtl_coloc.txt")
###
ref1 <- "chr4:48090040:T:C"  
ref2 <- "chr4:48073300:G:C"  
shape = ifelse(caqtl_sceqtl_coloc$var_id == ref1 |caqtl_sceqtl_coloc$var_id == ref2, 23, 21)
names(shape) = caqtl_sceqtl_coloc$var_id
###
size = ifelse(caqtl_sceqtl_coloc$var_id == ref1 |caqtl_sceqtl_coloc$var_id == ref2, 3, 2)
names(size) = caqtl_sceqtl_coloc$var_id
###
caqtl_sceqtl_coloc$label = ifelse(caqtl_sceqtl_coloc$var_id == ref1 |caqtl_sceqtl_coloc$var_id == ref2, caqtl_sceqtl_coloc$var_id, '')
###
color = as.character(cut(caqtl_sceqtl_coloc$R2,breaks=c(0,0.2,0.4,0.6,0.8,1), labels=c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"), include.lowest=TRUE))
names(color) = caqtl_sceqtl_coloc$var_id
###
title = "COLOC.PP4 = 0.96"
p_caqtl_sceqtl_coloc = ggplot(caqtl_sceqtl_coloc,aes(x=-log10(p_eqtl),y=-log10(p_nominal)))+
          geom_point(aes(fill=var_id,size=var_id,shape=var_id),alpha=0.8)+
          geom_point(data=caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$label!='',],aes(x=-log10(p_eqtl),y=-log10(p_nominal),fill=var_id,size=var_id,shape=var_id))+
          scale_fill_manual(values=color,guide='none')+
          scale_shape_manual(values=shape,guide='none')+
          scale_size_manual(values=size,guide='none')+
          ggrepel::geom_text_repel(aes(label=label), max.overlaps = Inf)+
          xlab("Epithelium sc-eQTL -log10(P)")+
          ylab("caQTL -log10(P)")+
          labs(title = title)+
          theme_classic()+
          theme(plot.margin=unit(c(0.5, 1, 0.5, 0.5), "lines"),
          plot.title = element_text(
              hjust = 1e-2, 
              margin = margin(b = -12 * (stringr::str_count(title, "\n") + 1)))
          )
#
ref1_sceqtlP <- -log10(caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$var_id == ref1, ]$p_eqtl)  
ref1_caqtlP <- -log10(caqtl_sceqtl_coloc[caqtl_sceqtl_coloc$var_id == ref1, ]$p_nominal)  
#
p_caqtl_sceqtl_coloc <- p_caqtl_sceqtl_coloc +
  geom_point(data = data.frame(x = ref1_sceqtlP, y = ref1_caqtlP),
             aes(x = x, y = y), shape = 23, size = 3, fill = "purple", inherit.aes = FALSE)
  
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
       filename="chr4:48072992-48073492~epi_NIPAL1.caqtl_sceqtl_coloc.scatterplot.pdf",
       width=4,height=4)  ##FigureS23E

################################
##########ii.hyprcoloc##########(3D scatterplot)
################################
library("scatterplot3d")
hyprcoloc=fread("/data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/colocalization_plot/NIPAL1/caqtl_sceqtl_GWAS_hyprcoloc.txt")
###
ref1 <- "chr4:48090040:T:C"  ##hyprcoloc top SNP
ref2 <- "chr4:48073300:G:C"  
shape = ifelse(hyprcoloc$var_id == ref1 | hyprcoloc$var_id == ref2 , 18, 20)
names(shape) = hyprcoloc$var_id
###
size = ifelse(hyprcoloc$var_id == ref1 | hyprcoloc$var_id == ref2 , 3, 2)
names(size) = hyprcoloc$var_id
###
hyprcoloc$label = ifelse(hyprcoloc$var_id == ref1 | hyprcoloc$var_id == ref2 , hyprcoloc$var_id, '')
###
color = as.character(cut(hyprcoloc$R2,breaks=c(0,0.2,0.4,0.6,0.8,1), labels=c("#1A2B58", "#82BBE1", "#67AD32", "#E89920", "#D7261C"), include.lowest=TRUE))
names(color) = hyprcoloc$var_id
color[names(color) == ref1] <- "#6F4597"  
###
title = "Hyprcoloc.PP = 0.82"
pdf("chr4:48072992-48073492~sceQTL~GWAS.hyprcoloc.scatterplot.pdf",   ##FigureS23G
    width=7,height=7)
p_hyprcoloc = scatterplot3d(
              x = -log10(hyprcoloc$p_eqtl),
              y = -log10(hyprcoloc$Pgwas),
              z = -log10(hyprcoloc$p_nominal),
              pch = shape,
              angle = 40,
              color = color,
              cex.lab = 1,cex.axis = 1,cex.symbols = 2,
              main = title,
              type = 'p',
              xlab = "Epithelium sc-eQTL -log10(P)",
              ylab = "GWAS -log10(P)",
              zlab = "caQTL -log10(P)")
dev.off()
q()
