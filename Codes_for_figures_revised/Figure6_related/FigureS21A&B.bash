########################
######FigureS21A&B######
########################
#####################
#######1.QQplot######
#####################
mkdir /data1/gy/EAS_GWAS_subtype_meta/QQ_plot
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
cardia=fread("/data1/gy/EAS_GWAS_subtype_meta/cardia/meta/metal_output/GWAS_QCandFilter.cardia.metaResult")
noncardia=fread("/data1/gy/EAS_GWAS_subtype_meta/noncardia/meta/metal_output/GWAS_QCandFilter.noncardia.metaResult")

#############lambda
##
cardia$Zscore = cardia$Effect/cardia$StdErr
z_cardia = cardia$Zscore
lambda_cardia = round(median(z_cardia^2, na.rm = TRUE)/0.454, 3)
lambda_cardia
#[1] 1.01
##
noncardia$Zscore = noncardia$Effect/noncardia$StdErr
z_noncardia = noncardia$Zscore
lambda_noncardia = round(median(z_noncardia^2, na.rm = TRUE)/0.454, 3)
lambda_noncardia
#[1] 1.002
####
#
cardia = cardia[order(cardia$'P-value',decreasing = F),]
cardia$obs=-log10(cardia$'P-value')
cardia$exp=-log10(ppoints(length(cardia$'P-value')))
cardia=cardia[,c('obs','exp')]
cardia$Subtype="cardia"

#
noncardia = noncardia[order(noncardia$'P-value',decreasing = F),]
noncardia$obs=-log10(noncardia$'P-value')
noncardia$exp=-log10(ppoints(length(noncardia$'P-value')))
noncardia=noncardia[,c('obs','exp')]
noncardia$Subtype="noncardia"

##
GWAS=rbind(cardia,noncardia)

##############QQplot
library(ggplot2)
p <- ggplot(GWAS, aes(x = exp, y = obs)) +  
  geom_point(aes(color = Subtype), size = 3, alpha = 0.8, shape = 16) +  
  geom_abline() +  
  scale_color_manual(
    name = "Subtype",
    breaks = c("cardia", "noncardia"),
    values = c(cardia = "#F28E8E", noncardia = "#62B6FF"),
    drop = FALSE
  ) +
  scale_x_continuous(expand = c(0.01, 0.01)) +  
  labs(x = expression(paste("Expected -log"[10], "(", italic('P'), ")")),  
       y = expression(paste("Observed -log"[10], "(", italic('P'), ")"))) +  
  theme_bw() +  
  theme(panel.grid = element_blank(),  
        panel.border = element_blank(),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12, color = 'black', face = 'plain'),  
        axis.title = element_text(size = 12, color = 'black', face = 'plain'),  
        legend.text = element_text(size = 12),
        legend.title = element_blank(),
        legend.position = "none") 
##
dir.create("/data1/gy/ATAC_for_review/FigureS21A&B/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS21A&B/output")
ggsave(p,file="GWAS_QCandFilter.cardia_noncardia.QQplot.tiff", width=7, height=7, dpi=600) ##FigureS21A
q()

############################
#######2 manhattanplot######
############################
/Public/gaoyun/software/R-4.2.0/bin/R
suppressMessages(library(data.table))
suppressMessages(library(ggrepel))
suppressMessages(library(ggplot2))
suppressMessages(library(cowplot))
suppressMessages(library(dplyr))
#
cardia=fread("/data1/gy/EAS_GWAS_subtype_meta/cardia/meta/metal_output/GWAS_QCandFilter.cardia.metaResult")
noncardia=fread("/data1/gy/EAS_GWAS_subtype_meta/noncardia/meta/metal_output/GWAS_QCandFilter.noncardia.metaResult")
##
cardia[, c('chr','bp') := tstrsplit(MarkerName, ":", fixed = TRUE, keep = c(1, 2))]
noncardia[, c('chr','bp') := tstrsplit(MarkerName, ":", fixed = TRUE, keep = c(1, 2))]
cardia$Subtype="cardia"
noncardia$Subtype="noncardia"
cardia$logP=-log10(cardia$'P-value')
noncardia$logP=log10(noncardia$'P-value')
##
d=rbind(cardia,noncardia)
d$chr=as.numeric(d$chr)
d$bp=as.numeric(d$bp)

#
hg19_size=fread("/data1/gy/public/genome/hg19/hg19.chrom.sizes")
hg19_autosomes <- hg19_size[
  grepl("^chr[0-9]+$", V1) 
][
  order(as.numeric(sub("chr", "", V1))) 
]
#
hg19_autosomes$CHR <- as.numeric(sub("chr", "", hg19_autosomes$V1))

#
hg19_autosomes$V2 <- as.numeric(hg19_autosomes$V2) 
hg19_autosomes$cumlen <- cumsum(hg19_autosomes$V2)
hg19_autosomes$offset <- c(0, head(hg19_autosomes$cumlen, -1))

# 
tick_info <- hg19_autosomes %>%
  dplyr::mutate(center = offset + V2 / 2)

ticks <- tick_info$center
tick_labels <- paste0("chr", tick_info$CHR)

ticklim <- c(0, max(hg19_autosomes$cumlen))

#
d <- d %>%
  dplyr::filter(chr %in% 1:22) %>%
  dplyr::arrange(chr, bp)

#
d <- d %>%
  dplyr::left_join(hg19_autosomes[, c("CHR","offset")], by=c("chr"="CHR")) %>%
  dplyr::mutate(pos = bp + offset)

##############
cardia_light <- "#F5B3B3"
cardia_dark <- "#D95555"
noncardia_light <- "#8DCCFF"
noncardia_dark <- "#3B7FD6"

#
get_colors <- function(subtype, n_chr = 22) {
  if (subtype == "cardia") {
    cols <- rep(c(cardia_light, cardia_dark), ceiling(n_chr/2))[1:n_chr]
  } else {
    cols <- rep(c(noncardia_light, noncardia_dark), ceiling(n_chr/2))[1:n_chr]
  }
  return(cols)
}

#
d <- d %>%
  mutate(point_color = ifelse(Subtype == "cardia",
                               cardia_light,
                               noncardia_light)) %>%
  mutate(point_color = ifelse(chr %% 2 == 0,
                               ifelse(Subtype == "cardia", cardia_dark, noncardia_dark),
                               point_color))


##
chr_labs<-as.character(unique(d$chr))


##
ymax=max(d$logP,na.rm=T)+0.5
ymin=min(d$logP,na.rm=T)-0.5

##
p <- ggplot(d, aes(x = pos, y = logP, colour = point_color)) +  
  geom_point(size = 0.5) + 
  scale_color_identity() +
  scale_x_continuous(name = "Chromosome", breaks = ticks, labels = chr_labs, expand = c(0.01, 0.01)) +  
  scale_y_continuous(
    name = expression('-log'[10]*'(P)'),
    limits = c(ymin, ymax),
    breaks = c(-rev(seq(5, -ymin, by = 5)),seq(0, ymax, by = 5)),
    expand = c(0, 0)
  ) +  
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.3)
#
p <- p +
  theme_cowplot() +
  theme(
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(color = "black", linewidth = 0.3),
    axis.text.x = element_text(size = 7, hjust = 0.5),
    axis.text.y = element_text(size = 7),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA)
  )

##
setwd("/data1/gy/ATAC_for_review/FigureS21A&B/output")
ggsave(p, filename="GWAS_QCandFilter.cardia_noncardia.Pvalue.manhattan.tiff", dpi=600,width=7.5,height=5) ##FigureS21B
q()
