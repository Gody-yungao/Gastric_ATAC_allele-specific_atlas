########################
######FigureS20A&B######
########################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
library(ggplot2)
GWAS=fread("/data1/gy/EAS_GWAS_meta/GWAS_QCandFilter.new.metaResult")
GWAS$Zscore = GWAS$Effect/GWAS$StdErr
fwrite(GWAS,"/data1/gy/EAS_GWAS_meta/GWAS_QCandFilter.withZscore.new.metaResult", col.names=T,row.names=F,sep="\t",quote=F)

################
####1.QQplot####
################
#############lambda
z = GWAS$Zscore
lambda = round(median(z^2, na.rm = TRUE)/0.454, 3)
lambda
#[1] 1.071

#
GWAS = GWAS[order(GWAS$'P-value',decreasing = F),]
GWAS$obs=-log10(GWAS$'P-value')
GWAS$exp=-log10(ppoints(length(GWAS$'P-value')))
GWAS=GWAS[,c('obs','exp')]

##############QQplot
library(ggplot2)
p <- ggplot(GWAS, aes(x = exp, y = obs)) +  
   geom_point(size = 3, color = "#dd3497B2") +  
  geom_abline() +  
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
dir.create("/data1/gy/ATAC_for_review/FigureS20A&B/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS20A&B/output")
ggsave(p,file="GWAS_QCandFilter.new.metaResult.QQplot.tiff", width=14, height=7, dpi=600) ##FigureS20A

#################################
####2.manhattan plot (zscore)####
#################################
/Public/gaoyun/software/R-4.2.0/bin/R
suppressMessages(library(data.table))
suppressMessages(library(ggrepel))
suppressMessages(library(ggplot2))
suppressMessages(library(cowplot))
suppressMessages(library(dplyr))
# 
d=as.data.frame(fread("/data1/gy/EAS_GWAS_meta/GWAS_QCandFilter.withZscore.new.metaResult",header=T))
d <- d %>%
  mutate(Zscore_adjusted = ifelse(Freq1 > 0.5, -Zscore, Zscore))
  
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

#
z_genome_Thresh <- qnorm(1 - 5e-8/2)
z_suggestive_Thresh <- qnorm(1 - 5e-4/2)

##
mycols=rep(c("gray35","gray72"),60)

##
chr_labs<-as.character(unique(d$chr))

##
ylimit=max(abs(d$Zscore_adjusted),na.rm=T)+1

##
p <- ggplot(d, aes(x = pos, y = Zscore_adjusted, colour = factor(chr))) +  
  geom_point(size = 0.5) +  
  scale_x_continuous(name = "Chromosome", breaks = ticks, labels = chr_labs) +  
  scale_y_continuous(
    name = "Z score",
    limits = c(-ylimit, ylimit),
    breaks = seq(0, ylimit, by = 5) %>% c(-rev(seq(0, ylimit, by = 5)), seq(0, ylimit, by = 5))
  ) +  
  scale_colour_manual(values = mycols, guide = FALSE) +  
  geom_hline(yintercept = 0, colour = "black")

#
p <- p +
  theme_cowplot() +
  theme(
    axis.text.x = element_text(size = 7, hjust = 0.5),
    axis.text.y = element_text(size = 7),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA)
  )

##
setwd("/data1/gy/ATAC_for_review/FigureS20A&B/output")
ggsave(p, filename="GWAS_QCandFilter.new.metaResult.Zscore.manhattan.tiff", dpi=600,width=7.5,height=4) ##FigureS20B
q()