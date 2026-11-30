############################
#########FigureS23B#########
############################
/Public/gaoyun/software/R-4.2.0/bin/R
library(data.table)
##
rwas <- fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/sig/RWAS.fdr0.1.sig.result.txt")
OCR="chr4:48072992-48073492"
rwas=subset(rwas,ID==OCR)

##
upper <- rwas$P1
lower <- rwas$P0
min.limit <- lower - 200000
max.limit <- upper + 200000

##
library(dplyr)
library(tidyr)
dat <- read.csv("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/postprocess_perOCR/chr4:48072992-48073492.loc_1.cond.csv") %>%
    drop_na(GWAS.LOGP) %>%
    filter(POS >= min.limit) %>%
    filter(POS <= max.limit)

##
rawgwas <- dat %>%
    select(POS, logpv=GWAS.LOGP) %>%
    mutate(note = "Main GWAS")
condgwas <- dat %>%
    select(POS, logpv= GWAS_cond.LOGP) %>%
    mutate(note = "Conditioned on\npredictor")
dat1 <- rbind(rawgwas,condgwas)

##
library(ggplot2)
GWASp0 <- ggplot(data = dat1, aes(x = POS/1e6, y = logpv)) +
    geom_point(
        aes(color = note), pch = 16,
        size = 1.2, alpha = 1
    ) +
    scale_color_manual(
        values = rev(c("grey", "#F08E59")),
        name = ""
    ) +
    xlab("chr4 (Mb)") +
    ylab(expression("GWAS"~"-log"[10]*"("*italic("P")*")")) +
    scale_x_continuous(expand = c(0.005, 0.005)) +
    scale_y_continuous(expand = c(0.02, 0.02))
GWASp1 <- GWASp0 +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_blank(),

    #
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),

    axis.text.x = element_text(size = 8, color = "black", margin = margin(t = 6)),
    axis.text.y = element_text(size = 8, color = "black", margin = margin(r = 6)),

    #
    axis.ticks.length.x = unit(0.15, "cm"),
    axis.ticks.length.y = unit(0.15, "cm"),
    axis.ticks = element_line(color = "black", linewidth = 0.3),

    axis.title.x = element_text(size = 10, color = "black"),
    axis.title.y = element_text(size = 10, color = "black"),

    legend.position = c(0.85, 0.8),
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 0.5
    )
  ) +
  #
  coord_cartesian(clip = "off")
##
dir.create("/data1/gy/ATAC_for_review/FigureS23B/output",recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS23B/output")
ggsave(GWASp1,filename="chr4:48072992-48073492.loc_1.cond.scatterplot.pdf",
       width=4,height=2.5) ##FigureS23B
q()
