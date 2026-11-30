######################
######FigureS21C######
######################
/Public/gaoyun/software/R-4.2.0/bin/R
library(dplyr)
library(data.table)
library(ggplot2)
library(stringr)
##
RWAS=fread("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/fusion/output/GC_GWAS/merged_filter/sig/RWAS.fdr0.1.sig.result.txt")
cardia <- fread("/data1/gy/ATACseq_RWAS/RWAS_subtype_CHN100K/fusion/output/GC_cardia_GWAS/merged_filter/cv/cardia.RWAS.result.txt",
                colClasses = list(character = "PANEL"))
noncardia <- fread("/data1/gy/ATACseq_RWAS/RWAS_subtype_CHN100K/fusion/output/GC_noncardia_GWAS/merged_filter/cv/noncardia.RWAS.result.txt",
                   colClasses = list(character = "PANEL"))
cardia$Subtype <- "cardia"
noncardia$Subtype <- "noncardia"
##
cardia=subset(cardia, cardia$ID %in% RWAS$ID)
noncardia=subset(noncardia, noncardia$ID %in% RWAS$ID)
dim(cardia)
#[1] 27 21
dim(noncardia)
#[1] 27 21
##
RWAS_subtype=rbind(cardia,noncardia)
RWAS_subtype <- RWAS_subtype[order(CHR, P0)]

##plot
df <- RWAS_subtype %>%
  mutate(
    Subtype = as.character(Subtype),
    ID = factor(ID, levels = unique(ID)),
    x_center = as.numeric(ID),
    x_numeric = x_center + if_else(Subtype == "cardia", -0.18, 0.18)
  )
##Zdiff
RWAS_wide <- dcast(RWAS_subtype, ID + CHR + P0 + P1 ~ Subtype, 
                   value.var = c("TWAS.Z", "TWAS.P"))
##
N_case_cardia <- 3509
N_case_noncardia <- 5557
N_ctrl  <- 8641
N_cardia <- N_case_cardia + N_ctrl
N_noncardia <- N_case_noncardia + N_ctrl
rho <- sqrt(N_case_cardia*N_case_noncardia) / sqrt(N_cardia * N_noncardia)

##
RWAS_wide[
    ,Zdiff := fifelse(
      (TWAS.P_cardia < 0.05 | TWAS.P_noncardia < 0.05),
      (TWAS.Z_cardia - TWAS.Z_noncardia) / sqrt(2 * (1 - rho)),
      NA_real_
    )
]
RWAS_wide[, Zdiff_p := 2 * (1 - pnorm(abs(Zdiff)))]
RWAS_wide <- RWAS_wide[order(CHR, P0)]

##
df <- df %>%
  left_join(
    RWAS_wide[, .(ID, Zdiff_p)],
    by = "ID"
  )
fwrite(df, "/data1/gy/ATACseq_RWAS/RWAS_subtype_CHN100K/cardia_vs_noncardia/RWAS.27OCRs.fdr0.1.sig.result.cardia_vs_noncardia.txt",col.names=T,row.names=F,quote=F,sep="\t")

##
df_sig <- df %>%
  filter(!is.na(Zdiff_p)) %>%
  group_by(ID) %>%
  summarise(
    x_cardia = x_numeric[Subtype == "cardia"],
    y_cardia = TWAS.Z[Subtype == "cardia"],
    x_noncardia = x_numeric[Subtype == "noncardia"],
    y_noncardia = TWAS.Z[Subtype == "noncardia"],
    Zdiff_p = first(Zdiff_p),
    .groups = 'drop'
  ) %>%
  filter(!is.na(x_cardia) & !is.na(x_noncardia) & Zdiff_p < 0.05) %>%
  mutate(
    y_max = pmax(y_cardia, y_noncardia),
    y_min = pmin(y_cardia, y_noncardia),
    x_mid = (x_cardia + x_noncardia) / 2,
    #
    bracket_position = if_else(y_max < 0, "below", "above"),
    #
    y_start = if_else(bracket_position == "below", y_min, y_max),
    #
    y_bracket = if_else(bracket_position == "below", y_min - 0.4, y_max + 0.4),
    #
    star_y = if_else(bracket_position == "below", y_min - 0.7, y_max + 0.7)
  )

#
z_threshold <- qnorm(1 - 0.05/2)
p <- ggplot(df, aes(x = x_numeric, y = TWAS.Z)) +
  #
  geom_segment(aes(x = x_numeric, xend = x_numeric, y = 0, yend = TWAS.Z),
               color = "black", linewidth = 0.65, alpha = 0.85) +
  #
  geom_point(aes(fill = Subtype),
             shape = 21, size = 3.6, stroke = 0.45,
             color = "black", alpha = 1) +
  
  #
  geom_segment(data = df_sig,
               aes(x = x_cardia, y = y_start, xend = x_cardia, yend = y_bracket),
               inherit.aes = FALSE, color = "black", linewidth = 0.5) +
  #
  geom_segment(data = df_sig,
               aes(x = x_noncardia, y = y_start, xend = x_noncardia, yend = y_bracket),
               inherit.aes = FALSE, color = "black", linewidth = 0.5) +
  #
  geom_segment(data = df_sig,
               aes(x = x_cardia, y = y_bracket, xend = x_noncardia, yend = y_bracket),
               inherit.aes = FALSE, color = "black", linewidth = 0.5) +
  #
  geom_text(data = df_sig,
            aes(x = x_mid, y = star_y,
                label = case_when(
                  Zdiff_p < 0.001 ~ "***",
                  Zdiff_p < 0.01 ~ "**",
                  Zdiff_p < 0.05 ~ "*",
                  TRUE ~ ""
                )),
            inherit.aes = FALSE, size = 5, hjust = 0.5) +
  
  #
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_hline(yintercept =  z_threshold, linetype = "dashed", color = "black", linewidth = 0.6, alpha = 0.7) +
  geom_hline(yintercept = -z_threshold, linetype = "dashed", color = "black", linewidth = 0.6, alpha = 0.7) +
  
  #
  scale_fill_manual(
    name = "Subtype",
    breaks = c("cardia", "noncardia"),
    values = c(cardia = "#F28E8E", noncardia = "#62B6FF"),
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = seq_along(levels(factor(df$ID, levels=unique(df$ID)))),
    labels = levels(factor(df$ID, levels=unique(df$ID))),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  
  #
  labs(x = "ID", y = "RWAS z-score") +
  theme_minimal(base_size = 12) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
    axis.ticks.x = element_line(color = "black", linewidth = 0.5),
    axis.ticks.y = element_line(color = "black", linewidth = 0.5),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.title = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

##
dir.create("/data1/gy/ATAC_for_review/FigureS21C/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS21C/output")
ggsave(p, filename="RWAS.27OCRs.fdr0.1.sig.result.cardia_vs_noncardia.lollipop_plot.pdf",width=12,height=7) ##FigureS21C
q()
