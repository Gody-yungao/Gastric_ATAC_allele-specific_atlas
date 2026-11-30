########################
#######FigureS20C#######
########################
conda activate R_base
R
setwd("/data1/gy/ATACseq_RWAS/RWAS_CHN100K/garfield/garfield_enrichment_result")
library(openxlsx)
library(dplyr)
data=read.delim("garfield_enrichment_result.combined.for_forestplot.txt")
data$`OR(95%CI)`=paste0(data$OR," (",data$CI95_lower,"-",data$CI95_upper,")")
##
data= data %>%
  mutate(id = factor(letters[1:nrow(data)]))

##
library(ggplot2)
p1=ggplot(data, aes(x = log2(OR), y = rev(id))) +  
        geom_point(aes(color = Annotation), size = 3) +
        geom_errorbarh(aes(xmin = log2(CI95_lower), xmax = log2(CI95_upper), color = Annotation), height = 0.2) +
        scale_color_manual(values = "#DD3497")+
        labs(title = "",  
             x = "OR",  
             y = "") +  
        scale_x_continuous(breaks = c(0, 1, 2, 3, 4, 5),
                           labels = c("1", "2", "4", "8", "16", "32"),
                           limits = c(-1, NA),
                           expand = c(0, 0)) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) + 
        theme_minimal() +  
        theme(legend.position = "none",
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              axis.line = element_line(colour = "black"),
              axis.ticks.length = unit(0.25, "cm"),
              axis.ticks.x = element_line(size = 0.3),
              axis.ticks.y = element_blank(),
              axis.text.y = element_blank(),
              axis.title.y = element_blank(),
              axis.line.y = element_blank())

##
p2 <- ggplot(data,aes(x=1,y=rev(id)))+
  geom_text(aes(label=PThresh),hjust=0.5,size=3)+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title.y = element_blank(),
        panel.grid = element_blank(),
        panel.background = element_blank(),
        plot.margin = unit(rep(0,4),"cm")
        )+
  labs(x="PThresh")+
  scale_x_discrete(position = "top")+
  theme(axis.title.x = element_text(hjust = 0.5))

##
p3 <- ggplot(data,aes(x=1,y=rev(id)))+
  geom_text(aes(label=`OR(95%CI)`),hjust=0.5,size=3)+
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title.y = element_blank(),
        panel.grid = element_blank(),
        panel.background = element_blank(),
        plot.margin = unit(rep(0,4),"cm")
        )+
  labs(x="OR(95%CI)")+
  scale_x_discrete(position = "top")+
  theme(axis.title.x = element_text(hjust = 0.5))

###
dir.create("/data1/gy/ATAC_for_review/FigureS20C/output", recursive=T)
setwd("/data1/gy/ATAC_for_review/FigureS20C/output")
library(patchwork)
p=p2+p3+p1+plot_layout(widths = c(0.1,0.1,0.3))
ggsave(p,filename="garfield_enrichment_result.combined.forestplot.pdf",width=7,height=4) ##FigureS20C
q()
