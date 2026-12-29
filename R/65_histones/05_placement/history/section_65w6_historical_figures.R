# 65_histones/05_placement/history/section_65w6_historical_figures.R
# Historical diagnosis only. What do the archived colours and stars display?
# Unit    One ordered pair of differential sets.
# Input   65w5 reconstructed display rows, keeping all diagonal cells.
# Outputs 65_histones/05_placement/history/*_historical.pdf.
# From research/R in cleave run
# Rscript 65_histones/05_placement/history/section_65w6_historical_figures.R

suppressPackageStartupMessages(library(ggplot2))
out <- "65_histones/05_placement/history"
values <- read.delim(file.path(out,"spatial_display.tsv"))

# The historical odds are based on clipped base coverage. The symbols
# came from the distinct interval count test with invalid placement.
# Reproduce their original units, order and colour limits with a warning.
for (key in unique(paste(values$study,values$geometry,sep="_"))) {
  d <- values[paste(values$study,values$geometry,sep="_")==key,]
  study <- switch(d$study[1],adult="Adult cross-mark comparison",
      S1G_candidate="Developmental and genotype H2AK119ub",H2AZ="H2A.Z and H2AK119ub")
  shape <- if (d$geometry[1]=="fullpeak") "full peaks" else "summits"
  order <- unique(d$query)
  d$query <- factor(d$query,rev(order))
  d$target <- factor(d$target,order)
  limit <- unique(d$limit)
  size <- if (length(order)>8) 12.8 else 8.8
  stopifnot(nrow(d)==length(order)^2L,length(limit)==1L)
  image <- ggplot(d,aes(target,query,fill=display_value))+
    geom_tile(colour="grey90",linewidth=.3)+geom_text(aes(label=label),size=if (size>10) 2.35 else 3)+
    scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,limits=c(-limit,limit))+
    labs(title=paste(study,shape,sep="   /   "),
       subtitle="Historical error. The placement test used chromosome prefixes. Disregard all stars.",
       x="Target set",y="Query set",fill="log₂ OR",
       caption="Colour measures base-pair odds. Symbols mark the historical BH-adjusted count tests (* 0.05, ** 0.01, *** 0.001).")+
    theme_minimal(base_size=10)+theme(axis.text.x=element_text(angle=45,hjust=1),
       plot.title=element_text(face="bold",size=14),plot.subtitle=element_text(colour="#A33022"),
       plot.caption=element_text(hjust=0),plot.margin=margin(12,14,12,12))
  path <- file.path(out,paste0(key,"_historical.pdf"))
  ggsave(path,image,width=size,height=size-.6,device=cairo_pdf,bg="white")
  cat("Saved",nrow(d),"archived labels in",path,"\n")
}
