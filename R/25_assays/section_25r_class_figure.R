# 25_assays/section_25r_class_figure.R
# Across marks, what does quiet-based scaling change about the apparent loss?
# Unit: one within-collection pair. Black bars summarize supported pairs.
# Inputs: 25g enrichment flags and the 25h paired estimates.
# Outputs: tables/plots/ points, mean bars and excluded values, and
# figures/class_shares.* with the earlier and revised overlay versions.
# Working directory: research/R
# Rscript 25_assays/section_25r_class_figure.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("25_assays/excess_share.R")
source("shared/precision.R")
tab <- assay_root
out <- file.path(tab,"plots")
fig <- assay_figures
dir.create(out,showWarnings=FALSE)
dir.create(file.path(fig,"historical"),showWarnings=FALSE,recursive=TRUE)
pairs <- fread(file.path(tab,"pairs/pair_table.tsv"))[route=="pairs"]
flags <- fread(file.path(tab,"excess/snr_diagnostic.tsv"))[unit_type=="pair"]
flags[,assay:=sub("[|].*","",assay)]
labels <- c(quiet_inter="Quiet, intergenic",quiet_genic="Quiet, genic",flank="Flank to 5 kb",
  ub_other="Other ub",active="Active",bivalent="Bivalent",me3_only="H3K27me3 only",
  ov_up="ub up",ov_down="ub down",hox="Hox")
titles <- c(H2AK119ub_adult_reference="Adult H2AK119ub\n6 pairs",H2AK119ub_P12="P12 H2AK119ub\n4 pairs",
            RING1B_adult="Adult RING1B\n3 primary pairs",H3K27me3_adult="Adult H3K27me3\n4 pairs",
            H3K27me3_P12="P12 H3K27me3\n4 pairs")
blue <- "#2169A7"

# 25r.1  Rebuild the raw and adjusted rows, including missing markers ----
# The historical scatter plot read five-digit displayed values. For the
# current overlay numerator instead use full precision and only readable
# bins. A below-threshold class in any pair suppresses its summary bar.
class_points <- function(version) {
  release_id <- if (version=="readable") "readable" else "reported"
  d <- copy(pairs[release==release_id])
  raw <- names(labels)
  adjusted <- paste0("adj_",raw[-(1:3)])
  if (version!="readable") d <- displayed(d,c(raw,adjusted),5L)
  p <- melt(d,id.vars=c("assay","unit","primary"),measure.vars=c(raw,adjusted),
            variable.name="quantity",variable.factor=FALSE)
  p[,scale:=ifelse(startsWith(quantity,"adj_"),"adjusted","raw")]
  p[,group:=sub("^adj_","",quantity)]
  p[,conditional:=FALSE]
  for (k in names(titles)) {
    assessed <- flags[release==release_id & assay==k]
    if (version=="readable" && k=="RING1B_adult") assessed <- assessed[startsWith(unit,"260810")]
    for (name in raw[4:9]) {
      unstable <- any(assessed[[paste0("unstable_",name)]])
      p[assay==k & scale=="adjusted" & group==name,conditional:=unstable]
    }
  }
  p[,status:=fcase(!is.finite(value),"missing",conditional,"low enrichment",
                   !primary & version!="pooled","earlier preparation",default="included")]
  p[,shown:=is.finite(value)]
  p[,position:=match(group,raw)-ifelse(scale=="adjusted",3L,0L)]
  p[shown==TRUE,offset:=if (.N>1L) seq(-.13,.13,length.out=.N) else 0,by=.(assay,quantity)]
  p[,x:=position+offset]
  p
}
versions <- c("readable","recorded","pooled")
points <- rbindlist(setNames(lapply(versions,class_points),versions),idcol="version")
bars <- points[status=="included",.(estimate=mean(value),n=.N),
               by=.(version,assay,scale,group,position)]
print(bars[assay=="RING1B_adult" & group %in% c("ov_up","hox")])
write_precise(points,file.path(out,"class_points.tsv"))
write_precise(bars,file.path(out,"class_means.tsv"))

# 25r.2  Display every eligible pair at its own signed value ----
# An open blue point identifies the earlier 260430 RING1B preparation.
# Unsupported values are retained in the tables so that the reason for
# a missing marker can be inspected before changing the cutoff.
draw_row <- function(version_name,type,titles) {
  z <- points[version==version_name & scale==type & shown==TRUE]
  m <- bars[version==version_name & scale==type]
  z[,panel:=factor(assay,levels=names(titles),labels=titles)]
  m[,panel:=factor(assay,levels=names(titles),labels=titles)]
  raw <- type=="raw"
  xl <- if(raw) labels else labels[-(1:3)]
  limits <- if(raw) c(-1.35,1.15) else c(-1.5,1.8)
  stopifnot(all(z$value>=limits[1] & z$value<=limits[2]))
  title <- if (raw) "Log2 mutant / control share" else "Log2 excess ratio relative to quiet"
  ggplot(z,aes(x,value))+
    geom_hline(yintercept=0,color="grey58",linewidth=.4)+
    geom_vline(xintercept=if(raw)7.5 else 4.5,color="grey55",linetype=3)+
    geom_point(aes(color=status,fill=status),shape=21,stroke=.55,size=2)+
    geom_segment(data=m,aes(x=position-.30,xend=position+.30,y=estimate,yend=estimate),
                 inherit.aes=FALSE,linewidth=.7,lineend="butt",color="#1E2936")+
    scale_fill_manual(values=c(included=blue,"earlier preparation"="white","low enrichment"="white"))+
    scale_color_manual(values=c(included=blue,"earlier preparation"=blue,"low enrichment"="#92979E"))+
    scale_x_continuous(breaks=seq_along(xl),labels=unname(xl),limits=c(.4,length(xl)+.6))+
    coord_cartesian(ylim=limits,expand=FALSE)+
    facet_wrap(~panel,nrow=1)+labs(x=NULL,y=title)+
    theme_minimal(base_size=10)+theme(legend.position="none",panel.grid.minor=element_blank(),
      panel.grid.major.x=element_blank(),axis.text.x=element_text(angle=58,hjust=1,size=8),
      strip.text=if (raw) element_text(face="bold",size=10) else element_blank(),
      panel.spacing=grid::unit(12,"pt"))
}
for (version_name in versions) {
  heading <- titles
  pooled <- version_name=="pooled"
  if (pooled) heading["RING1B_adult"] <- "Adult RING1B\n4 pairs, two dates"
  first <- draw_row(version_name,"raw",heading)
  second <- draw_row(version_name,"adjusted",heading)
  title <- switch(version_name,readable="Class shares with readable peak numerators",
    recorded="Class shares under the original overlay convention",
    pooled="Historical sensitivity including both RING1B dates in the mean")
  qualifier <- if (pooled) "The RING1B mean includes both preparation dates." else
    "Open blue circles show the 260430 RING1B pair excluded from the mean."
  figure <- first/second + plot_annotation(title=title,
    subtitle=paste("Each dot is a numbered pair. The black bar is the mean.",qualifier),
    caption=paste("An open grey dot marks a class with low control enrichment in another pair.",
                  "Pairs below 1.5-fold territory enrichment have no adjusted value."),
    theme=theme(plot.title=element_text(size=15,face="bold"),plot.subtitle=element_text(size=10),
                plot.caption=element_text(size=9,hjust=0),plot.margin=margin(10,12,10,12)))
  name <- if(version_name=="readable") "class_shares" else paste0("historical/class_shares_",version_name)
  ggsave(file.path(fig,paste0(name,".pdf")),figure,width=14,height=7.5,device=cairo_pdf)
  ggsave(file.path(fig,paste0(name,".png")),figure,width=14,height=7.5,dpi=160)
}
cat("Saved every point and bar in",out,"and figures in",fig,"\n")
