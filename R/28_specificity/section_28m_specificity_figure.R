# 28_specificity/section_28m_specificity_figure.R
# How much of the adult H2AK119ub response at control H3K27me3
# domains survives a change of reference or a held-out date split?
# Unit: a selected tail, Hox cluster, density stratum or 1 Mb window.
# Inputs: 28b Hox effects, 28g split summaries, 28i density estimates
# and the independently reconstructed 26c–d megabase maps.
# Outputs: figures/specific_losses.pdf and .png, comparison figures
# under figures/alternatives/, and tables/plots/ for each panel.
# Working directory: research/R
# Rscript 28_specificity/section_28m_specificity_figure.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
root <- peak_result_dir("28_specificity","tables")
out <- file.path(root,"plots")
maps <- "26_background/tables/maps"
fig <- peak_result_dir("28_specificity","figures")
dir.create(out,showWarnings=FALSE)
dir.create(file.path(fig,"alternatives"),recursive=TRUE,showWarnings=FALSE)
dates <- c("2023-09-27","2024-01-03","2024-07-25","2025-05-14")
version <- data.table(name=c("corrected","historical","mask_only","fixed","initial"),
     release=c("corrected","local","corrected","fixed","local"),
     width=c("corrected_true_bp",rep("original_nominal_bp",4)),
     description=c("Chromosome-bounded mask, new draws and measured quiet widths",
         "Historical mask, original draws and nominal quiet widths",
         "Chromosome-bounded mask, new draws and nominal quiet widths",
         "Chromosome-bounded mask, original draws and nominal quiet widths",
         "First comparison before excluding quiet windows touching tested H2AK119ub peaks"))
blue <- "#206EAD"
orange <- "#C85818"
green <- "#008373"
gray <- "#586373"
refs <- c("q01","local250")
tail_key <- c(domain="Domains",quiet="Quiet, matched counts",noise="Binomial")
hox_key <- c(q01="Global",local1000="Local ±1 Mb",local250="Local ±250 kb")

# 28m.1  Test reproducibility in the quiet reference itself ----
# Average the first and last two dates within windows having at least
# 200 kb of quiet genome. For comparisons with H3K27me1 and H3K27ac,
# require all three maps to be complete. This panel uses the independent
# chromosome-specific masks from chapter 26 in all four releases.
by_date <- fread(file.path(maps,"regional_maps_1mb_by_date.tsv.gz"),colClasses=list(character="date"))
selected <- by_date[mark=="H2AK119ubLate" & quiet_bp>=200000L]
stopifnot(!anyDuplicated(selected,by=c("chrom","mb","date")))
regional <- dcast(selected,chrom+mb~date,value.var="lr")
regional[,first:=rowMeans(.SD),.SDcols=dates[1:2]]
regional[,last:=rowMeans(.SD),.SDcols=dates[3:4]]
stopifnot(!anyNA(regional))
regional[,visible:=abs(first)<=1.6 & abs(last)<=1.6]
means <- fread(file.path(maps,"regional_maps_1mb_mean.tsv.gz"),na.strings=c("","NA"))
shared <- means[complete.cases(H2AK119ubLate,H3K27me1Late,H3K27acLate)]
stats <- data.table(pair=c("date halves","H3K27me1","H3K27ac"),n=c(nrow(regional),rep(nrow(shared),2)),
     r=c(cor(regional$first,regional$last),cor(shared$H2AK119ubLate,shared$H3K27me1Late),
         cor(shared$H2AK119ubLate,shared$H3K27acLate)))
print(stats)
cat(sum(!regional$visible),"points outside the original plotting range\n")
write_precise(regional,file.path(out,"F_split.tsv"))
write_precise(shared,file.path(out,"F_shared.tsv"))
write_precise(stats,file.path(out,"F_correlations.tsv"))

# 28m.2  Show the domain and reference changes on a common scale ----
# Keep the four-decimal input to the historical A and B panels.
# In all versions, only the domain carries a six-split range here.
# In D and E the 20-window rule can leave fewer than six supported
# splits. The plotted range and mean then use only those that remain.
style <- theme_minimal(base_size=10)+theme(panel.grid.minor=element_blank(),
  panel.grid.major.x=element_blank(),plot.title=element_text(face="bold",size=11),
  axis.title=element_text(size=9.5),legend.title=element_blank(),legend.position="bottom",
  legend.text=element_text(size=8.5),legend.key.width=grid::unit(12,"pt"))
tail_panel <- function(data,title) {
  ggplot(data,aes(x,held,colour=series,shape=series))+
    geom_hline(yintercept=0,linewidth=.35,colour=gray)+
    geom_linerange(data=data[series=="domain"],aes(ymin=low,ymax=high),linewidth=.55)+
    geom_point(size=2.4)+
    scale_y_continuous(limits=c(-1.1,1.1),breaks=seq(-1,1,.5))+
    scale_colour_manual(values=c(domain=blue,quiet=orange,noise=gray),breaks=names(tail_key),labels=tail_key)+
    scale_shape_manual(values=c(domain=16,quiet=15,noise=4),breaks=names(tail_key),labels=tail_key)+
    scale_x_continuous(breaks=0:2,labels=c("5%","10%","20%"),limits=c(-.5,2.5))+
    labs(title=title,x="Tail selected on two dates",y="Held-out excess (log2)")+style
}
density_panel <- function(data,title) {
  ggplot(data,aes(x,held,colour=set,shape=set))+
    geom_hline(yintercept=0,linewidth=.35,colour=gray)+
    geom_linerange(aes(ymin=held_min,ymax=held_max),linewidth=.55)+
    geom_line(linewidth=.6)+geom_point(size=2.1)+
    scale_x_continuous(breaks=1:10)+
    scale_colour_manual(values=setNames(c(blue,orange,green),names(density_key)),breaks=names(density_key),
                        labels=density_key)+
    scale_shape_manual(values=setNames(c(16,15,17),names(density_key)),breaks=names(density_key),labels=density_key)+
    labs(title=title,x="Control density decile on the selection dates",y="Held-out excess (log2)")+style
}
annotation <- sprintf("Date halves    r = %.2f   (n = %d)\nH3K27me1      r = %.2f\nH3K27ac        r = %.2f",
                      stats$r[1L],stats$n[1L],stats$r[2L],stats$r[3L])
map_panel <- ggplot(regional,aes(first,last))+geom_abline(slope=1,intercept=0,colour=gray,linewidth=.45)+
    geom_point(size=.65,alpha=.35,colour=blue)+coord_cartesian(xlim=c(-1.6,1.6),ylim=c(-1.6,1.6),expand=FALSE)+
    annotate("text",x=-1.52,y=1.52,hjust=0,vjust=1,label=annotation,size=2.8)+
    labs(title="F   Quiet DNA in 1 Mb windows",x="Sep 2023 and Jan 2024 (log2 share ratio)",
         y="Jul 2024 and May 2025 (log2 share ratio)")+style

for (i in seq_len(nrow(version))) {
  release <- version$release[i]
  label <- version$name[i]
  width <- version$width[i]
  folder <- file.path(root,release)
  plot_dir <- file.path(out,label)
  dir.create(plot_dir,showWarnings=FALSE)
  rows <- fread(file.path(folder,"summary/tails_summary.tsv"))
  tails <- rows[subset=="me3_all" & tmin==10 & rank=="raw" & ref %in% refs]
  if (label %in% c("historical","initial")) {
    values <- c("held","held_min","held_max","quiet_held","binom_held")
    tails[,(values):=lapply(.SD,round,digits=4L),.SDcols=values]
  }
  tails[,x:=match(round(tail,2),c(.05,.1,.2))-1]
  points <- rbind(tails[,.(ref,direction,tail,x=x-.12,series="domain",held,low=held_min,high=held_max)],
                  tails[,.(ref,direction,tail,x=x+.12,series="quiet",held=quiet_held,low=NA_real_,high=NA_real_)],
                  tails[,.(ref,direction,tail,x,series="noise",held=binom_held,low=NA_real_,high=NA_real_)])
  stopifnot(nrow(points)==36L,!anyNA(points$held),all(abs(c(points$held,points$low,points$high))<=1.1,na.rm=TRUE))
  # 28m.2a  Which quiet-window definition was shown? ----
  # The early panels used all eligible windows. The new panels drop
  # those touching a tested ub peak, even an invariant one. The first
  # estimates were written to four decimal places before plotting.
  density_key <- if (label=="initial") {
    c(peaks="Domains",primary_all="Quiet, scaled",samewidth_all="Quiet, equal width")
  } else {
    c(peaks="Domains",primary_no_ub_peak="Quiet, scaled",samewidth_no_ub_peak="Quiet, equal width")
  }
  density <- fread(file.path(folder,"density/summary.tsv"))[
     set %in% names(density_key) & n>=20 & readable_bp_version==width]
  if (label=="initial") {
    formatted <- c("n","held","held_min","held_max")
    density[,(formatted):=lapply(.SD,function(x)as.numeric(sprintf("%.4f",x))),.SDcols=formatted]
  }
  density[,x:=decile+1L]
  cat(label,"density estimates grouped by contributing splits\n")
  print(density[,.N,by=supported_splits])
  write_precise(points,file.path(plot_dir,"AB_tails.tsv"))
  write_precise(density,file.path(plot_dir,"DE_density.tsv"))
  a <- tail_panel(points[ref=="q01"],"A   Global quiet reference")
  b <- tail_panel(points[ref=="local250"],"B   Local quiet reference (±250 kb)")
  d <- density_panel(density[ref=="q01"],"D   Control density, global reference")
  e <- density_panel(density[ref=="local250"],"E   Control density, local reference")

  # 28m.3  Keep each Hox cluster and date visible ----
  # At each cluster the three references are separated, with dates
  # ordered left to right within each reference. These are the original
  # Hox windows. The HoxB boundary sensitivity is reported separately.
  hox_release <- if (release=="fixed") "corrected" else release
  hox <- fread(file.path(root,hox_release,"hox_by_date.tsv"),colClasses=list(character="date"))
  y <- melt(hox[region=="me3_peak_bins"],id.vars=c("cluster","date"),
       measure.vars=paste0("excess_",names(hox_key)),variable.name="ref",variable.factor=FALSE)
  y[,ref:=sub("^excess_","",ref)]
  y[,x:=match(cluster,paste0("Hox",LETTERS[1:4]))-1+
      (match(ref,names(hox_key))-2)*.25+seq(-.06,.06,length.out=4L)[match(date,dates)]]
  stopifnot(nrow(y)==48L,!anyNA(y))
  write_precise(y,file.path(plot_dir,"C_hox.tsv"))
  cplot <- ggplot(y,aes(x,value,colour=ref))+geom_hline(yintercept=0,colour=gray,linewidth=.35)+
      geom_point(size=1.8)+scale_x_continuous(breaks=0:3,labels=paste0("Hox",LETTERS[1:4]))+
      scale_colour_manual(values=setNames(c("#114A80","#498DCC","#91BFE5"),names(hox_key)),
        breaks=names(hox_key),labels=hox_key)+
      labs(title="C   Hox clusters, H3K27me3 peak bins",x="Cluster and reference",
           y="Excess by date (log2)")+style

  quiet_note <- if (label=="initial") "D and E include quiet windows touching tested ub peaks." else
    "D and E exclude quiet windows touching tested ub peaks."
  chart <- (a+b+cplot)/(d+e+map_panel)+plot_annotation(
       title="Adult H2AK119ub at control H3K27me3 domains",
       subtitle=version$description[i],
       caption=paste("Excess compares mutant and control fragment shares with the quiet shift on the same date. T ≥ 10 in A, B, D and E.",
         "Bars span supported splits among six overlapping date splits. In D and E each contributing split requires at least 20 observations.",
         paste(quiet_note,"Panel F uses independent chromosome-specific masks."),
         sep="\n"),theme=theme(plot.title=element_text(face="bold",size=15),
                               plot.subtitle=element_text(size=11),plot.caption=element_text(size=9,hjust=0)))
  path <- if(label=="corrected")file.path(fig,"specific_losses") else file.path(fig,"alternatives",label)
  ggsave(paste0(path,".pdf"),chart,width=13.8,height=8.4,device=cairo_pdf)
  ggsave(paste0(path,".png"),chart,width=13.8,height=8.4,dpi=170)
  cat("Saved",path,"and data in",plot_dir,"\n")
}
