# 29_contacts/section_29z21_zic_map.R
# Are the contacts stronger or weaker specifically where repressive marks increase?
# Unit    one genomic position, library or contact cluster from the exploratory Zic comparison
# Inputs  29z20 zic_map.rds with every coordinate, estimate, interval and track height
# Outputs 29_contacts/figures/zic_map.pdf, zic_map.png and zic_map.svg
# Working directory research/R
# Rscript 29_contacts/section_29z21_zic_map.R

library(data.table)
setDTthreads(1L)
map <- readRDS("29_contacts/tables/zic_map.rds")
out <- "29_contacts/figures"
dir.create(out,showWarnings=FALSE)
ink <- "#17293B"
quiet <- "#46586C"
blue <- "#34679A"
copper <- "#BD5425"
color <- c(ctrl="#117075",mut="#9B355C")
width <- 13.8
height <- 10.4

# 29z21.1  Use the same horizontal genomic scale in every upper panel ----
# The two Zic genes overlap. Arrowheads indicate transcriptional
# direction even where the 5 kb contact bin cannot separate their TSSs.
strip <- function(y,height,limits,label,ticks=NULL,bands=TRUE) {
  par(fig=c(.158,.976,y,y+height),mar=rep(0,4),new=TRUE)
  plot.new()
  plot.window(xlim=map$x,ylim=limits,xaxs="i",yaxs="i")
  if (bands) {
    rect(map$bands$left,limits[1],map$bands$right,limits[2],col="#E8F0F7",border=NA)
    rect(map$gold$left,limits[1],map$gold$right,limits[2],col="#FDDBB8",border=NA)
  }
  if (length(ticks)) axis(2,at=ticks,las=1,line=-.4,tick=FALSE,col.axis=quiet,cex.axis=.87)
  text(map$x[1]-.082,mean(limits),label,adj=c(1,.5),xpd=NA,cex=.98,col=ink)
}
draw_genes <- function() {
  strip(.865,.047,c(0,1),"P7 promoter\ncontacts",bands=FALSE)
  p <- map$p7
  rect(p$pif_start/1e6,.03,p$pif_end/1e6,.28,col=ifelse(p$active,blue,"#94AEC9"),border=NA)
  text(map$bands$mid,.68,map$bands$label,col=blue,font=2,cex=.94)
  strip(.821,.040,c(-1,1),"Genes",bands=FALSE)
  g <- map$genes
  col <- ifelse(startsWith(g$name,"Zic"),ink,quiet)
  segments(g$from,-.36,g$to,-.36,lwd=1.45,col=col)
  for (i in seq_len(nrow(g))) {
    size <- sign(g$to[i]-g$from[i])*.008
    polygon(g$to[i]+c(0,-size,-size),c(-.36,-.61,-.11),col=col[i],border=NA)
  }
  nc <- g[!startsWith(name,"Zic")]
  text((nc$from+nc$to)/2,.50,nc$name,col=quiet,font=3,cex=.94)
  text(91.344,.50,"Zic1 / Zic4",col=ink,font=4,cex=.96)
  segments(91.365,-1,91.365,-.62,col=quiet,lty=3)
}

# 29z21.2  Show every Hi-C library before its group mean ----
draw_contact <- function() {
  hi <- max(6.2,map$contacts$level+.05,na.rm=TRUE)
  strip(.714,.099,c(-.04,hi),"Adult Hi-C\nlog₂(1 + O/E)",c(0,2,4,6))
  for (group in names(color)) {
    x <- map$contacts[genotype==group]
    for (id in unique(x$sample)) {
      v <- x[sample==id]
      lines(v$mb,v$level,col=adjustcolor(color[group],.42),lwd=.65)
    }
    means <- map$mean_tracks[genotype==group]
    lines(means$mb,means$level,col=color[group],lwd=1.65)
  }
  legend(90.89,hi,legend=c("Control","Mutant"),col=color,lwd=1.6,bty="n",horiz=TRUE,
         cex=.92,text.col=ink,seg.len=1.4)
  segments(91.365,0,91.365,.45*hi,lty=3,col=quiet)
  text(91.36,.71*hi,"Promoter\nviewpoint",col=quiet,cex=.84)
}

# 29z21.3  Preserve all gaps when filling the signed signal ----
# A continuous polygon crossing a masked interval could make a
# missing region look like an observed return to baseline.
draw_signal <- function(i) {
  strip(.643-(i-1)*.066,.058,map$ranges[[i]],map$labels[i],map$ticks[[i]])
  d <- map$panel[mark==map$tracks[i]]
  runs <- split(which(is.finite(d$display_value)),cumsum(!is.finite(d$display_value))[is.finite(d$display_value)])
  for (indices in runs) {
    x <- d$mb[indices]
    v <- d$display_value[indices]
    for (positive in c(FALSE,TRUE)) {
      y <- if (positive) pmax(v,0) else pmin(v,0)
      col <- if (positive) copper else color["ctrl"]
      polygon(c(x,rev(x)),c(y,rep(0,length(y))),col=adjustcolor(col,.70),border=NA)
      lines(x,y,col=col,lwd=.78)
    }
  }
  abline(h=0,col="#758699",lwd=.7)
  if (i==5) {
    axis(1,at=seq(90.7,92,.1),tcl=-.22,mgp=c(1,.36,0),col=NA,col.ticks=quiet,cex.axis=.88)
    mtext("Chromosome 9 position (Mb, mm10)",side=1,line=1.65,adj=0,col=quiet,cex=.89)
    mtext("Adult change     Mutant minus control     Histone marks and RING1B in log₂(1 + signal)",
          side=1,line=1.65,adj=1,col=quiet,cex=.89)
  }
}

# 29z21.4  Compare the paired ratios and single-contact intervals ----
draw_summary <- function() {
  par(fig=c(.091,.454,.108,.248),mar=rep(0,4),new=TRUE)
  plot.new()
  d <- map$choices
  g <- map$means
  ylim <- range(d$preference)
  plot.window(xlim=c(-.5,4),ylim=ylim+c(-.1,.1)*diff(ylim),xaxs="i",yaxs="i")
  abline(h=seq(0,1,.25),col="#DAE4ED")
  abline(h=0,col=quiet)
  axis(1,at=c(0,1,2.5,3.5),labels=rep(c("Control","Mutant"),2),col=quiet,cex.axis=.92,tcl=-.25,mgp=c(1,.45,0))
  axis(2,at=seq(0,1,.25),las=1,cex.axis=.92,tcl=-.25,col=quiet,mgp=c(1,.6,0))
  mtext("log₂(90.70 / 91.96 Mb)",side=2,line=4.3,cex=.95)
  segments(g$x-.21,g$preference,g$x+.21,g$preference,col=color[g$genotype],lwd=2)
  points(d$draw_x,d$preference,pch=21,col="white",bg=color[d$genotype],cex=1.18,lwd=.8)
  age_shift <- c(map$primary$early_effect,map$primary$adult_effect)
  mtext(sprintf("%s    Δ %+.2f",c("P13","Adult"),age_shift),at=c(.5,3),side=3,line=.5,col=quiet,cex=.95)
  mtext("Contact ratio for the outer highlighted regions",side=3,line=2.5,adj=0,font=2,cex=1.19)

  par(fig=c(.624,.965,.108,.248),mar=rep(0,4),new=TRUE)
  plot.new()
  v <- map$points
  y <- rev(seq_len(nrow(v))-1)
  plot.window(xlim=c(-3.35,.8),ylim=c(-.65,7.65),xaxs="i",yaxs="i")
  cols <- ifelse(v$selected,blue,ink)
  abline(v=0,col=quiet,lwd=1.1)
  segments(v$low,y,v$high,y,col=cols,lwd=1.6)
  segments(v$low,y-.15,v$low,y+.15,col=cols)
  segments(v$high,y-.15,v$high,y+.15,col=cols)
  points(v$effect,y,pch=16,cex=1.02,col=cols)
  axis(2,at=y,labels=sprintf("%.3f",v$mb),las=1,cex.axis=.82,tcl=-.24,col=quiet)
  axis(1,at=seq(-3,.5,.5),cex.axis=.85,tcl=-.24,col=quiet,mgp=c(1,.43,0))
  mtext("Partner (Mb)",side=2,line=5.1,cex=.93)
  mtext("Δ log₂(observed / expected)",side=1,line=1.55,cex=.94)
  mtext("Adult contacts from the Zic promoters",side=3,line=2.5,adj=0,font=2,cex=1.19)
}
draw_map <- function() {
  par(mar=rep(0,4),family="DejaVu Sans",col=ink,col.axis=ink,col.lab=ink,fg=ink,bg="white")
  plot.new()
  plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
  text(.025,.971,"Contacts change unevenly across the Zic1–Zic4 locus",adj=0,font=2,cex=1.82)
  text(.026,.936,"Mouse cerebellum     |     P7 contact regions in blue     |     New H3K27me3 peaks inside Gm29478 in gold",
       adj=0,col=quiet,cex=1.08)
  text(.028,.042,"Hi-C     Three libraries per age and genotype. Profiles average three adjacent 5 kb positions. The right panel shows pointwise 95% Welch intervals.",
       adj=0,cex=.89,col=quiet)
  text(.028,.019,"Chromatin     Mean log signals in 1 kb tiles. Modified CG combines 5mCG and 5hmCG at shared sites in 5 kb windows, in percentage points. Gaps mark missing values.",
       adj=0,cex=.89,col=quiet)
  draw_genes()
  draw_contact()
  for (i in seq_along(map$tracks)) draw_signal(i)
  draw_summary()
}

# Run draw_map() in the interactive graphics device to inspect a panel.
base <- file.path(out,"zic_map")
grDevices::cairo_pdf(paste0(base,".pdf"),width=width,height=height,pointsize=10)
draw_map()
invisible(dev.off())
ragg::agg_png(paste0(base,".png"),width=width,height=height,units="in",res=180,pointsize=10)
draw_map()
invisible(dev.off())
svglite::svglite(paste0(base,".svg"),width=width,height=height,pointsize=10)
draw_map()
invisible(dev.off())
cat("Saved PDF, PNG and SVG files under",base,"\n")
