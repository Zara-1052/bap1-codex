# 39_trans/section_39u1_network_figures.R
# Which anchors account for the adult RING1B contact pattern in Figure 7H?
# Unit  one selected central pixel, plus each endpoint's peak-averaged fold change
# Inputs  39r4 full-depth pairs and 39r1 three-pair differential peak labels
# Outputs  39_trans/tables/{chords.tsv.gz,sectors.tsv,arcs.tsv},
#          39_trans/figures/ring_{q_file,installed,single,actual_grid}.pdf
# Working directory  research/R. Rscript 39_trans/section_39u1_network_figures.R

source("39_trans/maps.R")
suppressPackageStartupMessages(library(RColorBrewer))
pairs <- fread(file.path(out,"ring_pairs.tsv.gz"))
sites <- fread(file.path(out,"anchor_states.tsv.gz"))
figures <- "39_trans/figures"
dir.create(figures,showWarnings=FALSE)
versions <- c(q_file="Earlier inverse weights",installed="Released depth match",
                single="Single addition to the test count",actual_grid="Enumerated cis pairs")
gap <- 1.2*pi/180
extra <- 6L
# The supplied figure used NumPy 1.26's ordering of equal magnitudes.
# Request only the tie order from that numeric library. In an ordinary
# R-only session, keep tied rows in input order and identify the change.
sort_python <- Sys.getenv("HIC_SORT_PYTHON","/home/ubuntu/miniconda3/envs/cooltools/bin/python")
draw_order <- function(magnitude) {
    if (!file.exists(sort_python)) {
        message("Equal-width chords will retain input order. Colors and endpoints are unchanged.")
        return(rank(magnitude,ties.method="first"))
    }
    command <- "import numpy as np,sys; print(*np.argsort(np.loadtxt(sys.stdin),kind='quicksort'))"
    result <- system2(sort_python,c("-B","-c",shQuote(command)),
                      input=sprintf("%.17g",magnitude),stdout=TRUE)
    order <- scan(text=result,what=integer(),quiet=TRUE)+1L
    stopifnot(identical(sort(order),seq_along(magnitude)),all(diff(magnitude[order])>=0))
    match(seq_along(magnitude),order)
}
palette_value <- function(value,span,name) {
    # The lab used a 256-entry linear interpolation of reversed Brewer
    # colors. Keep the same intervals for both the edges and the legend.
    ramp <- rev(brewer.pal(11L,name))
    p <- pmax(0,pmin(1,(value+span)/(2*span)))
    index <- pmin(255,floor(p*256))
    colors <- colorRamp(ramp)(index/255)
    color <- rep("#cccccc",length(value))
    keep <- is.finite(p)
    color[keep] <- rgb(round(colors[keep,1L]),round(colors[keep,2L]),round(colors[keep,3L]),maxColorValue=255)
    tolower(color)
}

# 39u1.1  Give each observed anchor a fixed floor plus its contact degree -
# The six added units keep isolated anchors visible. This means angular
# width is not proportional to the number of contacts alone. Preserve
# the contact-only width separately to show the size of this difference.
layout_network <- function(d) {
    x <- copy(d)[order(position)]
    x[, row := seq_len(.N)]
    ends <- rbind(x[,.(row,side=1L,id=bin1,partner=bin2)],
                  x[,.(row,side=2L,id=bin2,partner=bin1)])
    node <- ends[,.(degree=.N),by=id]
    node[, `:=`(chrom=sites$chrom[id+1L],mid=sites$mid[id+1L],
                fold=sites$ring_printed[id+1L],bed=sites$ring_bed[id+1L])]
    node[, chromosome := match(chrom,autosomes)]
    setorder(node,chromosome,mid)
    length_available <- 2*pi-gap*uniqueN(node$chrom)
    node[, `:=`(width=(degree+extra)/sum(degree+extra)*length_available,
                contact_only=degree/sum(degree)*length_available)]
    node[, right := cumsum(width)+gap*(rleid(chrom)-1L)]
    node[, `:=`(left=right-width,center=right-width/2,color=palette_value(fold,.6,"PuOr"))]
    stopifnot(sum(node$degree)==2*nrow(x),abs(tail(node$right,1L)+gap-2*pi)<1e-12)
    arcs <- node[,.(left=min(left),right=max(right),center=(min(left)+max(right))/2),by=chrom]

    # 39u1.2  Spread contacts in order of the partner's angular position -
    ends[, opposite := node$center[match(partner,node$id)]]
    ends[, `:=`(start=node$left[match(id,node$id)],width=node$width[match(id,node$id)])]
    setorder(ends,id,opposite,row)
    ends[, angle := start+width*(.14+.72*(seq_len(.N)-.5)/.N),by=id]
    for (side_id in 1:2) {
        assigned <- ends[side==side_id][order(row)]
        stopifnot(identical(assigned$row,x$row))
        set(x,j=paste0("x",side_id),value=cos(assigned$angle))
        set(x,j=paste0("y",side_id),value=sin(assigned$angle))
    }
    x[, `:=`(cx=.18*(x1+x2),cy=.18*(y1+y2),color=palette_value(log2,2,"RdBu"),
                width=.4+1.5*abs(log2)/2,opacity=.3+.55*abs(log2)/2)]
    setorder(x,row)
    x[, order := draw_order(abs(log2))]
    list(points=x,anchors=node,groups=arcs)
}
drawings <- lapply(names(versions),function(rule) {
    layout_network(pairs[age=="adult" & policy==rule & valid==TRUE])
})
names(drawings) <- names(versions)
anchors <- rbindlist(lapply(drawings,"[[","anchors"),idcol="policy")
print(anchors[,.(anchors=.N,maximum_degree=max(degree),
       biggest_width_shift_degrees=max(abs(width-contact_only))*180/pi),by=policy])
write_precise(anchors,file.path(out,"sectors.tsv"))
write_precise(rbindlist(lapply(drawings,"[[","points")),file.path(out,"chords.tsv.gz"))
write_precise(rbindlist(lapply(drawings,"[[","groups"),idcol="policy"),file.path(out,"arcs.tsv"))

# 39u1.3  Draw the weakest contacts first ---------------------------------
# Color indicates relative observed-to-expected change on the log2 scale.
# A connection denotes inclusion in the selected union, regardless of
# whether either genotype shows a significant differential contact.
draw_network <- function(d,title,path) {
    x <- d$points[order(order)]
    a <- d$anchors
    groups <- d$groups
    grDevices::cairo_pdf(path,width=9.55,height=8.4,family="DejaVu Sans")
    on.exit(dev.off())
    par(mar=c(.3,.2,.3,.2),xaxs="i",yaxs="i")
    plot.new()
    plot.window(c(-1.31,1.62),c(-1.39,1.52),asp=1)
    ink <- "#203546"
    text(-1.24,1.44,title,adj=0,cex=1.2,font=2,col=ink)
    subtitle <- sprintf("%s RING1B pairs     %s weaker     %s stronger",nrow(x),sum(x$log2<0),sum(x$log2>0))
    text(-1.24,1.335,subtitle,adj=0,cex=.9,col=ink)
    t <- seq(0,1,length.out=90L)
    for (i in seq_len(nrow(x))) {
        xc <- (1-t)^2*x$x1[i]+2*t*(1-t)*x$cx[i]+t^2*x$x2[i]
        yc <- (1-t)^2*x$y1[i]+2*t*(1-t)*x$cy[i]+t^2*x$y2[i]
        lines(xc,yc,col=adjustcolor(x$color[i],alpha.f=x$opacity[i]),lwd=x$width[i]*4/3)
    }
    for (i in seq_len(nrow(a))) {
        angle <- seq(a$left[i],a$right[i],length.out=30L)
        xx <- cos(angle)
        yy <- sin(angle)
        polygon(c(1.085*xx,1.015*rev(xx)),c(1.085*yy,1.015*rev(yy)),
                col=a$color[i],border="white",lwd=.4)
    }
    for (i in seq_len(nrow(groups))) {
        angle <- seq(groups$left[i],groups$right[i],length.out=80L)
        lines(1.11*cos(angle),1.11*sin(angle),lwd=2.2,col=ink,lend=1)
        center <- groups$center[i]
        text(1.175*cos(center),1.175*sin(center),sub("chr","",groups$chrom[i]),cex=.73,col=ink)
    }
    key <- function(y,limit,palette,title) {
        values <- seq(-limit,limit,length.out=128L)
        yy <- seq(y,y+.64,length.out=129L)
        rect(1.25,head(yy,-1L),1.31,tail(yy,-1L),col=palette_value(values,limit,palette),border=NA)
        text(1.36,y+c(0,.32,.64),c(paste0("−",limit),"0",paste0("+",limit)),adj=0,cex=.72,col=ink)
        text(1.25,y+.77,title,adj=0,cex=.77,font=2,col=ink)
    }
    key(.2,2,"RdBu","Contact")
    key(-.86,.6,"PuOr","RING1B")
    text(-1.24,-1.275,"Lines show log₂ contact change. The outer band shows mean RING1B log₂ fold change.",adj=0,cex=.73,col=ink)
    text(-1.24,-1.36,"Both are mutant over control. Sector width scales with degree plus six.",adj=0,cex=.73,col=ink)
}
for (name in names(drawings)) {
    file <- file.path(figures,paste0("ring_",name,".pdf"))
    draw_network(drawings[[name]],versions[[name]],file)
    cat("Saved",file,"\n")
}
