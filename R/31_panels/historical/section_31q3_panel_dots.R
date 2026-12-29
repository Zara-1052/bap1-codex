# 31_panels/historical/section_31q3_panel_dots.R
# Which visible effects change as the selected intervals and the null model change?
# Unit    one dot with the original label, denominator, color and decision
# Inputs  31q1 five versions of each overlap table
# Outputs 31_panels/historical/staging/ dots.tsv, legend.tsv and panels_*.pdf
# Working directory research/R
# Rscript 31_panels/historical/section_31q3_panel_dots.R
# Historical panels include errors documented in 31e and 31i.
# Read 31g–h for the within-assay replacement estimates.

library(data.table)
library(grid)
setDTthreads(1L)
source("shared/precision.R")
out <- "31_panels/historical/staging"
cells <- fread(file.path(out,"overlap_versions.tsv"))
stages <- c(dec19="December 19 archive",dec20_spatial="December 20 revised spatial test",
            dec20_shuffle="December 20 label test using annotation intervals",
            full_bed="Full peaks with a one-base start conversion",
            later_lab="Later laboratory export using recorded peak starts")
notes <- c(dec19="Historical comparisons. Several queries are outside their nominal populations. The loop tests include invalid placements.",
           dec20_spatial="Revised loop positions. The spatial marker tests compare interval hits, while their colors summarize covered bases.",
           dec20_shuffle="Each marker uses its own tested intervals. The analysis labeled as full peaks used annotation widths.",
           full_bed="One interpretation of the complete DiffBind fields. Each BED interval starts one base before the reported inclusive start.",
           later_lab="This later laboratory panel keeps the reported starts. See 31d for the consequences of that one-base choice.")
panels <- c("1C","2E","S1F")
titles <- c("1C   Adult domains","2E   Adult loop anchors","S1F   Early marks and P13 maps")
scale <- c("1C"=3.2,"2E"=2.6,S1F=9)
offset <- c("1C"=4,"2E"=4,S1F=40)
legend <- data.table(panel=rep(panels,c(4L,3L,3L)),percent=c(5,25,50,75,10,30,60,5,25,50))

# 31q3.1  Calculate colors, radii, grid positions and backgrounds ----
# The early plot uses a different point-size function. Within any
# panel a dot represents the percentage of the *query* with a hit.
# The 256-step color ramp clips absolute log2 odds above three.
palette_at <- function(values) {
  anchor <- col2rgb(rev(RColorBrewer::brewer.pal(11,"RdBu")))
  index <- pmax(0L,pmin(255L,floor(256*(values+3)/6)))
  channels <- t(apply(anchor,1,function(v) approx((0:10)/10,v,xout=index/255)$y))
  tolower(rgb(round(channels[1,]),round(channels[2,]),round(channels[3,]),maxColorValue=255))
}
cells[,size_pt2:=offset[panel]+scale[panel]*pct_in_region]
cells[,radius_pt:=sqrt(size_pt2)/2]
cells[,dot:=palette_at(log2OR)]
cells[,background:=ifelse(sig,"#ffffff",ifelse(panel=="S1F","#f7d9d9","#f4c7c9"))]
cells[,x:=as.numeric(col_j)]
cells[panel=="1C" & block=="marks" & col_j>=2L,x:=x+.25]
cells[block=="TADs",x:=x+2.25]
cells[,y:=row_i+ifelse(block %in% c("TADs","compartments"),10.6,0)]
legend[,radius_pt:=sqrt(offset[panel]+scale[panel]*percent)/2]
write_precise(cells,file.path(out,"dots.tsv"))
write_precise(legend,file.path(out,"legend.tsv"))
print(cells[panel=="2E" & query=="K119ub_down" & target=="loops_up",
    .(version,n_query,observed,pct_in_region,log2OR,padj,sig)])

# 31q3.2  Compare three panels in the same coordinate convention ----
# Fixed absolute point radii preserve the marker-area functions.
# The figure titles identify the version even on a single printed page.
ink <- "#182d3f"
gray <- "#476072"
units <- function(v) unit(v,"bigpts")
label <- function(text,x,y,size=10,just="left",font=1,col=ink,angle=0) {
  grid.text(text,units(x),units(y),just=just,rot=angle,gp=gpar(fontsize=size,font=font,col=col))
}
draw_panel <- function(d,number) {
  panel_id <- panels[number]
  spec <- legend[panel==panel_id]
  origin <- c(135,525,810)[number]
  spacing <- c(30,30,41)[number]
  top <- 545
  cell_x <- origin+d$x*spacing
  cell_y <- top-d$y*spacing
  label(titles[number],origin-spacing*.5,685,13,font=2)
  grid.rect(units(cell_x),units(cell_y),units(spacing),units(spacing),
            gp=gpar(fill=d$background,col="#677789",lwd=.65))
  grid.circle(units(cell_x),units(cell_y),r=units(d$radius_pt),gp=gpar(fill=d$dot,col="#555555",lwd=.42))
  first <- !duplicated(d$y)
  label(d$row[first],origin-spacing/2-7,cell_y[first],size=9.5,just="right")
  first <- !duplicated(d$x)
  label(d$col[first],cell_x[first],top+spacing/2+7,size=9.5,angle=49)
  y0 <- if (number==3L) 305 else 72
  label("Query overlap (%)",origin-spacing/2,y0+30,size=9.5,font=2)
  x0 <- origin-spacing/2+14+(seq_len(nrow(spec))-1L)*48
  grid.circle(units(x0),units(y0+4),units(spec$radius_pt),gp=gpar(fill="#b9c5d0",col="#555555",lwd=.6))
  label(spec$percent,x0,y0-16,size=9,just="centre")
}
for (release in names(stages)) {
  file <- file.path(out,paste0("panels_",release,".pdf"))
  cairo_pdf(file,width=16,height=11,pointsize=10,family="DejaVu Sans")
  grid.newpage()
  label(stages[[release]],30,760,19,font=2)
  label(notes[[release]],30,729,11,col=gray)
  for (number in seq_along(panels)) draw_panel(cells[version==release & panel==panels[number]],number)
  grid.rect(units(805),units(228),units(16),units(16),gp=gpar(fill="#f4c7c9",col="#677789",lwd=.65))
  label("Adjusted P ≥ 0.05",825,228)
  label("Log₂ odds ratio",795,177,size=10,font=2)
  key_x <- seq(795,1050,length.out=256)
  grid.rect(units(key_x),units(150),units(1.2),units(14),
            gp=gpar(fill=palette_at(seq(-3,3,length.out=256)),col=NA))
  label(-3:3,seq(795,1050,length.out=7),129,just="centre")
  label("Lower 2E rows use loop anchors as the query.",795,78,col=gray)
  label("For peak and assay definitions see chapter 31.",795,59,col=gray)
  invisible(dev.off())
  cat("Saved",file,"\n")
}
