# 97_meeting/section_97mt02_panel_boundaries.R
# Where do the two plots on slides 12 and 13 come from?
# Unit: one rectangular crop, identified by the source and edition.
# Inputs: the 97mt01 guide and picture order, and the original 3840 px
# renders of scientific figures in discussion/astra-lab-meeting/build/plots.
# Outputs: tables/crop_positions.tsv and figures/slide_panels.pdf.
# Working directory: research/R
# Rscript 97_meeting/section_97mt02_panel_boundaries.R

suppressPackageStartupMessages({
    library(dplyr)
    library(grid)
})
source("shared/precision.R")
out <- "97_meeting/tables"
fig <- "97_meeting/figures"
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
plots <- "../discussion/astra-lab-meeting/build/plots"
guide <- read.delim(file.path(out,"figure_guide.tsv"))
images <- read.delim(file.path(out,"pictures.tsv"))
scale_factor <- 3840/640
focus <- 10L

# 1. The coordinate system for the rectangular selections is that of
# the 640-pixel preview. Left and top are included, right and bottom
# excluded. Two subplots use figure 10, three more use figure 13.
regions <- tibble::tribble(
    ~slide,~panel,~label,     ~id,~left,~top,~right,~bottom,
         1,     1,"opener",     1,    21,  79,   295,   264,
         4,     1,"fifths",     1,   328,  79,   619,   264,
         7,     1,"peaks",      2,    18,  81,   305,   299,
         8,     1,"region",    14,    18,  80,   635,   373,
         9,     1,"geometry",  13,    24,  64,   347,   125,
         9,     2,"partner",   13,    15, 137,   393,   349,
         9,     3,"key",       13,    18, 354,   252,   375,
        10,     1,"early",      4,   335,  49,   630,   208,
        11,     1,"distant",    9,    12,  54,   626,   241,
        12,     1,"core",      10,    16,  80,   311,   293,
        13,     1,"activity",  10,   327,  80,   621,   293,
        14,     1,"normal",    15,     6,  78,   366,   309,
        16,     1,"rna",        8,     8,  67,   327,   256,
        17,     1,"gst",       19,    29,  74,   307,   238,
        20,     1,"hist",       3,    47,  16,   342, 201.6,
        30,     1,"counts",    28,     7,  60,   633,   214)
print(filter(regions,id==focus))

# 2. In the first layout the key was part of the contact plot. The
# review used a wider key. Both early versions of the ubiquitin plot
# show different amounts of the page surrounding panel A. These four
# boundaries were recovered by aligning the saved images to the render.
selections <- images[c("edition","slide","panel")] %>%
    left_join(regions,by=c("slide","panel"),relationship="many-to-one") %>%
    left_join(select(guide,id,original),by="id",relationship="many-to-one") %>%
    mutate(
        early_hist=label=="hist" & edition!="release",
        left=ifelse(early_hist,22,left),
        right=case_when(label=="key" & edition=="review" ~ 289,
                        early_hist & edition=="layout" ~ 340,
                        early_hist ~ 391,TRUE ~ right),
        bottom=case_when(label=="partner" & edition=="layout" ~ 374,
                         early_hist & edition=="layout" ~ 211,
                         early_hist ~ 212,TRUE ~ bottom),
        across(c(left,top,right,bottom),~round(.x*scale_factor)),
        width=right-left,height=bottom-top,aspect=width/height,
        raster=file.path(plots,sprintf("large%02d.png",id)))
stopifnot(!anyNA(selections),all(file.exists(selections$raster)))
write_precise(selections,file.path(out,"crop_positions.tsv"))

# 3. R stores matrices by column but a native raster stores pixels by
# row. Restore rows before indexing. Inspect the same source coordinates
# as a scientist would, from the upper left of the printed page.
crop_panel <- function(selection) {
    pixels <- png::readPNG(selection$raster,native=TRUE)
    page <- matrix(as.integer(pixels),nrow(pixels),byrow=TRUE)
    rows <- seq.int(selection$top+1L,selection$bottom)
    cols <- seq.int(selection$left+1L,selection$right)
    page[rows,cols,drop=FALSE]
}
core <- crop_panel(filter(selections,edition=="release",label=="core"))
cat("Slide 12 includes",nrow(core),"rows and",ncol(core),"columns of pixels\n")

# 4. Keep each selected region intact. The label above it points to
# the page of the release and the numbered source in the figure guide.
draw_panel <- function(x) {
    panel <- crop_panel(x)
    native <- structure(as.integer(t(panel)),dim=dim(panel),channels=4L,class="nativeRaster")
    width <- min(7.75,4.9*x$aspect)
    grid.newpage()
    grid.text(sprintf("Slide %02d   /   %s     •     Figure %02d   /   %s",
        x$slide,x$label,x$id,basename(x$original)),y=.95,
        gp=gpar(fontsize=12,col="#154965",fontface="bold"))
    grid.raster(native,x=.5,y=.46,width=unit(width,"inches"),
        height=unit(width/x$aspect,"inches"),interpolate=TRUE)
}
release <- filter(selections,edition=="release")
file <- file.path(fig,"slide_panels.pdf")
grDevices::cairo_pdf(file,width=8.25,height=5.9,onefile=TRUE)
for (i in seq_len(nrow(release))) draw_panel(release[i,])
dev.off()
cat(nrow(selections),"placements and",nrow(release),"final panels in",file,"\n")
