# Rscript verification/external/check_96mc06.R
# Read the archived MP4 files with decode_96_films.py before this step.
# The source script uses five decimals for bar lengths and two for the
# age slope. Compare the final pixel boundaries independently. Allow one
# display pixel for subpixel rendering and luma compression.
source("shared/precision.R")
tables <- "96_matched_centers/tables"
old <- "../discussion/methylation-film"
frames <- file.path("verification/external/iterations/96",Sys.getenv("BAP1_FILM_READ","film1"))
data <- function(stem) read.delim(file.path(tables,paste0(stem,".tsv")))
shots <- readLines(file.path(old,"Shots.hpp"))
film <- data("film_bars")
line <- data("drawing_lines")
changes <- data("center_changes")
probe <- data("probe_width")
bars <- data("film_bar_positions")
lines <- data("film_line_positions")
timing <- data("film_timing")
meta <- readLines(file.path(old,"chapters.ffmeta"))
at <- function(key) as.numeric(sub(".*=","",grep(paste0("^",key,"="),meta,value=TRUE)))/1000
stopifnot(all(timing$start==at("START")),all(timing$end==at("END")),
          sum(timing$last-timing$first+1)==3408L,nrow(bars)==1152,nrow(lines)==432)
declaration <- grep("const double m[4]",shots,fixed=TRUE,value=TRUE)
v <- as.numeric(unlist(regmatches(declaration,gregexpr("[0-9]+[.][0-9]+",declaration))))
stopifnot(identical(v,c(film$M_displayed,film$H_displayed)))
labels <- grep("const char *val[4]",shots,fixed=TRUE,value=TRUE)
stopifnot(identical(unlist(regmatches(labels,gregexpr("[0-9]+[.][0-9]+%",labels))),film$label))
signed <- function(x,k=2L) sub("-","−",sprintf("%+.*f",k,x),fixed=TRUE)
ub <- subset(data("chromatin_by_group"),field=="center1k_adult_ub_D")
percent <- subset(probe,subset=="noncre" & group=="up")
num <- function(x) format(x,trim=TRUE,big.mark=",")
shown <- c(signed(changes$T),signed(subset(data("center_and_flank"),zone=="outer")$estimate),
           signed(ub$value,3L),signed(changes$M[changes$group=="Ac"]),
           signed(changes$CAC[changes$group=="Ac"]), sprintf("%.2f%%",line$pct),
           num(percent$n_input),num(percent$n_increase),sprintf("%.1f%%",percent$increase_pct))
stopifnot(all(vapply(shown,function(t) any(grepl(t,shots,fixed=TRUE)),logical(1))))
# Rendered rectangles start at x0 in the zero-based image. Sample the
# middle 31 scan lines, away from the anti-aliased top and bottom.
stills <- read.delim(file.path(frames,"frames.tsv"))
stopifnot(nrow(stills)==28L,all(stills$frame_zero==stills$time_seconds*24),
          all(file.exists(file.path(frames,stills$file))))
images <- list()
for (version in unique(stills$version)) {
    image <- function(second) png::readPNG(file.path(frames,sprintf("%s_%03d.png",version,second)))
    img <- image(67)
    for (i in seq_len(nrow(film))) {
        b <- film[i,]
        x <- b$x0 + seq_len(565L)
        signal <- colMeans(img[b$y0+(14:44),x])
        # Two heights are inferred from interior plateaus. The blank bar
        # is darker than either of them. Its transition defines the end.
        breaks <- sort(unique(round(quantile(signal,c(.15,.5,.93)),3)))
        stopifnot(length(breaks)==3)
        classes <- findInterval(signal,(breaks[1:2]+breaks[2:3])/2)
        boundary <- c(which(classes==2L)[1]-1L, max(which(classes>0L))) + b$x0
        given <- bars[bars$frame==67*24 & bars$index0==b$index0, ]
        stopifnot(nrow(given)==1, given$fraction==1)
        images[[paste(version,i)]] <- data.frame(version,second=67,group=b$group,
            condition=b$condition,edge=c("M","M+H"),predicted=c(given$M_end,given$H_end),pixel=boundary)
    }
    # Separate the two descending lines from the background between
    # endpoints. At these three x values they are already distinct.
    curve <- image(87)
    final <- lines[lines$frame==87*24,]
    final <- final[order(final$y),]
    stopifnot(nrow(final)==2,all(final$fraction==1))
    for (x in c(680L,875L,1070L)) {
        area <- 410:850
        on <- area[curve[area+1L,x+1L]>.39]
        paths <- split(on,cumsum(c(TRUE,diff(on)>1L)))
        stopifnot(length(paths)==2)
        observed <- vapply(paths,mean,0) + .5
        # The graphical pixel is centered half a unit from each edge.
        slope <- (final$y-final$film_y_P12)/(final$x-final$film_x_P12)
        expected <- final$film_y_P12 + slope*(x+.5-final$film_x_P12)
        images[[paste(version,x)]] <- data.frame(version,second=87,group="584 genes",
            condition=final$condition,edge=paste0("y at x ",x),predicted=expected,pixel=observed)
    }
}
comparison <- do.call(rbind,images)
comparison$error_px <- comparison$pixel-comparison$predicted
write_precise(comparison,"verification/external/96mc06_frames.tsv")
print(comparison)
stopifnot(all(abs(comparison$error_px)<=1))
cat("Maximum frame discrepancy",max(abs(comparison$error_px)),"pixels\n")
