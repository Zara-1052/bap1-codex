# Rscript verification/external/check_97mt02.R
# Every embedded PNG is compared pixel for pixel, including four
# superseded crops with no standalone copy. Separately quantify the
# effects of rerendering the original PDFs with the available Poppler.
library(dplyr)
source("shared/precision.R")
build <- "../discussion/astra-lab-meeting/build"
tab <- "97_meeting/tables"
load_table <- function(name) read.delim(file.path(tab,paste0(name,".tsv")))
media <- inner_join(load_table("pictures"),load_table("crop_positions"),
    by=c("edition","slide","panel"),relationship="one-to-one")
stopifnot(nrow(media)==nrow(load_table("pictures")))
spec <- jsonlite::fromJSON(file.path(build,"panels.json"),simplifyVector=FALSE)
source_map <- grep("^sources=",readLines(file.path(build,"panels.py")),value=TRUE)
sources <- jsonlite::fromJSON(sub("^sources=","",source_map))
guide <- load_table("figure_guide")
stopifnot(all(guide$original==paste0("../",unlist(sources[sprintf("%02d",guide$id)]))))
# ID 34 from the crop program was previewed but does not have a numbered
# copy in the figure guide and never enters the exported presentation.
stopifnot(!34 %in% media$id,file.exists(file.path("..",sources[["34"]])))

decode <- function(path) {
    png <- png::readPNG(path,native=TRUE)
    matrix(as.integer(png),nrow(png),byrow=TRUE)
}
embedded <- function(row) {
    deck <- file.path(build,row$edition,"BAP1.pptx")
    dir <- unzip(deck,list=TRUE)
    f <- unz(deck,row$media,open="rb")
    on.exit(close(f))
    decode(readBin(f,"raw",dir$Length[match(row$media,dir$Name)]))
}
# Measure both signed changes in the nominal output size and pixel
# differences. Do not align, rescale or threshold the fresh images.
compare_pixels <- function(a,b) {
    if (!identical(dim(a),dim(b))) return(NA_real_)
    sum(a!=b)
}
all_results <- list()
for (id in unique(media$id)) {
    selected <- filter(media,.data$id==.env$id)
    archived <- decode(selected$raster[1])
    prefix <- tempfile(pattern="main_figure_")
    status <- system2("pdftocairo",c("-png","-singlefile","-scale-to",3840,
        shQuote(selected$original[1]),shQuote(prefix)))
    stopifnot(status==0L)
    fresh <- decode(paste0(prefix,".png"))
    for (i in seq_len(nrow(selected))) {
        x <- selected[i,]
        cutout <- function(a) a[(x$top+1):x$bottom,(x$left+1):x$right,drop=FALSE]
        crop <- cutout(archived)
        got <- embedded(x)
        if (x$edition=="release") {
            saved <- file.path(build,"plots",paste0(x$label,".png"))
            stopifnot(x$sha256==digest::digest(file=saved,algo="sha256"),
                x$original==file.path("..",spec[[x$label]][[1]]),
                x$aspect==spec[[x$label]][[2]],identical(got,decode(saved)))
        }
        # Check whether rounding each screen dimension to an integer
        # EMU suffices. The two sides of the identity each incur ≤1 EMU.
        residual <- x$width_emu-x$height_emu*x$aspect
        check <- data.frame(x[c("edition","slide","panel","label","original")],
            raster_width_delta=ncol(fresh)-ncol(archived),
            raster_height_delta=nrow(fresh)-nrow(archived),
            pixels=length(crop),archive_differences=compare_pixels(crop,got),
            fresh_differences=compare_pixels(cutout(fresh),got),
            size_residual_emu=residual,size_within_one_emu=abs(residual)<=1+x$aspect)
        all_results[[length(all_results)+1L]] <- check
    }
    cat(id,selected$original[1],nrow(selected),"panels\n")
}
result <- bind_rows(all_results)
write_precise(result,"verification/external/97mt02_pixels.tsv")
print(result %>% group_by(edition) %>% summarise(pixels=sum(pixels),
    original=sum(archive_differences),new=sum(fresh_differences),
    max_size_difference=max(abs(size_residual_emu))))
print(filter(result,archive_differences>0 | !size_within_one_emu))
stopifnot(all(result$archive_differences==0),all(result$size_within_one_emu))
