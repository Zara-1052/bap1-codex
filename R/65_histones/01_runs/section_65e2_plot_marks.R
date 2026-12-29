# 65_histones/01_runs/section_65e2_plot_marks.R
# Which stored DiffBind plots agree with each run's number and direction of calls?
# Unit    One plotted mark, using SVG coordinates and colors before counting symbols.
# Inputs  65c run paths, original MA, volcano and PCA graphics.
# Outputs 65_histones/01_runs/tables/{svg_fingerprints.tsv,plot_symbols.tsv.gz,png_files.tsv}.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65e2_plot_marks.R

source("shared/precision.R")
folder <- "65_histones/01_runs/tables"
runs <- read.delim(file.path(folder,"run_paths.tsv"))
paths <- unique(dirname(runs$path[runs$folder!="local"]))
colors <- c(pink="rgb(92.54902%, 0%, 54.901961%)",indigo="rgb(18.039216%, 0%, 54.509804%)",
            zero="rgb(11.764706%, 56.470588%, 100%)")
data.table::setDTthreads(1L)

# 1. Catalog the files located beside the actual reports.
# Even a 177-byte blank PCA is evidence that no PCA was displayed.
find_plots <- function(extension) {
  files <- unlist(lapply(paths,function(path) list.files(path,pattern=paste0("[.]",extension,"$"),
                                       full.names=TRUE)),use.names=FALSE)
  keep <- grepl("volcano|_MA_|PCA",basename(files))
  files <- files[keep]
  kind <- ifelse(grepl("volcano",files),"volcano",ifelse(grepl("_MA_",files),"MA","PCA"))
  data.frame(run_dir=basename(dirname(files)),plot=kind,file=files,bytes=file.size(files))
}
png <- find_plots("png")
svg <- find_plots("svg")
print(table(svg$plot,svg$bytes<1000))
write_precise(png,file.path(folder,"png_files.tsv"))

# 2. Extract initial M coordinates of every relevant SVG path,
# preserving source order, fill, stroke and presence of a curve.
# A rightmost symbol is a legend key only in the volcano plot.
symbols <- function(file) {
  x <- xml2::read_xml(file,options=c("NONET","HUGE"))
  paths <- xml2::xml_find_all(x,".//*[local-name()='path']")
  fill <- xml2::xml_attr(paths,"fill")
  stroke <- xml2::xml_attr(paths,"stroke")
  retain <- which(fill %in% colors | stroke %in% colors)
  path <- xml2::xml_attr(paths[retain],"d")
  first <- stringi::stri_match_first_regex(path,"^M ([-0-9.]+) ([-0-9.]+)")
  d <- data.frame(index=retain,fill=names(colors)[match(fill[retain],colors)],
               stroke=names(colors)[match(stroke[retain],colors)],
               x=as.numeric(first[,2]),y=as.numeric(first[,3]),curve=grepl(" C ",path,fixed=TRUE))
  d[!is.na(d$x) & !is.na(d$y),]
}
measure_plot <- function(file,type) {
  d <- symbols(file)
  pink <- which(d$fill=="pink")
  indigo <- which(d$fill=="indigo")
  d$legend <- FALSE
  if (type=="volcano") {
    pink <- intersect(pink,which(d$curve))
    indigo <- intersect(indigo,which(d$curve))
    keys <- c(pink[which.max(d$x[pink])],indigo[which.max(d$x[indigo])])
    d$legend[keys] <- TRUE
    p <- setdiff(pink,keys)
    i <- setdiff(indigo,keys)
    # The review approximated zero using the lowest non-significant
    # point in the rotated SVG coordinate convention.
    zero <- d$x[i[which.max(d$y[i])]]
    left <- sum(d$x[p]<zero)
    result <- data.frame(points_sig=length(p),points_nonsig=length(i),points_total=length(p)+length(i),
                 sig_left_of_zero=left,sig_right_of_zero=length(p)-left,zero=zero)
  } else if (type=="MA") {
    line <- which(d$stroke=="zero")
    zero <- if (length(line)) d$y[tail(line,1L)] else NA_real_
    up <- if (is.na(zero)) 0L else sum(d$y[pink]<zero)
    result <- data.frame(points_sig=length(pink),outlier_points=sum(d$stroke=="indigo",na.rm=TRUE),
       sig_above_zero=up,sig_below_zero=length(pink)-up,zero_line_found=!is.na(zero),zero=zero)
  } else {
    # One key per color is present. The assigned genotype is read
    # from the legend in its actual run, since the colors can reverse.
    result <- data.frame(pink_symbols_minus_key=max(0L,length(pink)-1L),
          indigo_symbols_minus_key=max(0L,length(indigo)-1L),svg_bytes=file.size(file))
  }
  list(result=result,points=d)
}

# 3. Record each population independently of the test statistics.
# Empty files contribute zero observations, with no PCA inferred.
summaries <- points <- list()
for (i in seq_len(nrow(svg))) {
  plot <- svg[i,]
  if (plot$bytes<1000) {
    result <- data.frame(empty_svg=TRUE,svg_bytes=plot$bytes)
  } else {
    decoded <- measure_plot(plot$file,plot$plot)
    result <- decoded$result
    points[[i]] <- data.frame(file_row=i,decoded$points)
  }
  summaries[[i]] <- cbind(plot[c("run_dir","plot","file")],result)
  cat(plot$run_dir,plot$plot,"\n")
}
summary <- data.table::rbindlist(summaries,fill=TRUE)
print(summary[,.(run_dir,plot,points_sig,points_total,empty_svg)])
write_precise(summary,file.path(folder,"svg_fingerprints.tsv"))
write_precise(data.table::rbindlist(points),file.path(folder,"plot_symbols.tsv.gz"))
cat("Saved all plotted positions and per-file summaries in",folder,"\n")
