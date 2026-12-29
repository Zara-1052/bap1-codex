# Verify plotting units, labels and every available original heatmap.
# The source dot radii were serialized to six decimal places in SVG.
source("verification/contacts/compare.R")
out <- "31_panels/historical/staging"
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs")
cells <- fread(file.path(out,"dots.tsv"))
earlier <- fread("31_panels/tables/svg_cells.tsv",na.strings="NA")
x <- cells[version=="dec19"]
actual <- x[,.(panel,row,col,row_i,col_j,observed,n_query,dot,background,radius_pt)]
published <- earlier[,.(panel,row,col,row_i,col_j,observed,n_query,dot=svg_dot,background=svg_background,
                         radius_pt=svg_radius_pt)]
tests <- list(check_columns(actual,published,"dot color, size and significance",c("panel","row","col"),
                  exact=c("row_i","col_j","observed","n_query"),tolerance=1e-6))
stopifnot(all((cells$background=="#ffffff")==cells$sig))
for (release in unique(cells$version)) {
  graphics <- file.path(out,paste0("panels_",release,".pdf"))
  text <- paste(system2("pdftotext",c("-layout",graphics,"-"),stdout=TRUE),collapse=" ")
  for (part in c("1C","2E","S1F","Adjusted P","Log₂ odds ratio","RNA up","H3K27ac down"))
    if (!grepl(part,text,fixed=TRUE)) stop("Unrecovered text ",part," for ",release)
}
tab <- fread(file.path(out,"heatmaps/heatmap_cells.tsv"))
calls <- fread(file.path(out,"heatmaps/significant.tsv"))
tests[[2]] <- check_columns(calls,tab[padj<.05],"significant subset")
labels <- function(path) {
  s <- system2("pdftotext",c("-layout",path,"-"),stdout=TRUE)
  s <- gsub("−","-",s,fixed=TRUE)
  unlist(regmatches(s,gregexpr("[+-][0-9]+[.][0-9]+[*]*",s)),use.names=FALSE)
}
# Link the early source and the later 401 bp archive separately.
paths <- c(Fig1_DEG_in_structure="261026_loops_diffhic3x3",Fig1_loop_in_cmpt="261026_loops_diffhic3x3",
  Fig1_loop_in_tad="261026_loops_diffhic3x3",Fig1_P13_loop_in_cmpt="261026_loops_diffhic3x3",
  Fig1_HM_in_loops="261026_loops_diffhic3x3",DEG_in_loops="261101_HM_in_loops",
  P13_HM_in_cmpt_fullpeak="261105_P13_HM_in_cmpt",HM_in_TAD_cmpt_fullpeak="261206_TAD_chr1chr2_fix",
  HM_in_TAD_cmpt_summit="261206_TAD_chr1chr2_fix",TAD_in_cmpt="261206_TAD_chr1chr2_fix")
dirs <- setNames(file.path(paths,names(paths)),names(paths))
dirs <- c(dirs,HM_in_loops_labelshuffle="261220_loops_2E/HM_in_loops_labelshuffle_401bp_superseded",
          later_full_peaks="261220_loops_2E/HM_in_loops_labelshuffle",
          later_RNA="261220_loops_2E/DEG_in_loops",later_anchors="261220_loops_2E/loop_in_cmpt")
figures <- list()
for (run in unique(tab$experiment)) {
  positions <- tab[experiment==run][order(-y,x)]
  fresh <- labels(file.path(out,"heatmaps",paste0(run,".pdf")))
  stopifnot(identical(fresh,positions$text))
  measured <- length(fresh)
  matched <- NA_integer_
  if (run %in% names(dirs)) {
    old <- list.files(file.path(lab,dirs[[run]]),pattern="heatmap.pdf$",full.names=TRUE)
    stopifnot(length(old)==1L)
    read <- labels(old)
    if (!identical(read,fresh)) {
      print(run)
      print(read)
      print(fresh)
      stop("Changed archived plot labels")
    }
    matched <- length(read)
  }
  figures[[run]] <- data.table(run,rebuilt=measured,checked_original=matched)
}
counts <- rbindlist(figures)
print(counts)
fwrite(counts,"verification/contacts/31q4_heatmaps.tsv",sep="\t",na="NA")
write_comparisons(tests,"31q34.tsv")
