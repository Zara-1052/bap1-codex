# 29_polycomb/section_29a8_plot_sources.R
# Which source peak file corresponds to each nominal adult plotting track?
# Unit    a 400 bp or longer source peak measured in all adult tracks of the same mark
# Inputs  H3K27me3, H3K27ac and H2AK119ub sample sheets, peak calls, 02b heights and 29c04 masks
# Outputs 29_polycomb/tables/support/ plot_sources.tsv, plot_correlations.tsv, plot_best.tsv and underlying measurements
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a8_plot_sources.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/support"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
lab <- Sys.getenv("LAB_2","/data2/rs_256")
sheets <- file.path(lab,"workdir/DPA/samplesheets")
source_beds <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles")
masks <- readRDS("29_coding/tables/masks.rds")
regions <- paste0("chr",c(1,2,5,8,16))
tags <- c(me3="K27me3",ac="K27ac",ub="K119ub")

# 29a8.1  Assemble the complete source list including off-sheet files ----
# Genotype comes from the source BED. Replicate number is a property
# of a sample sheet. It may be missing and can differ from a track ID.
source_key <- function(mark) {
  term <- tags[[mark]]
  sheet <- fread(file.path(sheets,paste0(term,"samples_instance.csv")))
  paths <- list.files(source_beds,pattern=paste0("^[0-9].*",term,".*treat[.]stringent[.]sort_subtracted[.]bed$"),
                      full.names=TRUE)
  paths <- paths[grepl("BAP1",basename(paths),ignore.case=TRUE) & !grepl("P12",basename(paths))]
  names <- basename(paths)
  stopifnot(all(basename(sheet$Peaks) %in% names),all(grepl("ctrl|mut",names,ignore.case=TRUE)))
  idx <- match(names,basename(sheet$Peaks))
  genotype <- ifelse(grepl("ctrl",names,ignore.case=TRUE),"ctrl","mut")
  stopifnot(all(is.na(idx) | sheet$Condition[idx]==genotype))
  data.table(path=paths,mark,sheet_rep=sheet$Replicate[idx],gt=genotype,sha256=fingerprint(paths))
}
sources <- rbindlist(lapply(names(tags),source_key))
print(sources[,.(source_files=.N,off_sheet=sum(is.na(sheet_rep))),by=.(mark,gt)])
write_precise(sources,file.path(out,"plot_sources.tsv"))

# 29a8.2  Match variation in the signal inside each source's own peaks ----
# Divide the peak integral by its full width. Extract the mean plotting
# height over the exact same interval, correcting partial 50 bp bins.
source_peaks <- function(path) {
  d <- fread(path,header=FALSE,select=1:5,col.names=c(coordinates,"integral","max_height"))
  d <- d[chrom %in% regions]
  d[,clean:=overlap_flags(d,masks)$clean]
  d <- d[clean & end-start>=400L]
  d[,density:=integral/(end-start)]
  stopifnot(nrow(d)>0L,all(d$density>0))
  d[,file:=basename(path)]
  d
}
correlations <- function(label) {
  input <- sources[mark==label]
  d <- rbindlist(lapply(input$path,source_peaks))
  controls <- primary_tracks(label,"ctrl")
  mutants <- primary_tracks(label,"mut")
  all_tracks <- c(controls,mutants)
  for (track in all_tracks) d[,(track):=signal_at(d,track,bins)]
  cat(label,nrow(d),"source intervals measured in",length(all_tracks),"tracks\n")
  print(head(d[,c("file","chrom","start","end","density",controls[1L]),with=FALSE],2L))
  saveRDS(d,file.path(out,paste0("source_intervals_",label,".rds")))

  # Raw rank correlation chooses the source. As a second check, remove
  # the same-genotype mean log signal at each interval from both profiles.
  rbindlist(lapply(seq_len(nrow(input)),function(i) {
    name <- basename(input$path[i])
    g <- d[file==name]
    matched <- if (input$gt[i]=="ctrl") controls else mutants
    z <- rowMeans(log2(pmax(as.matrix(g[,..matched]),.001)))
    x <- g$density
    rbindlist(lapply(all_tracks,function(track) {
      y <- g[[track]]
      log_y <- log2(pmax(y,.001))
      data.table(mark=label,file=name,condition=input$gt[i],sheet_rep=input$sheet_rep[i],
                 plot=track,n=nrow(g),rho=cor(x,y,method="spearman"),r=cor(log2(x),log_y),
                 residual_r=cor(log2(x)-z,log_y-z))
    }))
  }))
}
me3 <- correlations("me3")
print(me3[plot=="adult_me3_ctrl_all_1"][order(-rho),.(file,sheet_rep,rho,residual_r)][1:2])
all <- rbind(me3,correlations("ac"),correlations("ub"))

# 29a8.3  Record the runner-up and whether the match is reciprocal ----
# A high correlation shared with several tracks cannot identify a
# particular animal. Preserve the margins for that distinction.
setorder(all,-rho)
all[,reciprocal:=seq_len(.N)==1L,by=file]
best <- all[,c(as.list(.SD[1L]),list(second=rho[2L])),by=plot][order(plot)]
best[,margin:=rho-second]
best[,genotype_matches:=mapply(function(x,y) grepl(paste0("_",y,"_"),x,fixed=TRUE),plot,condition)]
print(best[,.(plot,sheet_rep,rho,residual_r,margin,reciprocal,genotype_matches)])
write_precise(all[,!"reciprocal"],file.path(out,"plot_correlations.tsv"))
write_precise(best,file.path(out,"plot_best.tsv"))
cat("Saved all plot-source comparisons under",out,"\n")
