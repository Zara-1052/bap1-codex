source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
# Identical package, same six or eight BAMs and the original lab
# normalization. Fifteen-significant-digit TSVs and CSVs imply a
# maximum relative decimal-rounding error of 5e-15. Allow 6e-15
# with parsing. All keys, summit positions and calls are exact.
tables <- c(primary="260929_adult_Ring1B_3rep",four_pairs="260929_adult_Ring1B")
prefix <- c(primary="260929_adult_Ring1B_3rep",four_pairs="Ring1B_adult")
quantities <- c("Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR")
peak_key <- c("seqnames","start","end")
for (panel in names(tables)) {
  input <- file.path(lab,tables[panel])
  current <- file.path(out,"full_and_summits",panel)
  before <- file.path(out,"consensus",panel)
  stages <- c("normalized.tsv.gz","full.tsv.gz","count_inputs.rds")
  stopifnot(all(tools::md5sum(file.path(current,stages))==tools::md5sum(file.path(before,stages))))
  name <- function(suffix) file.path(input,paste0(prefix[panel],suffix))
  counts <- take(current,"normalized.tsv.gz")
  old <- take(name("_normalized_counts.csv"))
  old <- old[, -1L,with=FALSE]
  compare_tables(paste0("25w3_scores_",panel),counts,old,peak_key,
                 grep("^(ctrl|mut)[[:digit:]]",names(counts),value=TRUE),rtol=6e-15)
  compare_tables(paste0("25w3_full_",panel),take(current,"full.tsv.gz"),
                 take(name("_diffbind_results.txt")),peak_key,quantities,rtol=6e-15,
                 thresholds=list(Fold=0,FDR=.05))
  # BED start is one base lower than a one-based recentered GRanges start.
  bed <- fread(name("_summits_400bp.bed"),header=FALSE,select=1:4,
               col.names=c("seqnames","start","end","window"))
  bed[,start:=start+1L]
  summit <- take(current,"summits.tsv.gz")
  compare_tables(paste0("25w3_bed_",panel),summit[,!"peaks"],bed,"window")
  new <- take(current,"annotated.tsv.gz")
  old <- take(name("_diffbind_results_ap.txt"))
  new[Summit_Chr=="",Summit_Chr:=NA_character_]
  old[Summit_Chr=="",Summit_Chr:=NA_character_]
  compare_tables(paste0("25w3_assigned_",panel),new,old,c("Peak_Chr","Peak_Start","Peak_End"),
                 quantities,rtol=6e-15,thresholds=list(Fold=0,FDR=.05))
  stopifnot(identical(new$Peak_Chr,old$Peak_Chr),all(new$Peak_Start==old$Peak_Start),
            all(new$Peak_End==old$Peak_End))
  links <- take(current,"all_overlaps.tsv.gz")
  print(data.table(panel,n_peaks=nrow(new),n_recentered=nrow(summit),
                   multiple_summits=sum(table(links$source_row)>1L),
                   multi_peak_summits=sum(summit$peaks>1L),missing=sum(is.na(new$Summit_Start))))
  stopifnot(all(links[,sum(selected),by=source_row]$V1==1L),
            all(summit$peaks==tabulate(links$window,nbins=nrow(summit))))
  if (panel=="primary") {
    d <- take(out,"figure7/full_map.tsv.gz")
    j <- match(full_key(new$Peak_Chr,new$Peak_Start,new$Peak_End),d$peak)
    stopifnot(!anyNA(j))
    present <- !is.na(d$annotation_row[j])
    stopifnot(all(new$Summit_Start[present]==d$summit_start[j[present]]),
              all(new$Summit_End[present]==d$summit_end[j[present]]))
    print(new[!present,.(Peak_Chr,Peak_Start,Peak_End,Summit_Start,Summit_End)])
  }
}
