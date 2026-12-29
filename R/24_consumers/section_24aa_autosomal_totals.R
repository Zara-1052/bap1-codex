# 24_consumers/section_24aa_autosomal_totals.R
# How large is the genome-wide signal in each numbered laboratory track?
# Unit is an autosomal 50 bp bin in a registered track.
# Inputs are 02a identities, 02b autosomal summaries and signal files,
# 20a collections and 24l identity checks.
# Outputs are tables/numbered.tsv and tables/chr19_check.tsv.
# Working directory is research/R
# Rscript 24_consumers/section_24aa_autosomal_totals.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("shared/precision.R")
out <- "24_consumers/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
signals <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv",colClasses="character")
# Use the unrounded chromosome means stored alongside each 02b grid.
# Their compact counterpart is 02_chromatin_signals/tables/tracks_qc.tsv.
qc <- rbindlist(lapply(catalog$track,function(name) {
  object <- readRDS(file.path(signals,paste0(name,".rds")))
  stopifnot(all(object$qc$track==name))
  object$qc
}))
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character")
identities <- fread("24_scale/tables/identity/native_totals.tsv",
                    colClasses=list(character=c("date","date_by_number","date_by_identity")))
autosomes <- paste0("chr",1:19)
stopifnot(!anyDuplicated(qc,by=c("track","chrom")),!anyDuplicated(public$public_name))

# 24aa.1  Read the first track and verify the chromosome order ----
# Summing bins includes the last partial bin at the full 50 bp weight.
# The separate native-run integral in 24ab uses actual terminal widths.
one <- catalog$track[1L]
print(qc[track==one,.(chrom,n_bins,mean,total=50*n_bins*mean)])
checks <- list()
for (track_id in catalog$track) {
  path <- file.path(signals,paste0(track_id,".h5"))
  y <- read_h5(path,"chr19")
  record <- qc[track==track_id & chrom=="chr19"]
  stopifnot(nrow(record)==1L,record$n_bins==length(y),
            abs(mean(y)-record$mean)<1e-5*max(1,record$mean))
  checks[[track_id]] <- data.table(track=track_id,n=length(y),observed=mean(y),registered=record$mean)
}
write_precise(rbindlist(checks),file.path(out,"chr19_check.tsv"))

# 24aa.2  Integrate all 19 autosomes and preserve both date assignments ----
# The original downstream review used the number printed on the plot.
# For H3K27me3 the identity-based date interchanges 1 and 2. Keep the
# two versions together here, then calculate both offset tables.
totals <- qc[,.(autosomal_total=50*sum(n_bins*mean),all_autosomes=setequal(chrom,autosomes)),by=track]
stopifnot(all(totals$all_autosomes))
numbered <- catalog[,.(track,stage,mark,condition,batch,replicate,role,path,source="h5")]
numbered[,autosomal_total:=totals$autosomal_total[match(track,totals$track)]]
numbered[,public_name:=NA_character_]
prefix <- c(ub="H2AK119ubLate",ac="H3K27acLate",me3="H3K27me3Late",atac="ATAC")
numbered[stage=="adult" & mark %in% names(prefix) & batch=="all",
         public_name:=paste0(prefix[mark],ifelse(mark=="atac",condition,
                           ifelse(condition=="ctrl","Ctrl","Mut")),replicate)]
numbered[,date:=public$collection_date[match(public_name,public$public_name)]]
numbered[,date_corrected:=identities$date_by_identity[match(track,identities$track)]]
stopifnot(all(numbered$autosomal_total>0),identical(is.na(numbered$date),is.na(numbered$date_corrected)))
print(numbered[date!=date_corrected,.(track,public_name,date,date_corrected)])
write_precise(numbered,file.path(out,"numbered.tsv"))
cat("Saved totals for",nrow(numbered),"registered tracks in",out,"\n")

