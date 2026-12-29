# 24_consumers/section_24ac_rescaling_factors.R
# How do factors used to rescale downstream measurements depend on date and estimator?
# Unit is a collection, plotted mark and library role or one merged proxy pair.
# Inputs are 24aa and 24ab totals, plus 24m native BigWig integrals.
# Outputs are tables/track_totals.tsv, offsets_by_mark.tsv, v1_totals.tsv,
# v1_factors.tsv and historical/ counterparts from the uncorrected numbering.
# Working directory is research/R
# Rscript 24_consumers/section_24ac_rescaling_factors.R

library(data.table)
setDTthreads(1L)
source("24_consumers/consumer_factors.R")
out <- "24_consumers/tables"
numbered <- fread(file.path(out,"numbered.tsv"),colClasses=list(character=c("batch","replicate","date","date_corrected")))
merged <- fread(file.path(out,"merged_signals.tsv"))[source=="bigwig"]
direct <- fread("24_scale/tables/identity/native_totals.tsv",
                colClasses=list(character=c("date_by_number","date_by_identity")))
dir.create(file.path(out,"historical"),showWarnings=FALSE)

# 24ac.1  Compare two conventions for the same adult track ----
# The 02b repack includes a full nominal width for the final partial bin.
# The native BigWig calculation uses its actual width with single-precision
# multiplication. The estimate of the total changes slightly.
direct[,native_total:=auto_all*50]
print(direct[,.(track,grid=numbered$autosomal_total[match(track,numbered$track)],native_total)][1:6])
standalone <- merged[,.(track,stage="merged",mark=sub("[.]bw$","",basename(path)),condition=NA_character_,
                        batch=NA_character_,replicate=NA_character_,role="merged",path,autosomal_total,
                        source,date=NA_character_)]
proxy_marks <- c("H2AK119ub","H3K27ac","H3K27me3","H3K36me3","MeCP2","ATAC","H3K4me3","H3K27me1")
proxies <- merged[,.(track,mark=sub("(Ctrl|Mut|ctrl|mut)[.]bw$","",basename(path)),
                     condition=ifelse(grepl("[Mm]ut[.]bw$",path),"mut","ctrl"),
                     replicate="merged",public_name=NA_character_,date=NA_character_,path,
                     autosomal_total=native_total)][mark %in% proxy_marks]

# 24ac.2  Separate the date correction from the denominator choice ----
# Restore the historical number-based labels only in the historical
# output. The intensity in a given file is identical under either label.
for (version in c("historical","corrected")) {
  path <- if (version=="historical") file.path(out,"historical") else out
  samples <- copy(numbered)
  if (version=="corrected") {
    samples[,date:=date_corrected]
    samples[direct,on="track",public_name:=i.library]
  }
  all_tracks <- rbind(samples[,.(track,stage,mark,condition,batch,replicate,role,path,
                                  autosomal_total,source,date)],standalone)
  stopifnot(!anyDuplicated(all_tracks$track),all(all_tracks$autosomal_total>0))
  effects <- offsets_by_mark(all_tracks)
  numbered_direct <- samples[track %in% direct$track,.(track,mark,condition,replicate,public_name,
                  date,path,autosomal_total=direct$native_total[match(track,direct$track)])]
  library_totals <- rbind(numbered_direct,proxies)
  factors <- native_factors(library_totals)
  write_precise(all_tracks,file.path(path,"track_totals.tsv"))
  write_precise(effects,file.path(path,"offsets_by_mark.tsv"))
  write_precise(library_totals,file.path(path,"v1_totals.tsv"))
  write_precise(factors,file.path(path,"v1_factors.tsv"))
  cat(version,nrow(effects),"main and",nrow(factors),"independent contrasts\n")
  print(effects[stage=="adult" & mark=="me3"])
}

# 24ac.3  Which estimates changed? ----
before <- fread(file.path(out,"historical","offsets_by_mark.tsv"))
after <- fread(file.path(out,"offsets_by_mark.tsv"))
changes <- merge(before,after,by=c("stage","mark","role","pairkey"),suffixes=c("_before","_after"),all=TRUE)
changes[,shift:=offset_log2_after-offset_log2_before]
print(changes[abs(shift)>1e-12])
write_precise(changes,file.path(out,"offset_changes.tsv"))
cat("Saved date sensitivities in",out,"\n")

