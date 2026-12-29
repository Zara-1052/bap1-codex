# 29_position/section_29ps16_remapped_counts.R
# Which libraries can support a reference comparison at exactly the same block pairs and flanks?
# Unit    one retained paired H3K27me3 read and a block piece or equal-width flank
# Inputs  29v03–05 availabilities and paired placements, 29c08 retained pieces and 29v12 flank controls
# Outputs 29_position/tables/reference/ sample availability, fragment checks and paired counts by reference
# From research/R in mariner_env run
# Rscript 29_position/section_29ps16_remapped_counts.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_draws.R")
destination <- "29_position/tables/reference"
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
all_libraries <- fread(file.path(out,"mask_h3k27_libraries.tsv"))
receipts <- fread(file.path(out,"mapping_receipts.tsv"))
paired <- fread(file.path(out,"subset_records.tsv"))
blocks <- fread("29_coding/tables/me1_blocks_positions.tsv.gz")
pieces <- fread("29_coding/tables/me1_blocks_parts.tsv.gz")
flanks <- fread(file.path(out,"mask_subset_counts.tsv.gz"))[panel %in% c("left","right")]
adult <- fread(file.path(out,"within_mask_adult_counts.tsv.gz"))[panel=="block"]

# 29ps16.1  Distinguish complete mappings from complete experimental pairs ----
# The proposed analysis needs four controls and four mutants
# at each age. The available reduced comparison uses the
# documented four-sample P12 collection and all eight adults.
meta <- all_libraries[order(stage,condition,rep),.(run=run_accession,stage,condition,rep,collection,sex)]
meta[,key:=run]
meta[,mapped:=run %in% receipts$run]
meta[,both_conditions:=sum(mapped)==2L,by=.(stage,rep)]
meta[,available_subset:=run %in% paired$key]
stopifnot(nrow(meta)==16L,!anyDuplicated(meta$run),!anyDuplicated(receipts$run),
   identical(meta$condition,rep(rep(c("ctrl","mut"),each=4L),2L)),
   all(meta$rep==rep(1:4,4L)),identical(meta[available_subset==TRUE,run],paired$key),
   all(meta[available_subset==TRUE,mapped]))
meta[receipts,on="run",`:=`(hard=i.hard_high,full=i.full_high,sha256=i.sha)]
print(meta[,.(run,stage,condition,rep,mapped,both_conditions,available_subset)])
write_precise(meta,file.path(destination,"available.tsv"))
if (!all(meta$mapped)) cat("Unavailable planned libraries",paste(meta[mapped==FALSE,run],collapse=", "),"\n")

# 29ps16.2  Count precise block pieces and paired flank windows ----
# Include start and exclude end. A disjoint gene segment
# belongs to just one retained block. The same fragment is
# allowed to contribute at multiple overlapping summits.
index <- match(pieces$block,blocks$block)
stopifnot(!anyNA(index),all(blocks$chrom[index]==pieces$chrom),
          all(rowsum(pieces$end-pieces$start,index)==blocks$bp))
coordinates <- c("chrom","start","end")
regions <- rbind(pieces[,..coordinates],flanks[,..coordinates])
units <- c(index,nrow(blocks)+seq_len(nrow(flanks)))
roster <- rbind(blocks[,.(panel="block",region="internal",key=as.character(block),chrom,bp)],
                flanks[,.(panel,region,key,chrom,bp)])
stopifnot(!anyDuplicated(roster,by=c("panel","region","key")),all(as.integer(adult$key)==blocks$block))
measure <- function(i) {
  id <- meta$run[i]
  pairs <- read_paired_spots(id)
  values <- checks <- list()
  for (ref in mask_labels) {
    hits <- midpoint_hits(pairs,ref,regions)
    amount <- rowsum(hits$after-hits$before,units)[,1L]
    stopifnot(length(hits$ids)==meta[[ref]][i],length(amount)==nrow(roster),min(amount)>=0)
    column <- paste0(id,"_",ref)
    if (meta$stage[i]=="adult") stopifnot(all(amount[seq_len(nrow(blocks))]==adult[[column]]))
    if (meta$available_subset[i])
       stopifnot(all(amount[nrow(blocks)+seq_len(nrow(flanks))]==flanks[[column]]))
    values[[column]] <- amount
    checks[[ref]] <- data.table(run=id,reference=ref,depth=length(hits$ids),
        block_total=sum(amount[seq_len(nrow(blocks))]),flank_total=sum(amount[nrow(blocks)+seq_len(nrow(flanks))]),
        block_check=meta$stage[i]=="adult",flank_check=meta$available_subset[i])
  }
  cat(id,"both reference counts completed\n")
  list(counts=values,checks=rbindlist(checks))
}
results <- parallel::mclapply(which(meta$mapped),measure,mc.cores=workers,mc.preschedule=FALSE)
if (any(vapply(results,inherits,TRUE,"try-error"))) stop("Review paired library counts")
for (result in results)
  for (name in names(result$counts)) roster[,(name):=result$counts[[name]]]
write_precise(roster,file.path(destination,"blocks_and_sides.tsv.gz"))
write_precise(rbindlist(lapply(results,"[[","checks")),file.path(destination,"count_checks.tsv"))
cat("Saved",nrow(roster),"regions in",sum(meta$mapped),"complete mappings at",destination,"\n")
