# 29_shipman/section_29sh07_spot_draws.R
# Do the original and full-reference checks represent the same paired spots?
# Unit    one paired spot in an SRA run, followed by one contiguous extraction range
# Inputs  29sh06 registration, the original PCG64 settings and per-run draw receipts
# Outputs the exact one-based spot selections, normalized archive ranges and available mate digests
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh07_spot_draws.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
library(jsonlite)
manifest <- fread(file.path(out,"read_sources.tsv"),integer64="double")
target <- 1500000L
seed <- 774105L
piece <- 8000000L
folder <- file.path(out,"draws")
dir.create(folder,showWarnings=FALSE)
np <- reticulate::import("numpy",convert=FALSE)

# 29sh07.1  Draw 1.5 million complete spots before mapping ----
# The source initializes each PCG64 stream with a two-integer sequence.
# Sample without replacement. Mark the selected positions on the input
# order before extracting either mate. Store the entire selected set.
choose_pairs <- function(id,n) {
  number <- as.integer(sub("^SRR","",id))
  rng <- np$random$default_rng(c(seed,number))
  indices0 <- array_from_file(rng$choice(as.integer(n),size=target,replace=FALSE))
  stopifnot(length(indices0)==target,!anyDuplicated(indices0),all(indices0>=0 & indices0<n))
  indicator <- raw(n)
  indicator[indices0+1L] <- as.raw(1)
  selected <- which(indicator==as.raw(1))
  list(spots=selected,digest=digest::digest(indicator,algo="sha256",serialize=FALSE))
}
first <- choose_pairs(manifest$accession[1L],manifest$reads[1L])
cat(manifest$accession[1L],"first selected spots",head(first$spots),"\n")

# 29sh07.2  Split the complete source at 8 million spots for the second reference ----
# This changes only access to the input. Each interval is one-based
# inclusive. Restrict comparisons to completed full-reference runs.
ranges <- draws <- list()
for (i in seq_len(nrow(manifest))) {
  sample <- manifest[i]
  id <- sample$accession
  choice <- if (i==1L) first else choose_pairs(id,sample$reads)
  saveRDS(choice$spots,file.path(folder,paste0(id,".rds")))
  old <- fromJSON(file.path(archive,paste0(id,"_draw.json")))
  stopifnot(old$count==target,old$n==sample$reads,old$base_seed==seed,old$mask_sha==choice$digest)
  route <- if (is.null(old$route)) "ENA" else old$route
  check <- file.path(archive,paste0(id,"_crosscheck.json"))
  if (file.exists(check)) {
    paired <- fromJSON(check)
    stopifnot(paired$count==target,paired$sra_md5==sample$md5,
              paired$mask_sha==choice$digest,identical(paired$files,old$files))
  }
  file <- file.path(archive,"full",paste0(id,"_draw.json"))
  full <- file.exists(file)
  if (full) {
    updated <- fromJSON(file)
    stopifnot(updated$pairs==target,updated$mask_sha==choice$digest,
              updated$md5==sample$md5,updated$total==sample$bases,
              identical(updated$files,old$files))
  }
  draws[[id]] <- data.table(accession=id,mark=sample$mark,rep=sample$rep,reads=sample$reads,
       selected=length(choice$spots),fraction=target/sample$reads,route,
       original_seed=seed,run_seed=as.integer(sub("^SRR","",id)),original_mask_sha=choice$digest,
       original_numpy=old$numpy,used_numpy=reticulate::py_to_r(np$`__version__`),
       ena_sra_checked=file.exists(check),full_received=full,sha_mate1=old$files[1L],sha_mate2=old$files[2L])
  begin <- seq.int(1L,sample$reads,by=piece)
  end <- pmin(begin+piece-1L,sample$reads)
  keep <- findInterval(end,choice$spots)-findInterval(begin-1L,choice$spots)
  stopifnot(sum(keep)==target)
  ranges[[id]] <- data.table(accession=id,first=begin,last=end,selected=keep,full_received=full)
  cat(id,sample$reads,"paired spots,",sum(keep),"selected, full reference",full,"\n")
}
selected <- rbindlist(draws)
portions <- rbindlist(ranges)
print(portions[full_received==TRUE])
write_precise(selected,file.path(out,"spot_draws.tsv"))
write_precise(portions,file.path(out,"source_ranges.tsv"))
cat("Saved",sum(selected$selected),"selected spot identities and original mate receipts in",out,"\n")
