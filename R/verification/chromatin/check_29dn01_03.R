source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_dna_counts/tables"
source("shared/measurements.R")
coordinates <- c("landmark","region","side")
compare_tables("29dn01_samples",new("pools.tsv"),old("side_dna_samples.tsv"),"sample_id")
coverage <- new("quant_regions_check.tsv")
compare_tables("29dn02_support",coverage,old("quant_regions_check.tsv"),"chrom")
parents <- old("quant_regions_inputs.tsv")
parent_check <- record("verification/core","count_arrays.tsv")
stopifnot(nrow(parents)==38L,nrow(parent_check)==38L,all(parent_check$different==0L),
  all(parent_check$max_abs==0L),setequal(paste(parent_check$chr,parent_check$stage),paste(parents$chrom,parents$stage)))
# 01c checked all raw cells against the same files used in the source
# analysis. Recheck the complete source set against their recorded hashes.
actual <- vapply(parents$file,function(p) digest::digest(file=p,algo="sha256"),character(1L))
stopifnot(all(actual==parents$sha256))
cat("All",sum(parent_check$values),"parent count fields passed the 01c check. All",length(actual),"hashes verified.\n")
regional <- old("quant_regions_retained.tsv")
total <- 0
for (j in seq_len(nrow(regional))) {
  input <- regional$retained[j]
  mode <- regional$mode[j]
  stopifnot(digest::digest(file=input,algo="sha256")==regional$sha256[j],file.size(input)==regional$bytes[j])
  y <- as.data.table(read_parquet(input))
  x <- readRDS(file.path(out,"regional",paste0(mode,".rds")))
  stopifnot(identical(names(x),names(y)),identical(y$landmark,x$landmark),
       identical(y$region,x$region),identical(y$side,x$side))
  # Both implementations sum along the same ordered site indices.
  # Allow 2e-12 absolute plus 1e-13 relative for floating additions.
  # Require exact windows, denominators, zero decisions and missingness.
  quantities <- names(y)[-(1:9)]
  compare_tables(paste0("29dn03_",mode),x,y,coordinates,quantities,2e-12,1e-13,
             thresholds=setNames(rep(list(0),length(quantities)),quantities))
  total <- total+nrow(x)*length(quantities)
}
cat("Compared",total,"regional measurement fields.\n")
# Recover all genomic occurrences independently with a direct interval
# join on the 01b shared CpGs. Check masks against the 01c discrepancy
# rows even when a shared site appears in more than one test window.
windows <- new("windows.tsv.gz")
discrepancies <- record("01_measurements/tables","fraction_mismatch.tsv.gz")
print(names(discrepancies))
observed <- new("changed_fractions.tsv.gz")
probe <- new("direct_checks.tsv")
positions <- list()
for (chr in coverage$chrom) {
  sites <- read_sites(chr)
  assignment <- readRDS(file.path(out,"membership",paste0(chr,".rds")))
  d <- assignment$dyads
  regions <- windows[chrom==chr]
  common <- which(sites$common)
  result <- IRanges::findOverlaps(IRanges::IRanges(regions$start+1L,regions$end),
                         IRanges::IRanges(sites$pos[common]+1L,width=1L))
  matches <- data.table(interval=S4Vectors::queryHits(result),index=common[S4Vectors::subjectHits(result)])
  setorder(matches,interval,index)
  stopifnot(identical(matches$interval,assignment$region),
     identical(matches$index,d$grid_row[assignment$site]),all(sites$pos[d$grid_row]==d$pos))
  n <- length(common)
  chosen <- probe[chrom==chr & mode=="equal"]
  stopifnot(setequal(chosen$index,regions[direct==TRUE,index]))
  positions[[chr]] <- data.table(chr=chr,n=n,distinct=uniqueN(matches$index),occurrences=nrow(matches))
}
occurrences <- rbindlist(positions)
print(occurrences[,lapply(.SD,sum),.SDcols=c("n","distinct","occurrences")])
write_precise(occurrences,"verification/chromatin/fields/29dn02_occurrences.tsv")
stopifnot(sum(new("export_checks.tsv")$positions)==62720L,nrow(probe)==2128L,max(probe$largest)<1e-12,
  uniqueN(observed,by=c("chrom","position"))==10711L,sum(new("uncovered.tsv")$in_windows)==1L)
cat("All occurrence and direct checks pass\n")
