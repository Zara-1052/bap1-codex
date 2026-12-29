# 69_granule_dna/section_69gd15_shared_sites.R
# Can the two studies be compared on the same physical CpGs?
# Unit    A sampled laboratory target, including either selection route.
# Inputs  56a sampling panel, 58c evoC strands, 69gd05–06 Laas counts and sites.
# Outputs 69_granule_dna/tables/shared_input.rds and shared_sites.tsv.gz.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd15_shared_sites.R

source("69_granule_dna/measurement_tables.R")
source("57_em/strand_model.R")
source("58_evoc/strand_values.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
panel <- evoc_panel()
libraries <- evoc_pools()
granule <- readRDS(file.path(out,"sites.rds"))
counts <- read_granule_counts(panels,"all","main")
pools <- evoc_arrays()
stopifnot(nrow(panel)==211420L,identical(libraries$offset,0:15),
          identical(dimnames(pools)[[4]],libraries$sample_id))

# 1. Match by autosome and zero-based forward C, allowing the laboratory
# sample to include background sites outside the age tails. The age study
# took all sampled CpGs in its gain or loss windows, even if sampled only
# in the 0.5% background draw. The 15% draw alone is tested in 69at.
chromosome <- as.integer(sub("^chr","",panel$chrom))
target_key <- chromosome*1e9+panel$pos0
external_key <- granule$id$chrom*1e9+granule$id$pos
stopifnot(!anyDuplicated(target_key),!anyDuplicated(external_key))
link <- match(target_key,external_key)
found <- !is.na(link)
fields <- c(paste0("gain",granule_screens),paste0("loss",granule_screens))
tail_window <- rowSums(panel[fields])>0L
missing <- panel[!found,1:7]
print(head(missing))
print(table(found,panel$tail,panel$background))
bad <- which(tail_window!=found)
if (length(bad)) {
  print(panel[bad[1],])
  stop("Unexpected overlap with the granule panel")
}

# 2. Require the same direct and displaced word and the same decisions
# for every normal control screen. Carry row order through both datasets.
idx <- link[found]
stopifnot(all(granule$id$code[idx]==panel$code[found]),
          all(granule$id$shift[idx]==panel$shift[found]),
          all(granule$id$window[idx]==panel$start[found]))
for (field in fields) {
  mask <- sub("([12][12])$","_\\1",field)
  stopifnot(all(granule$masks[idx,mask]==panel[[field]][found]))
}
design <- strand_design(panel)
stopifnot(all(granule$design[idx,]==design[found,]))

# 3. Keep the assay-specific meaning of each percentage. T includes
# untyped modified calls in evoC. In the BS/OxBS series T = M + H by
# subtraction, so its untyped component is identically zero.
cohort <- array(0L,c(nrow(panel),4L,2L,2L),dimnames=dimnames(counts))
cohort[found,,,] <- counts[idx,,,]
assays <- granule_rates(cohort)
external <- array(0,c(nrow(panel),2L,2L,4L),
             dimnames=list(NULL,c("P7","P21"),c("plus","minus"),evoc_forms))
for (field in c("T","M","H")) external[,,,field] <- assays$profile[[field]]
lab <- strand_values(pools)
local <- array(NA_real_,c(nrow(panel),16L,2L,4L),
             dimnames=list(NULL,libraries$sample_id,c("plus","minus"),evoc_forms))
for (field in evoc_forms) local[,,,field] <- aperm(lab$percent[[field]],c(1,3,2))

# 4. A dyad passes a depth threshold only if both sides meet it in
# every one of the 16 local pools and the four external libraries.
minimum <- do.call(pmin,lapply(1:16,function(j) pmin(lab$depth[,1,j],lab$depth[,2,j])))
depth <- pmin(minimum,assays$minimum$both)
ledger <- data.frame(panel[c("chrom","pos0","start","code","shift","tail","background")],
  external_row=link,tail_window,lab_depth=minimum,external_depth=assays$minimum$both,common_depth=depth)
for (cutoff in 1:3) print(table(background_only=!panel$tail,covered=depth>=cutoff))
example <- which(!panel$tail & panel$gain11 & depth>=1L)[1]
print(ledger[example,])
print(external[example,,,])
print(local[example,1:2,,])
write_precise(ledger,file.path(out,"shared_sites.tsv.gz"))
saveRDS(list(panel=panel,libraries=libraries,design=design,external=external,local=local,
             depth=depth,chromosome=chromosome),file.path(out,"shared_input.rds"))
cat("Saved",sum(found),"matched targets and",sum(!found),"unmatched background targets in",out,"\n")
