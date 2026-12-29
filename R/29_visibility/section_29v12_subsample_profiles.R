# 29_visibility/section_29v12_subsample_profiles.R
# What happens when every comparison uses the same number of mapped fragments?
# Unit    a sorted autosomal fragment sampled once per trial and reference
# Inputs  29v05 fixed paired mappings, 29w03 windows, 29l2/m1 main key and 29s01 flank key
# Outputs 29_visibility/tables/ mask_subset_sources, counts, trials, subset_records and subset_draws
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v12_subsample_profiles.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_draws.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
seed <- 62903L
trials <- 20L
complete <- fread(file.path(out,"mapping_receipts.tsv"))
samples <- fread(file.path(out,"mask_h3k27_libraries.tsv"))
center <- fread("29_polycomb/tables/methyl/methyl_keys_main.tsv")
flanks <- fread("29_sides/tables/side_measures.tsv.gz",select=c("landmark","chrom"))
w <- fread(file.path(window_path,"mask_windows.tsv.gz"))

# 29v12.1  Use both conditions from the first P12 collection and all adults ----
# The last verified run had no processed partner. It stays in
# the manifest and never enters the depth or age comparison.
roster <- complete[,.(run,condition,stage,rep,source_md5,posttrim,hard=hard_high,full=full_high,sha)]
roster[,complete_pairs:=uniqueN(condition)==2L,by=.(stage,rep)]
meta <- samples[run_accession %in% roster[complete_pairs==TRUE,run]][order(stage,condition,rep)]
meta[,key:=run_accession]
stopifnot(identical(meta$stage,rep(c("P12","adult"),c(4,8))),
      all(meta$rep==c(1:2,1:2,1:4,1:4)),all(meta[stage=="P12",sex]=="female"),
      uniqueN(meta[stage=="P12",collection])==1L)
print(roster[complete_pairs==FALSE])
depths <- roster[match(meta$key,run)]
depth <- min(depths$hard,depths$full)
print(depths[hard==depth | full==depth])
write_precise(roster,file.path(out,"mask_subset_sources.tsv"))
write_precise(meta,file.path(out,"subset_records.tsv"))

# 29v12.2  Keep primary summits and the three matched left/right flanks ----
summits <- w[panel=="summit"][match(center$landmark,key)]
stopifnot(!anyDuplicated(summits$key),all(summits$key==center$landmark),all(summits$chrom==center$chrom),
         all(summits$start==center$start & summits$end==center$end))
sides <- list()
for (band in c("inner","near","outer")) for (side in c("left","right")) {
   paired <- w[panel==side & region==band][match(flanks$landmark,key)]
   stopifnot(!anyDuplicated(paired$key),all(paired$key==flanks$landmark),all(paired$chrom==flanks$chrom))
   sides[[paste(band,side)]] <- paired
}
regions <- rbind(summits,rbindlist(sides))
print(regions[,.(units=.N,bases=unique(bp)),by=.(panel,region)])

# 29v12.3  Randomize the same depth in both mappings, including all overlaps ----
# This is a per-trial random subset of the sorted midpoint vector.
# Trial zero is also counted by directly sorting selected reads.
# The unit of replication is still the library.
draw_library <- function(i) {
  r <- meta[i]
  spots <- read_paired_spots(r$key)
  results <- list()
  for (ref in mask_labels) {
    index <- match(ref,mask_labels)-1L
    hits <- midpoint_hits(spots,ref,regions)
    id <- as.integer(sub("^SRR","",r$key))
    n <- length(hits$ids)
    stopifnot(n==depths[[ref]][i])
    fit <- thin_spots(hits,depth,c(seed,id,index),trials)
    fit$checks[,c("key","stage","reference","selected","passed"):=
       list(r$key,r$stage,ref,complete[run==r$key,selected],n)]
    results[[ref]] <- fit
  }
  cat(r$key,"verified both mappings at",depth,"fragments\n")
  results
}
results <- parallel::mclapply(seq_len(nrow(meta)),draw_library,mc.cores=workers,mc.preschedule=FALSE)
if (any(vapply(results,inherits,TRUE,"try-error"))) stop("Review failed thinning")
counts <- copy(regions)
thinned <- list()
checks <- list()
for (ref in mask_labels) {
  sampled <- array(0L,c(nrow(regions),nrow(meta),trials),dimnames=list(NULL,meta$key,seq_len(trials)-1L))
  for (i in seq_len(nrow(meta))) {
    value <- results[[i]][[ref]]
    column <- paste0(meta$key[i],"_",ref)
    counts[,(column):=value$observed]
    sampled[,i,] <- value$draws
    checks[[column]] <- value$checks
  }
  thinned[[ref]] <- sampled
}
receipts <- rbindlist(checks)
write_precise(counts,file.path(out,"mask_subset_counts.tsv.gz"))
write_precise(receipts[,!c("selected_sha","counts_sha")],file.path(out,"mask_subset_trials.tsv"))
write_precise(receipts[,.(key,reference,trial,selected_sha,counts_sha)],file.path(out,"subset_hashes.tsv"))
saveRDS(thinned,file.path(out,"subset_draws.rds"))
cat("Saved",nrow(receipts),"whole-library draws for",nrow(regions),"intervals in",out,"\n")
