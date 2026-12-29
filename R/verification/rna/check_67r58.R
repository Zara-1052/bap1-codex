# From research/R in mariner_env after replay_67_redteam.py
# Rscript verification/rna/check_67r58.R
source("verification/rna/snp_checks.R")
source("shared/formats.R")
source("67_snp_blocks/review_maps.R")
out <- "67_snp_blocks/redteam"
archived <- "../reviews/opus_redteam/results"
independent <- "verification/rna/iterations/67_redteam"
repeated <- "verification/rna/iterations/67r4_repeat"
checks <- list()
# The optional alternate proxy must not change the default recalculation.
for (file in list.files(repeated)) {
  before <- file.path(out,file)
  after <- file.path(repeated,file)
  stopifnot(file.exists(before),identical(unname(tools::md5sum(before)),unname(tools::md5sum(after))))
}
membership <- read_review(file.path(out,"best_quality/membership.tsv"))
summary <- read_review(file.path(out,"counts/quality_keys.tsv"))
added <- aggregate(ambiguous~srr+chrom,membership,sum)
matches <- match(paste(summary$srr,summary$chrom),paste(added$srr,added$chrom))
stopifnot(all(added$ambiguous[matches]==summary$both),
          all(membership$any_high+membership$all_low==membership$all_anyq))
print(sum(membership$ambiguous))
checks$runs <- release67("redteam_block_comparison.tsv",
        read_review(file.path(out,"redteam_block_comparison.tsv")),digits=3L)
# Repeat the corrected runs using an explicit expansion over all
# physical Mb positions. The corrected runs must be non-overlapping.
ratio <- readRDS(file.path(out,"mismatch_ratios.rds"))
runs <- read_review(file.path(out,"haplotype_consecutive.tsv"))
for (lib in setdiff(names(ratio),c("chrom","mb"))) {
  d <- runs[runs$lib==lib,]
  x <- ratio[which(ratio[[lib]]>=3),]
  x <- x[order(x$chrom,x$mb,method="radix"),]
  ids <- cumsum(c(1L,as.integer(diff(x$mb)!=1L | x$chrom[-1]!=head(x$chrom,-1))))
  confirmed <- x[duplicated(ids) | duplicated(ids,fromLast=TRUE),]
  included <- unlist(lapply(seq_len(nrow(d)),function(i)
    paste(d$chrom[i],seq(d$start_mb[i],d$end_mb[i]-1L),sep=":")))
  stopifnot(identical(included,mb_key(confirmed)))
}
for (file in c("claim3_date_correlations.tsv","claim3_amplitude_by_date.tsv","claim3_sex_partitions.tsv",
               "claim3_chr8_chr14_ub_map.tsv","claim3_length_class_maps.tsv.gz",
               "claim3_background_model.tsv","claim3_tail_other_marks.tsv","haplotype_vs_map.tsv",
               "amplitude_residuals.tsv.gz","whole.tsv.gz","length_unrounded.tsv.gz",
               paste0("lag_",c("2024-01-03","2024-07-25","2025-05-14"),".tsv.gz"))) {
  origin <- if (file.exists(file.path(archived,file))) archived else independent
  a <- read_review(file.path(out,file))
  b <- read_review(file.path(origin,file))
  tolerance <- if (file %in% c("claim3_chr8_chr14_ub_map.tsv","claim3_length_class_maps.tsv.gz")) 0 else
    if (file=="claim3_background_model.tsv") 1e-9 else 1e-12
  # 67r5 stores all residuals in BAM chromosome order. The independent
  # follow-up stored them in its own pivot order. Align full coordinates.
  key <- if (file=="amplitude_residuals.tsv.gz") c("chrom","mb") else NULL
  checks[[file]] <- compare_sheet(a,b,file,key=key,atol=tolerance,rtol=tolerance)
}
fits <- readRDS(file.path(out,"background_fits.rds"))
ranks <- readLines(file.path(independent,"design_rows.tsv"))
ranks <- as.integer(sub(".*[^0-9]([0-9]+)$","\\1",ranks))
compare <- list()
for (i in seq_along(fits)) {
  original <- read_npz(file.path(independent,paste0("design_",i-1,".npz")))
  stopifnot(fits[[i]]$rank==ranks[i])
  for (field in names(original)) {
    a <- fits[[i]][[field]]
    b <- original[[field]]
    stopifnot(identical(dim(a),dim(b)),length(a)==length(b))
    gap <- abs(a-b)
    tolerance <- if (field %in% c("ra","rb")) 1e-9 else 1e-12
    compare[[paste(i,field)]] <- data.frame(model=i,rank=ranks[i],field,n=length(a),
      max_abs=max(gap),outside=sum(gap>tolerance*(1+abs(b))))
  }
}
details <- do.call(rbind,compare)
print(aggregate(cbind(n,outside)~field,details,sum))
write_precise(details,"verification/rna/67r6_models.tsv")
write_checks(do.call(rbind,checks),"verification/rna/67r58.tsv")
stopifnot(!any(details$outside>0))
