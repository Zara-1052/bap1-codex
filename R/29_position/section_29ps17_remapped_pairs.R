# 29_position/section_29ps17_remapped_pairs.R
# Which weighted positions can be followed under both alignment references?
# Unit    one paired flank or one gene-specific pair of internal blocks in a retained sample
# Inputs  29ps16 per-reference counts, 29v08 paired weights, 29v09 and 29v11 adult ratios and 29ps03 positions
# Outputs 29_position/tables/reference/ paired profiles per available cohort and adult ratio checks
# From research/R in mariner_env run
# Rscript 29_position/section_29ps17_remapped_pairs.R

library(data.table)
setDTthreads(1L)
source("29_position/position_profiles.R")
out <- file.path(position_root,"reference")
v <- "29_visibility/tables"
samples <- fread(file.path(out,"available.tsv"))
measured <- fread(file.path(out,"blocks_and_sides.tsv.gz"),colClasses=list(character="key"))
assignment <- fread(file.path(v,"mask_weights.tsv.gz"),dec=".")[
                      family=="sides" & model %in% c("complete","within_gene")]
side_check <- fread(file.path(v,"mask_adult_samples.tsv.gz"),dec=".")[family=="sides"]
gene_check <- fread(file.path(v,"within_mask_adult_effects.tsv"),dec=".")[test=="k36"]
pairs <- fread(file.path(position_root,"pair_shares_initial_positions.tsv.gz"),dec=".")
blocks <- fread("29_coding/tables/me1_blocks_positions.tsv.gz")
references <- c("hard","full")
blocks_seen <- measured[panel=="block"]
stopifnot(all(as.integer(blocks_seen$key)==blocks$block),all(blocks_seen$bp==blocks$bp))
upper <- match(pairs$high,blocks$block)
lower <- match(pairs$low,blocks$block)
stopifnot(identical(pairs$gene,blocks$id[upper]),identical(pairs$gene,blocks$id[lower]))

# 29ps17.1  Keep the planned and available populations distinct ----
# No input from a different age or single unpaired P12
# control stands in for a missing library. The second branch
# can run only if the complete paired mappings become available.
groups <- list(first_collection=samples[available_subset==TRUE])
if (all(samples$mapped)) groups$both_collections <- samples
eligibility <- data.table(cohort=c("first_collection","both_collections"),
    required=c(12L,16L),available=c(sum(samples$available_subset & samples$mapped),sum(samples$mapped)),
    complete=c(all(samples[available_subset==TRUE,mapped]),all(samples$mapped)))
print(eligibility)
write_precise(eligibility,file.path(out,"cohort_eligibility.tsv"))
profiles <- list()
for (group in names(groups)) {
  s <- groups[[group]]
  n <- if (group=="first_collection") 2L else 4L
  stopifnot(identical(s$stage,rep(c("P12","adult"),times=c(2L*n,8L))),
    identical(s$condition,rep(c("ctrl","mut","ctrl","mut"),times=c(n,n,4L,4L))),
    all(s$full>s$hard),all(s$mapped),!anyDuplicated(s$run))
  entries <- checks <- list()
  adult <- s$stage=="adult"

  # 29ps17.2  Use the two possible directions of an equal-width flank ----
  # For an individual site its high side can be left in some
  # rotations and right in others. Reverse these weights for
  # the low side. Keep the unweighted total fragment count
  # for the sampling probability in 18.
  for (region_name in bands) for (scheme in c("complete","within_gene")) {
    left <- assignment[area==region_name & model==scheme & panel=="left"]
    right <- assignment[area==region_name & model==scheme & panel=="right"]
    stopifnot(identical(left$key,right$key),all(left$bp==right$bp),uniqueN(left$bp)==1L,
           all(left$upper==right$lower),all(left$lower==right$upper))
    first <- measured[panel=="left" & region==region_name][match(left$key,key)]
    second <- measured[panel=="right" & region==region_name][match(right$key,key)]
    stopifnot(identical(first$key,left$key),identical(second$key,right$key))
    high <- total <- list()
    for (ref in references) {
      fields <- paste0(s$run,"_",ref)
      a <- as.matrix(first[,..fields])
      b <- as.matrix(second[,..fields])
      h <- a*left$upper+b*left$lower
      l <- a*right$upper+b*right$lower
      total[[ref]] <- a+b
      y <- h/(h+l)
      y[h+l==0] <- .5
      high[[ref]] <- y
      ratios <- log2(colSums(h)/colSums(l))
      before <- side_check[area==region_name & model==scheme & method==ref]
      target <- before$ratio[match(s$run[adult],before$run)]
      stopifnot(max(abs(target-ratios[adult]))<1e-8)
      checks[[length(checks)+1L]] <- data.table(region=region_name,scheme,ref,
                   run=s$run[adult],prior=target,recount=ratios[adult])
    }
    units <- left[,.(id=key,chrom,weight=upper+lower,equal=TRUE,split=0L)]
    entries[[length(entries)+1L]] <- list(tag=data.table(region=region_name,scheme),units=units,
                                          share=high,total=total)
  }

  # 29ps17.3  Use the exact block widths for the gene pairs ----
  # Count totals enter the empty-pair calculation. Densities
  # determine the share because retained lengths can differ.
  high <- total <- list()
  for (ref in references) {
    fields <- paste0(s$run,"_",ref)
    y <- as.matrix(blocks_seen[,..fields])
    h <- y[upper,]/blocks$bp[upper]
    l <- y[lower,]/blocks$bp[lower]
    total[[ref]] <- y[upper,]+y[lower,]
    value <- h/(h+l)
    value[total[[ref]]==0] <- .5
    high[[ref]] <- value
    ratio <- log2(colSums(h*pairs$sequence_none_raw)/colSums(l*pairs$sequence_none_raw))
    prior <- gene_check[method==ref & age=="adult",estimate]
    contrast <- mean(ratio[adult][5:8])-mean(ratio[adult][1:4])
    stopifnot(length(prior)==1L,abs(prior-contrast)<1e-9)
    checks[[length(checks)+1L]] <- data.table(region="gene",scheme="sequence_none_raw",ref,
               run="genotype_difference",prior=prior,recount=contrast)
  }
  for (scheme in c("sequence_none_raw","both_none_fractions")) {
    units <- data.table(id=pairs$gene,chrom=blocks$chrom[upper],equal=blocks$bp[upper]==blocks$bp[lower],
                       split=pairs$split,weight=pairs[[scheme]]/36)
    entries[[length(entries)+1L]] <- list(tag=data.table(region="gene",scheme),units=units,share=high,total=total)
  }
  profiles[[group]] <- list(samples=s,entries=entries)
  write_precise(rbindlist(checks),file.path(out,paste0(group,"_adult_checks.tsv")))
  cat(group,length(entries),"weight settings checked against adult measurements\n")
}
saveRDS(profiles,file.path(out,"paired_profiles.rds"))
cat("Saved",length(profiles),"available cohort comparisons in",out,"\n")
