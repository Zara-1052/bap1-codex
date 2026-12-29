# 29_sides/section_29s27_neighboring_shares.R
# Does the within-site shift concentrate in the band that set the H3K36me2 direction?
# Unit    one signed difference in the high-side share of paired H3K27me3 fragments, in percentage points
# Inputs  29s04 orientation weights and 29s05 MAPQ 30 signals with 29c12 library metadata
# Outputs 29_sides/tables/ side_redistribution effects, sample profiles, design matrices and unsupported comparisons
# From research/R in mariner_env run
# Rscript 29_sides/section_29s27_neighboring_shares.R

library(data.table)
setDTthreads(1L)
source("29_sides/position_shares.R")
out <- side_root
d <- side_key()
panel <- me3_panel("map30",d)
meta <- side_metadata(panel)
weights <- fread(file.path(out,"side_refit_weights.tsv.gz"))
scopes <- c("complete","within_gene")
records <- profiles <- failures <- designs <- list()

# 29s27.1  Retain a common set of loci for both sides and both distances ----
# For the observed-only test, a single empty flanking pair in any
# library or either requested band excludes the entire locus.
for (scope_name in scopes) for (chosen in bands) {
  w <- side_mass(weights[scope==scope_name & region==chosen],d)
  active <- rowSums(w)>0
  arms <- lapply(panel$values,function(values)oriented_amount(w,values))
  totals <- lapply(arms,function(x)x[,1L,]+x[,2L,])
  for (other in c("none",setdiff(bands,chosen))) for (zero in c("half","observed")) {
    areas <- if (other=="none") chosen else c(chosen,other)
    key <- data.table(scope=scope_name,region=chosen,other=other,zero=zero)
    keep <- active
    if (zero=="observed") keep <- active & rowSums(do.call(cbind,totals[areas])<=0)==0L
    key[,c("n","n_all"):=list(sum(keep),sum(active))]
    if (sum(keep)<50L || uniqueN(d$chrom[keep])<5L) {
      failures[[length(failures)+1L]] <- key
      next
    }
    mass <- rowSums(w[keep,])
    key[,retained:=sum(mass)]
    wt <- mass/sum(mass)
    chr <- d$chrom[keep]
    draw <- chromosome_draws(chr)

    # 29s27.2  Subtract a neighboring share within each measured library ----
    # The orientation and genomic weights remain fixed. Zero total
    # signal on the two sides gives a neutral share in the half rule.
    high_share <- function(band) {
      denom <- totals[[band]][keep,]
      y <- arms[[band]][keep,1L,]/denom
      y[denom==0] <- .5
      stopifnot(all(y>=0 & y<=1))
      100*y
    }
    y <- high_share(chosen)
    if (other!="none") y <- y-high_share(other)
    fits <- list()
    for (age in age_names) {
      i <- if (age=="early") 1:8 else 9:16
      s <- meta[[age]]
      fit <- fraction_fit(y[,i],wt,s,draw,chr)
      fits[[age]] <- fit
      designs[[age]] <- fit$design
      profiles[[length(profiles)+1L]] <- cbind(s[,.(sample=key,collection=as.character(collection),condition)],
                                               measure=fit$samples,age=age,key)
      records[[length(records)+1L]] <- cbind(key,age=age,fit$row)
    }
    change <- age_difference(fits$early,fits$adult)
    records[[length(records)+1L]] <- cbind(key,age="adult_minus_early",change)
  }
}

# 29s27.3  Report unsupported subsets separately from null results ----
effects <- rbindlist(records,use.names=TRUE)
if (length(failures)) missing <- rbindlist(failures) else
  missing <- effects[0,.(scope,region,other,zero,n,n_all)]
print(effects[scope=="complete" & zero=="half" & age=="adult",
             .(region,other,n,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"side_redistribution_effects.tsv"))
write_precise(rbindlist(profiles),file.path(out,"side_redistribution_samples.tsv.gz"))
write_precise(missing,file.path(out,"side_redistribution_unsupported.tsv"))
saveRDS(designs,file.path(out,"side_redistribution_designs.rds"))
cat("Saved",nrow(effects),"estimates and",nrow(missing),"unsupported comparisons in",out,"\n")
