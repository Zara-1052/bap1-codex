# 29_normal_reference/section_29no10_matched_effects.R
# After matching the mature reference, is the H3K27me1 change accompanied by a reciprocal H3K27me3 change?
# Unit    one weighted upper-minus-lower measurement per Bap1 library
# Inputs  29no05 library key, 29no06 transformed profiles and 29no09 complete four-pair weight sets
# Outputs 29_normal_reference/tables/ normal_matched samples, effects and chromosome draws
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no10_matched_effects.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_matching.R")
out <- normal_root
panels <- readRDS(file.path(out,"population_profiles.rds"))
comparisons <- readRDS(file.path(out,"pooled_assignments.rds"))
roster <- fread(file.path(out,"normal_course_sources.tsv"))
outcomes <- c("me1","early","adult")
draws <- chromosome_draws(panels$sites$records$chrom)
saveRDS(draws,file.path(out,"chromosome_draws.rds"))

# 29no10.1  Begin with the direct site contrast in a single assay ----
# Subtract the lower quarter from the upper within each
# library. Then subtract control from mutant. The P94-matched
# version uses the other reference sample for each assignment.
labels <- rbindlist(lapply(comparisons,"[[","label"))
print(labels[,.(sets=.N),by=.(population,scale)])
index <- which(labels$population=="sites" & labels$scale=="density" & labels$rule=="normal")
w <- comparisons[[index]]$w
me1 <- panels$sites$levels$density$me1
s <- roster[mark=="me1"]
levels <- crossprod(w,me1)
difference <- levels[1,]-levels[2,]
print(cbind(s,upper=levels[1,],lower=levels[2,],contrast=difference))
print(reference_fit(difference,s)$row)

# 29no10.2  Respect control collections used for balance ----
# Holding a collection out of matching permits testing
# H3K27me1 there. Early and adult H3K27me3 are separate assays
# and retain all their samples. The same 3,000 chromosome
# resamples are used for all arms and outcomes.
contrast <- function(y,w,chrom) {
  population_contrast(y,w[,1],w[,2],chrom,draws,statistic="difference")
}
estimates <- samples <- list()
for (comparison in comparisons) {
  tag <- comparison$label
  panel <- panels[[tag$population]]
  keys <- if (tag$population=="long") panel$records$id else panel$records$landmark
  stopifnot(identical(keys,comparison$key))
  measured <- panel$levels[[tag$scale]]
  base <- which(labels$population==tag$population & labels$scale==tag$scale & labels$rule=="raw")
  raw <- comparisons[[base]]
  stopifnot(identical(comparison$key,raw$key))
  for (method in c("original","minus_unadjusted")) {
    if (method=="minus_unadjusted" && tag$rule=="raw") next
    fits <- list()
    for (assay in outcomes) {
      s <- roster[mark==assay]
      if (assay=="me1" && tag$held_me1!="both") s <- s[age==tag$held_me1]
      y <- measured[[assay]][,s$key,drop=FALSE]
      pair <- contrast(y,comparison$w,panel$records$chrom)
      # Assess how much matching changed the result. Pair each
      # measurement with the unadjusted estimate on those very
      # same observations before fitting the genotype contrast.
      if (method=="minus_unadjusted") {
        original <- contrast(y,raw$w,panel$records$chrom)
        pair <- profile_difference(pair,original)
      }
      fit <- reference_fit(pair$value,s,pair$boot)
      fits[[assay]] <- fit
      id <- cbind(tag,comparison=method,outcome=assay)
      estimates[[length(estimates)+1L]] <- cbind(id,fit$row)
      samples[[length(samples)+1L]] <- cbind(id,s[,.(sample=key,collection,sex,condition)],contrast=pair$value)
    }
    # The interaction measures adult minus early H3K27me3.
    # These ages use different animals, so add the fitted
    # sampling variances and retain paired chromosome draws.
    age <- reference_age(fits$early,fits$adult)
    estimates[[length(estimates)+1L]] <- cbind(tag,comparison=method,outcome="adult_minus_early",age)
  }
}
effects <- rbindlist(estimates,use.names=TRUE)
print(effects[comparison=="original" & scale=="density" & outcome=="me1",
              .(population,rule,held_me1,estimate,low,high,df,chr_low,chr_high)])
print(effects[scale=="density" & rule=="normal" & comparison=="minus_unadjusted",
               .(population,outcome,estimate,low,high)])
write_precise(rbindlist(samples),file.path(out,"normal_matched_samples.tsv.gz"))
write_precise(effects,file.path(out,"normal_matched_effects.tsv"))
cat("Saved",nrow(effects),"library contrasts and age interactions in",out,"\n")
