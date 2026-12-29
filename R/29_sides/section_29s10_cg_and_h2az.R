# 29_sides/section_29s10_cg_and_h2az.R
# Do DNA modification and H2A.Z change on the same side as H3K36me2?
# Unit    one paired-side comparison, coverage requirement, age or run, and assay
# Inputs  29s09 paired DNA and variant signals, 29s02 and 29s04 side weights
# Outputs 29_sides/tables/ side_dna and side_variant effects and library measurements
# From research/R in mariner_env run
# Rscript 29_sides/section_29s10_cg_and_h2az.R

library(data.table)
setDTthreads(1L)
source("29_sides/dna_panels.R")
out <- side_root
d <- fread(file.path(out,"side_measures.tsv.gz"))
panels <- side_dna(d)
weights <- k36_comparisons()
groups <- split(weights,by=c("scope","region","model","frac"),sorted=TRUE)
thresholds <- c(1L,10L,30L)

# 29s10.1  Locate both flanks and apply one CpG requirement to both ----
# A threshold on the fewer available CpGs retains each pair intact.
# Keep the support mass before reweighting. Check post-filter control
# imbalance at the distance that set the orientation.
example <- weights[scope=="complete" & model=="local" & frac==.25 & region=="outer"]
outer <- panels$outer
available <- pmin(outer$left$ncg,outer$right$ncg)
print(paired_sides(example,d,available>=10L)$stats)
print(head(d[available<10L,.(landmark,chrom,center)],3L))

# 29s10.2  Estimate selected minus opposite, then mutant minus control ----
# H2A.Z does not require common CpGs. Compare its ratio of pooled
# means and mean of log differences at the original orientation.
# For DNA compute weighted percentages for each modification. The
# change in their sum and the pooled age comparison remain separate.
dna <- pools <- variant <- libraries <- list()
for (x in groups) {
  band <- x$region[1L]
  match <- x$model[1L]
  scope <- x$scope[1L]
  frac <- x$frac[1L]
  where <- if (scope=="complete" && match=="local" && frac==.25) bands else band
  w <- side_mass(x,d)
  fields <- side_field(band,c("ub_d","ac_d","gc"))
  for (zone in where) {
    key <- data.table(group=scope,assign=band,where=zone,match=match,frac=frac)
    y <- panels[[zone]]
    h2az <- variant_effects(y,w)
    variant[[length(variant)+1L]] <- cbind(key,h2az$effects)
    libraries[[length(libraries)+1L]] <- cbind(key,h2az$samples)
    for (minimum in thresholds) {
      enough <- pmin(y$left$ncg,y$right$ncg)>=minimum
      selected <- paired_sides(x,d,enough)
      i <- selected$use
      b <- selected$w
      stopifnot(!is.null(b))
      shift <- colSums((b[,2L]-b[,1L])*as.matrix(d[i,..fields]))
      support <- selected$stats[,.(n,n_before=n0,support,ess)]
      details <- cbind(key,support,ub=shift[1L],ac=shift[2L],gc=shift[3L],min_cg=minimum)
      for (mark in c("mc","hmc","sum")) {
        arms <- oriented_pair(b,y$left[[mark]][i,],y$right[[mark]][i,])
        high <- 100*colSums(arms$upper)
        low <- 100*colSums(arms$lower)
        stopifnot(all(is.finite(high+low)))
        dna[[length(dna)+1L]] <- cbind(details,base=mark,dna_effects(high,low))
        pools[[length(pools)+1L]] <- cbind(details,base=mark,data.table(
            sample=dna_roster$sample_id,upper=high,lower=low,contrast=high-low))
      }
    }
  }
}
effects <- rbindlist(dna)
print(effects[group=="complete" & match=="local" & frac==.25 & where==assign & min_cg==10L &
              scope=="adult",.(where,base,n,support,estimate,low,high)])
write_precise(effects,file.path(out,"side_dna_effects.tsv.gz"))
write_precise(rbindlist(pools),file.path(out,"side_dna_libraries.tsv.gz"))
write_precise(rbindlist(variant),file.path(out,"side_variant_effects.tsv"))
write_precise(rbindlist(libraries),file.path(out,"side_variant_libraries.tsv.gz"))
cat("Saved",nrow(effects),"DNA effects and",nrow(rbindlist(variant)),"H2A.Z estimates in",out,"\n")
