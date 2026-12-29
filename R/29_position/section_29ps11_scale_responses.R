# 29_position/section_29ps11_scale_responses.R
# Does the H3K27me3 effect change when the high position is chosen by rank?
# Unit    a gene-specific share or ordering score in one sample and one selection scale
# Inputs  29ps10 assignments, 29c12–15 sample counts and widths, optional 29ps10b historical assignments
# Outputs 29_position/tables/exposure/ age-specific H3K27me3 estimates, paired differences, samples and tie shares
# From research/R in mariner_env run
# Rscript 29_position/section_29ps11_scale_responses.R

library(data.table)
setDTthreads(1L)
source("29_position/scale_outcomes.R")
out <- scale_root
data <- position_data("initial")
counts <- age_counts(data)

# 29ps11.1  Compare high-side share and high-side preference ----
# Cross-multiply counts and opposite widths so exact ties
# get 50 on the order scale even for unequal block lengths.
# Otherwise score 100 for higher and zero for lower.
pairs <- readRDS(paste0(scale_file(),"pairs.rds"))
example <- pairs[method=="usual" & split==0L]
h <- match(example$high,data$blocks$block)
l <- match(example$low,data$blocks$block)
values <- count_fraction(counts$adult,data$blocks$bp,h,l)
print(head(cbind(example[,.(id,high,low)],high_count=counts$adult[h,1L],low_count=counts$adult[l,1L],
     high_bp=data$blocks$bp[h],low_bp=data$blocks$bp[l],share=values$share[,1L],order=values$order[,1L])))

# 29ps11.2  Compare with the usual scale using paired library differences ----
# The earlier 1,450-gene result exists for the two logarithms
# alone. It is deliberately excluded from the main analysis.
versions <- "common"
if (file.exists(paste0(scale_file("earlier"),"pairs.rds"))) versions <- c(versions,"earlier")
for (version in versions) {
  prefix <- scale_file(version)
  positions <- readRDS(paste0(prefix,"pairs.rds"))
  available <- positions[,.(rotations=uniqueN(split)),by=method][rotations==36L,method]
  stopifnot(available[1L]=="usual")
  estimates <- samples <- list()
  for (label in available) {
    result <- measure_extremes(positions[method==label],data,counts)
    if (label=="usual") baseline <- result$assays
    for (measure in c("share","ordering")) {
      for (comparison in c("absolute","minus_usual")) {
        if (comparison=="minus_usual" && label=="usual") next
        id <- data.table(method=label,n=nrow(result$genes),statistic=measure,comparison=comparison)
        fits <- list()
        for (age in age_names) {
          s <- data$samples[[age]]
          fit <- result$assays[[measure]][[age]]
          if (comparison=="minus_usual") fit <- compare_match(fit,baseline[[measure]][[age]],s)
          fits[[age]] <- fit
          key <- cbind(id,age=age)
          estimates[[length(estimates)+1L]] <- cbind(key,fit$row)
          samples[[length(samples)+1L]] <- cbind(s[,.(key,condition,collection,sex)],score=fit$samples,
                                       tie_fraction=result$ties[[age]],key)
        }
        estimates[[length(estimates)+1L]] <- cbind(id,age="adult_minus_early",
                                                     age_difference(fits$early,fits$adult))
      }
    }
  }
  effects <- rbindlist(estimates,fill=TRUE)
  print(effects[statistic=="share",.(method,n,comparison,age,estimate,low,high,chr_low,chr_high)])
  write_precise(effects,paste0(prefix,"estimates.tsv"))
  write_precise(rbindlist(samples),paste0(prefix,"samples.tsv.gz"))
}
if (length(versions)==2L) {
  # 29ps11.3  Isolate the effect of removing the tied gene ----
  key <- c("method","statistic","comparison","age")
  prior <- fread(paste0(scale_file("earlier"),"estimates.tsv"),dec=".")
  current <- fread(paste0(scale_file(),"estimates.tsv"),dec=".")
  differences <- merge(prior,current,by=key,suffixes=c("_earlier","_common"))
  differences[,shift:=estimate_common-estimate_earlier]
  differences[,changed_interval:=(low_common>0)!=(low_earlier>0) | (high_common<0)!=(high_earlier<0)]
  print(differences[,.(rows=.N,largest_shift=max(abs(shift)),changed=sum(changed_interval))])
  write_precise(differences,file.path(out,"earlier/omission_impact.tsv"))
}
cat("Saved position-scale effects and samples in",out,"\n")
