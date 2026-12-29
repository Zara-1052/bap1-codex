# 87_activity_history/section_87t11_library_and_site_uncertainty.R
# How does uncertainty change when we resample libraries or loci?
# Unit: a whole library, a selected site within a tail or an omitted autosome.
# Inputs: 87t02 unique counts, 87t04 sample keys, 87t06 weights and 87t07 log ratios.
# Outputs: tables/library_bootstrap.tsv, site_resampling.tsv, draws.rds and draws.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t11_library_and_site_uncertainty.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/history_ratios.R")
source("87_activity_history/resample_history.R")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
sites <- load_history("audit_sites")
n <- as.matrix(load_history("matrix")[sites$full_row,samples$sample])
ratios <- read.delim(file.path(history_tables,"library_values.tsv"))
series <- audit_pairs(load_history("history_groups"),sites)
B_library <- 20000L
B_site <- 2000L
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(20261219L)

# 1. A samples libraries within age and genotype. B also fixes the
# counts in each collection. Some of these cells hold only one library,
# which severely limits the changes that resampling can produce.
cells_a <- library_cells(samples,"A")
cells_b <- library_cells(samples,"B")
print(lengths(cells_a))
print(lengths(cells_b))
specs <- ratios %>% filter(filter=="unique",grepl("late_early|minus_Zhao",analysis)) %>%
         distinct(filter,analysis,estimator)
summarize_boot <- function(y,point) {
  data.frame(point,boot_mean=mean(y),boot_sd=sd(y),boot_lo=quantile(y,.025,names=FALSE),
             boot_hi=quantile(y,.975,names=FALSE),frac_same_sign=mean(sign(y)==sign(point)))
}

# 2. Preserve the historical draw order across estimators. For each
# one begin with A and B, then draw sites only if that estimator was
# selected for the genomic check.
boots <- genomic <- draws <- hashes <- list()
for (i in seq_len(nrow(specs))) {
  tag <- specs[i,]
  name <- tag$analysis
  est <- tag$estimator
  values <- semi_join(ratios,tag,by=names(tag))
  stopifnot(identical(values$sample,samples$sample))
  fit <- age_effects(values$value,samples)
  for (scheme in c("A","B")) {
    cells <- if (scheme=="A") cells_a else cells_b
    picked <- draw_cells(cells,B_library,rng)
    labels <- samples[unlist(cells),]
    response <- matrix(values$value[picked],nrow=nrow(samples))
    results <- repeat_effects(response,labels,adjust=scheme=="B")
    id <- paste(name,est,scheme,sep="_")
    draws[[id]] <- results
    hashes[[id]] <- choice_hash(picked)
    base <- fit[fit$adjust==if (scheme=="A") "unadjusted" else "collection",]
    boots[[id]] <- bind_rows(lapply(seq_len(3L),function(j)
       data.frame(tag,scheme,term=base$term[j],summarize_boot(results[,j],base$delta[j]))))
  }
  if (!est %in% c("RoM","MoL_p1")) next
  pairs <- series[[name]]
  sites_boot <- resample_sites(n,pairs,est,B_site,rng)
  sb <- repeat_effects(sites_boot$value,samples,TRUE)
  id <- paste(name,est,"sites",sep="_")
  draws[[id]] <- sb
  hashes[[id]] <- sites_boot$hash

  # 3. Sites on the same chromosome can move together. Omit each
  # autosome in turn and renormalize the surviving weights in each
  # arm. The combined SE is a descriptive quadrature calculation.
  chrom <- sort(unique(sites$chrom),method="radix")
  omit <- sapply(chrom,function(ch) {
    keep <- sites$chrom!=ch
    reduced <- lapply(pairs,function(w) apply(w*keep,2,scale_group))
    report_ratio(n,reduced,est)
  })
  jk <- repeat_effects(omit,samples,TRUE)
  rownames(jk) <- chrom
  draws[[paste(name,est,"chr",sep="_")]] <- jk
  target <- fit[fit$adjust=="collection",]
  genomic[[id]] <- bind_rows(lapply(seq_len(3L),function(j) {
    se <- jackknife_se(jk[,j])
    data.frame(tag,term=target$term[j],point=target$delta[j],library_se=target$se[j],
               site_boot_sd=sd(sb[,j]),site_boot_lo=unname(quantile(sb[,j],.025)),
               site_boot_hi=unname(quantile(sb[,j],.975)),chrom_jackknife_se=se,
               chrom_min=min(jk[,j]),chrom_max=max(jk[,j]),
               combined_se=sqrt(target$se[j]^2+max(var(sb[,j]),se^2)))
  }))
  cat("Resampled",name,est,"\n")
}
libraries <- bind_rows(boots)
sites_summary <- bind_rows(genomic)
record <- data.frame(series=names(hashes),hash=unlist(hashes),
                     n=vapply(draws[names(hashes)],nrow,1L))
print(filter(libraries,estimator=="RoM",scheme=="A"))
print(filter(sites_summary,estimator=="RoM"))
write_precise(libraries,file.path(history_tables,"library_bootstrap.tsv"))
write_precise(sites_summary,file.path(history_tables,"site_resampling.tsv"))
write_precise(record,file.path(history_tables,"draws.tsv"))
saveRDS(draws,file.path(history_tables,"draws.rds"))
cat("Saved",sum(record$n),"bootstrap estimates and paired draws in",history_tables,"\n")
