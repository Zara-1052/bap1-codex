# 29_coding/section_29c25_omission_effects.R
# Do the early and adult H3K27me3 contrasts persist without the most influential genes or called peaks?
# Unit    a retained subset of matched genes measured in the original or held-out libraries
# Inputs  29c24 gene-level high and low arm signals and deletion ranks, 29c18 effects
# Outputs 29_coding/tables/within_influence_effects.tsv, support flags and actual chromosome draws
# From research/R in mariner_env run
# Rscript 29_coding/section_29c25_omission_effects.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_influence.R")
out <- study_tables
source <- readRDS(file.path(out,"gene_influence.rds"))
genes <- source$genes
draws <- chromosome_draws(genes$chrom)
n <- nrow(genes)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29c25.1  Construct the prespecified omissions in gene order ----
# Dropping a large deletion effect differs from dropping a gene with
# high baseline coverage. Use the other adult half when choosing from
# baseline signal alone. Preserve the ordering of ties inside a rule.
tests <- list()
define_set <- function(field,test,take,genome=TRUE,half="all") {
  list(feature=field,test=test,selected=take,genome=genome,evaluation=half)
}
tests[[1L]] <- define_set("all","all",rep(TRUE,n))
for (field in c("adult_deletion","interaction_deletion","adult_amount","adult_control","adult_mutant","mass")) {
  value <- genes[[field]]
  if (endsWith(field,"deletion")) value <- abs(value)
  index <- order(-value,method="radix")
  for (k in c(1,2,5,10,25,50,100,ceiling(.1*n),ceiling(.25*n))) {
    keep <- rep(TRUE,n)
    keep[index[seq_len(k)]] <- FALSE
    tests[[length(tests)+1L]] <- define_set(field,paste0("drop",k),keep,k %in% c(2,5,50,ceiling(.1*n)))
  }
}
flags <- c("adult_ctrl_bp_any","adult_mut_bp_any","adult_ever_any","adult_new_any","adult_ever_all",
           "adult_new_all","ac_ever_any","ub_ever_any","in_701")
for (field in flags) for (state in c(FALSE,TRUE)) {
  take <- genes[[field]]==state
  if (sum(take)>=20L)
    tests[[length(tests)+1L]] <- define_set(field,if (state) "present" else "absent",take)
}
for (half in names(halves)) {
  index <- order(-genes[[paste0("adult_baseline_",half)]],method="radix")
  for (f in c(.10,.25)) {
    selected <- rep(FALSE,n)
    selected[index[seq_len(ceiling(f*n))]] <- TRUE
    for (upper in c(TRUE,FALSE)) {
      tests[[length(tests)+1L]] <- define_set(paste0("start_",half),paste0(if (upper) "upper" else "rest",f*100),
                selected==upper,TRUE,opposite[[half]])
    }
  }
}
support <- as.data.table(lapply(tests,"[[","selected"))
setnames(support,vapply(tests,function(x) paste(x$feature,x$test,sep="_"),""))
fwrite(cbind(genes[,.(id,chrom)],support),file.path(out,"influence_membership.tsv.gz"),sep="\t")
saveRDS(draws,file.path(out,"influence_draws.rds"))

# 29c25.2  Sum weighted signal over retained genes before fitting ----
# Within each library the same factor would rescale both arms, so
# no extra normalization enters the log2 ratio. Use the original date
# and sex design, the unpaired alternative, and chromosome draws
# where the source requested them.
fit_subset <- function(label,rule) {
  indices <- if (rule$evaluation=="all") 1:8 else halves[[rule$evaluation]]
  arms <- source$signals[[label]][,,indices]
  metadata <- source$samples[[label]][indices]
  high <- arms[,1L,]*rule$selected
  low <- arms[,2L,]*rule$selected
  values <- log2(colSums(high)/colSums(low))
  half <- length(values)%/%2L
  a <- values[seq_len(half)]
  b <- values[half+seq_len(half)]
  design <- library_design(metadata)
  fit <- lm.fit(design,values)
  variance <- tail(diag(solve(crossprod(design))),1)*sum(fit$residuals^2)/fit$df.residual
  estimate <- mean(b-a)
  stopifnot(abs(tail(fit$coefficients,1)-estimate)<1e-8)
  bounds <- qt(.975,fit$df.residual)*sqrt(variance)
  unpaired <- welch_limits(list(a,b),c(-1,1))
  interval <- rep(NA_real_,2L)
  genomic <- NULL
  if (rule$genome) {
    numerator <- chromosome_totals(high,genes$chrom,draws)
    denominator <- chromosome_totals(low,genes$chrom,draws)
    valid <- rowSums(numerator<=0 | denominator<=0)==0L
    stopifnot(mean(valid)>.99)
    genomic <- rep(NA_real_,nrow(draws))
    genomic[valid] <- group_change(log2(numerator[valid,]/denominator[valid,]))
    interval <- probability_limits(genomic[valid])
  }
  row <- data.table(estimate,variance=as.numeric(variance),df=fit$df.residual,low=estimate-bounds,high=estimate+bounds,
       unpaired_low=unpaired[1],unpaired_high=unpaired[2],chr_low=interval[1],chr_high=interval[2],
       first=mean(a),second=mean(b))
  list(row=row,genome=genomic,groups=list(a,b))
}
assess <- function(rule) {
  a <- fit_subset("early",rule)
  b <- fit_subset("adult",rule)
  keys <- data.table(feature=rule$feature,test=rule$test,n=sum(rule$selected),mass=sum(genes$mass[rule$selected]),
                evaluation=rule$evaluation,n_chrom=uniqueN(genes$chrom[rule$selected]))
  # Intersect the valid chromosome resamples before subtracting the
  # two ages. No genomic uncertainty is reported for other sets.
  if (rule$genome) {
    valid <- is.finite(a$genome) & is.finite(b$genome)
    stopifnot(mean(valid)>.99)
    a$genome <- a$genome[valid]
    b$genome <- b$genome[valid]
  }
  interaction <- age_difference(a,b)
  values <- rbindlist(list(early=a$row,adult=b$row,adult_minus_early=interaction),idcol="outcome")
  cbind(keys,values)
}
results <- parallel::mclapply(tests,assess,mc.cores=workers)
stopifnot(all(vapply(results,is.data.frame,TRUE)))
effects <- rbindlist(results)
reference <- fread(stage_name("within_orientation","effects"))[mode=="map30" & area=="internal" &
                     driver=="k36" & match=="sequence" & measure=="ratio"]
first <- effects[feature=="all"]
stopifnot(max(abs(first$estimate-reference$estimate[match(first$outcome,reference$readout)]))<1e-8)
print(effects[feature %in% c("all","adult_deletion","adult_ever_any") &
      test %in% c("all","drop2","drop50","absent","present"),.(feature,test,n,outcome,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"within_influence_effects.tsv"))
cat("Saved",length(tests),"omission and annotation comparisons under",out,"\n")
