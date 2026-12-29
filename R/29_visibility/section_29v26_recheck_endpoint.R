# 29_visibility/section_29v26_recheck_endpoint.R
# Can the original increase and endpoint decisions be recovered under a different parameterization?
# Unit    one fitted adult window, then one gene or acquisition group
# Inputs  29r11–14 full adult models, 29c09 library metadata, 29j rosters and 29v25 endpoint ratios
# Outputs 29_visibility/tables/ endpoint_review_groups, models, designs, calls and decision diagnostics
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v26_recheck_endpoint.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_visibility/tables"
raw <- "29_raw/tables/precision"
active <- fread(file.path(raw,"raw_adult_active_map30.tsv.gz"))
controls <- fread(file.path(raw,"raw_adult_reference_map30.tsv.gz"))
samples <- fread(file.path(raw,"raw_adult_samples.tsv"))
meta <- fread("29_coding/tables/coding_adult_libraries.tsv")
primary <- fread("29_joint/tables/joint_sites_all.tsv.gz")
d <- fread(file.path(out,"endpoint_mask_sites.tsv.gz"))
summary <- fread(file.path(out,"endpoint_mask_groups.tsv"))
counts <- fread(file.path(out,"endpoint_mask_counts.tsv.gz"))
set.seed(343719L)

# 29v26.1  Restore full-depth counts and a separate calibration sample ----
# Fit all 9,132 original candidate windows passing the pooled
# threshold. The full candidate count still defines the multiple
# testing family. Match by identifier before restricting to 4,752.
s <- samples[match(meta$key,key)]
ids <- s$key
mutation <- s$condition=="mut"
stopifnot(identical(ids,meta$key),identical(mutation,rep(c(FALSE,TRUE),each=4L)),
         all(s$map30==meta$map30),identical(s$collection_date,meta$collection),
         nrow(active)==9132L,setequal(primary$landmark,d$landmark),!anyDuplicated(d$landmark),
         !anyDuplicated(counts$landmark),!anyDuplicated(active$landmark))
mat <- as.matrix(active[,..ids])
rownames(mat) <- active$landmark
enrolled <- rowSums(mat)>=15L
observed <- mat[enrolled,]
calibrate <- function(v) {
  median <- apply(v,2,median)
  scaled <- sweep(v,2,median,"/")
  threshold <- quantile(rowMeans(scaled[,!mutation]),.1,names=FALSE)
  median*threshold
}
expected <- calibrate(as.matrix(controls[held==FALSE,..ids]))
collection <- factor(s$collection_date)
designs <- list(difference=model.matrix(~0+collection+mutation),
                endpoint=cbind(control=1*(!mutation),mutant=1*mutation))
offset <- list(difference=s$map30,endpoint=expected)
for (tag in names(designs)) {
  print(designs[[tag]])
  write_precise(cbind(s[,.(key,condition,collection_date)],depth=offset[[tag]],as.data.table(designs[[tag]])),
             file.path(out,paste0("endpoint_design_",tag,".tsv")))
}

# 29v26.2  Refit both robust quasi-likelihood models ----
# Estimate change using calendar indicators instead of a common
# intercept and date contrasts. The other model tests a mutant
# mean relative to the fixed reference. Read its fitted mean in
# the first mutant library to allow a zero fitted endpoint.
difference <- fread(file.path(raw,"raw_adult_change.tsv.gz"))[mode=="map30" & population=="active" &
          model=="date" & scale=="depth" & filter=="pooled"]
level <- fread(file.path(raw,"raw_adult_level.tsv.gz"))[mode=="map30" & reference=="primary" & quantile==.1]
models <- calls <- list()
for (test in names(designs)) {
  x <- designs[[test]]
  colnames(x) <- paste0("term",seq_len(ncol(x)))
  fit <- glmQLFit(observed,design=x,lib.size=offset[[test]],robust=TRUE,legacy=FALSE)
  result <- glmQLFTest(fit,coef=ncol(x))$table
  p <- result$PValue
  fdr <- p.adjust(p,"BH",n=nrow(mat))
  if (test=="difference") {
    effect <- result$logFC
    target <- difference$logFC
    probability <- difference$PValue
    old_fdr <- difference$FDR
    stopifnot(identical(difference$landmark,rownames(observed)))
    labels <- c("gain","loss")
  } else {
    effect <- fit$fitted.values[,5L]/expected[5L]-1
    target <- level$level/level$cutoff-1
    probability <- level$p
    old_fdr <- level$FDR
    stopifnot(identical(level$landmark,rownames(observed)))
    labels <- c("above","below")
  }
  rows <- data.table(landmark=rownames(observed),test=test,effect,p,fdr,
       high=fdr<.05 & effect>0,low=fdr<.05 & effect<0)
  i <- match(d$landmark,rows$landmark)
  positive <- !is.na(i) & rows$high[i]
  negative <- !is.na(i) & rows$low[i]
  stopifnot(identical(positive,d[[labels[1]]]),identical(negative,d[[labels[2]]]))
  diagnostic <- data.table(test,n=nrow(mat),fitted=nrow(rows),tested_here=sum(!is.na(i)),
      high=sum(positive),low=sum(negative),missing=sum(is.na(i)),
      p_error=max(abs(p-probability)),fdr_error=max(abs(fdr-old_fdr)),tested_error=max(abs(effect-target)))
  if (max(diagnostic[,.(p_error,fdr_error,tested_error)])>1e-6) stop("Recheck ",test)
  models[[test]] <- diagnostic
  calls[[test]] <- rows
}
d[,untested:=!landmark %in% calls$difference$landmark]
stopifnot(identical(calls$difference$landmark,calls$endpoint$landmark))
write_precise(rbindlist(calls),file.path(out,"endpoint_review_calls.tsv.gz"))
write_precise(rbindlist(models),file.path(out,"endpoint_review_models.tsv"))

# 29v26.3  Rebuild the reference denominator under each mapping ----
# Compare t intervals on four equally weighted library scores.
# The all-four and four-library-mean rules can disagree.
groups <- list(all=rep(TRUE,nrow(d)),low_gains=d$gain & d$below,three_mark=d$three_mark,
               other_genes=d$gene_panel & !d$three_mark,new_peaks=d$new_site)
audit <- rbindlist(lapply(groups,function(use) d[use,.(n=.N,increase=sum(gain),decrease=sum(loss),
   no_direction=sum(!gain & !loss & !untested),untested=sum(untested),below=sum(below),above=sum(above),
   uncertain=sum(!above & !below & !untested))]),idcol="group")
print(audit)
write_precise(audit,file.path(out,"endpoint_review_groups.tsv"))
targets <- match(d$landmark,counts$landmark)
refs <- match(controls[held==FALSE,landmark],counts$landmark)
stopifnot(!anyNA(c(targets,refs)),length(refs)==11393L,!length(intersect(targets,refs)))
recovered <- list()
for (name in c("original","hard","full")) {
  fields <- paste(name,ids,sep="_")
  v <- as.matrix(counts[,..fields])
  boundary <- calibrate(v[refs,])
  if (name=="original") stopifnot(max(abs(boundary-expected))<1e-10,
          all(v[targets,]==mat[d$landmark,]))
  ratio <- sweep(v[targets,mutation],2L,boundary[mutation],"/")
  stopifnot(max(abs(rowMeans(ratio)-d[[paste0(name,"_mut")]]))<1e-10)
  for (label in names(groups)) {
    z <- ratio[groups[[label]],,drop=FALSE]
    fit <- t.test(colMeans(z))
    prior <- summary[profile==name & reference=="primary" & group==label & condition=="mut"]
    stopifnot(nrow(prior)==1L,nrow(z)==prior$n,prior$below==sum(rowMeans(z)<1),
       prior$below_in_all_four==sum(apply(z,1L,max)<1))
    limits <- c(prior$mean,prior$low,prior$high)
    found <- c(fit$estimate,fit$conf.int)
    stopifnot(max(abs(found-limits))<1e-10)
    recovered[[length(recovered)+1L]] <- data.table(profile=name,group=label,
       n=nrow(z),mean=found[1],low=found[2],high=found[3],largest_error=max(abs(limits-found)))
  }
}
write_precise(rbindlist(recovered),file.path(out,"endpoint_interval_checks.tsv"))
cat("Saved separate model and calibration checks in",out,"\n")
print(sessionInfo())
