# 29_residue/section_29re16_one_more_mark.R
# Does confirming the third mark distinguish genes already meeting two criteria?
# Unit    one full three-mark gene set compared with each two-mark set under each partition
# Inputs  29re13 measured profiles and assignment codes, 29re14 first-split comparisons
# Outputs 29_residue/tables/ residue_increment direct estimates, support, partitions, failures and weights
# From research/R in mariner_env run
# Rscript 29_residue/section_29re16_one_more_mark.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_rotations.R")
out <- residue_root
d <- selected_gene("initial")
x <- readRDS(file.path(out,"rotation_panels.rds"))
codes <- fread(file.path(out,"residue_rotation_codes.tsv.gz"))
initial <- fread(file.path(out,"residue_rotation_weights.tsv.gz"))[population=="all"]
functions <- x$values[,..contrast_fields]
rules <- c("direct","matched","plus")
stopifnot(identical(d$id10,codes$id10),identical(d$landmark,x$landmark))
draws <- chromosome_draws(d$chrom)

# 29re16.1  Count all gene patterns even if matching is infeasible ----
# The unconfirmed group includes sites with no consistent
# change as well as those passing the opposite criteria. Compare
# each only with the same two confirmed measurements.
direct <- passed <- failed <- registry <- separated <- list()
for (mark in names(reference_code)) {
  for (i in seq_along(x$panels)) {
    panel <- x$panels[[i]]
    stopifnot(all(panel$code==codes[[paste0("code_",i-1L)]]))
    selected <- panel$code==7L
    other <- panel$code==reference_code[[mark]]
    stopifnot(any(selected),any(other))
    tag <- cbind(contrast=mark,x$plan[i],n_high=sum(selected),n_low=sum(other))
    difference <- colMeans(functions[selected])-colMeans(functions[other])
    direct[[length(direct)+1L]] <- cbind(tag,
       down_high=sum(d$adult_genotype_down[selected]),down_low=sum(d$adult_genotype_down[other]),
       opposite=sum(other & panel$reverse[,mark]),one_of_two=sum(other & panel$once[,mark]),
       as.data.table(as.list(difference)))

    # 29re16.2  Add the two shared changes to the adjustment ----
    # The plus specification matches the measured changes
    # corresponding to the two marks the groups share.
    for (rule in rules) {
      stamp <- cbind(tag,method=rule)
      fit <- tryCatch(rotation_fit(d,selected,other,rule,without_one[[mark]]),BalanceFailure=function(e)e)
      if (inherits(fit,"BalanceFailure")) {
        failed[[length(failed)+1L]] <- cbind(stamp,why=conditionMessage(fit))
        if (!is.null(fit$margin))
          separated[[length(separated)+1L]] <- cbind(stamp,minimum_margin=fit$margin,native=fit$native,
                data.table(term=fit$terms,coefficient=fit$beta))
        next
      }
      if (i==1L) {
        original <- initial[reference==paste0("without_",mark) & method==rule]
        stopifnot(identical(original$landmark,d$landmark),
            max(abs(fit$w-as.matrix(original[,.(higher,comparison)])))<1e-8)
      }
      sensitivity <- omitting_genes(functions,fit$w)
      if (rule=="direct")
        stopifnot(max(abs(as.numeric(sensitivity[,..contrast_fields])-difference))<1e-8)
      passed[[length(passed)+1L]] <- cbind(stamp,fit$stats,sensitivity)
      registry[[paste(mark,rule,sep="/")]][[as.character(i-1L)]] <- fit$w
    }
  }
}
unadjusted <- rbindlist(direct)
fits <- rbindlist(passed)
errors <- rbindlist(failed)
if (!ncol(errors)) errors <- data.table(contrast=character(),split=integer(),method=character(),why=character())
stopifnot(nrow(fits)+nrow(errors)==length(x$panels)*length(reference_code)*length(rules),
          nrow(unadjusted)==length(x$panels)*length(reference_code))
print(errors[,.N,by=.(contrast,method,why)])
prefix <- file.path(out,"residue_increment_")
write_precise(unadjusted,paste0(prefix,"direct.tsv"))
write_precise(fits,paste0(prefix,"partitions.tsv.gz"))
write_precise(errors,paste0(prefix,"unsupported.tsv"))
saveRDS(registry,paste0(prefix,"split_weights.rds"))
if (length(separated)) {
  log <- rbindlist(separated)
  print(unique(log[,.(contrast,split,method,minimum_margin,native)]))
  write_precise(log,paste0(prefix,"separation.tsv"))
}

# 29re16.3  Preserve every supported range before requiring all splits ----
# A single unsupported partition prevents a pooled estimate.
# The diagnostic counts ask how often the direction stays
# negative after dropping even the most influential observation.
measures <- c("n_high","n_low","upper_ess","lower_ess","adult","age","down","adult_largest")
weights <- summaries <- list()
for (mark in names(reference_code)) for (rule in rules) {
  g <- fits[contrast==mark & method==rule]
  members <- registry[[paste(mark,rule,sep="/")]]
  stopifnot(length(members)==nrow(g))
  key <- data.table(criterion=mark,method=rule)
  summary <- cbind(key,available=nrow(g),planned=length(x$panels))
  if (nrow(g)) {
    for (field in measures) {
      value <- g[[field]]
      summary[,(paste0(field,c("_minimum","_median","_maximum"))):=list(min(value),median(value),max(value))]
    }
    summary[,adult_negative:=sum(g$adult<0)]
    summary[,age_negative:=sum(g$age<0)]
    summary[,adult_negative_after_omitting_any_one:=sum(g$adult_largest<0)]
  }
  summaries[[length(summaries)+1L]] <- summary
  if (length(members)!=length(x$panels)) next
  w <- Reduce("+",members)/length(members)
  stopifnot(min(chromosome_totals(w,d$chrom,draws))>0)
  weights[[length(weights)+1L]] <- cbind(key,d[,.(landmark,id10)],higher=w[,1L],comparison=w[,2L])
}
support <- rbindlist(summaries,fill=TRUE)
print(support[,.(criterion,method,available,adult_negative,adult_negative_after_omitting_any_one)])
write_precise(support,paste0(prefix,"support.tsv"))
write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
cat("Saved",nrow(unadjusted),"direct comparisons and",length(weights),"supported pooled designs in",out,"\n")
