# 29_residue/section_29re14_rotation_support.R
# Does the RNA pattern depend on which libraries confirmed the three markers?
# Unit    one gene comparison for each allowed animal assignment and eligible population
# Inputs  29re13 per-gene confirmation, expression and local responses, 29re09 previous first assignment
# Outputs 29_residue/tables/ residue_rotation assignments, failures, support and pooled weights
# From research/R in mariner_env run
# Rscript 29_residue/section_29re14_rotation_support.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_rotations.R")
out <- residue_root
d <- selected_gene("initial")
x <- readRDS(file.path(out,"rotation_panels.rds"))
original <- fread(file.path(out,"residue_genes_initial_weights.tsv.gz"))[
     selection=="confirmed" & reference=="others"]
stopifnot(identical(d$landmark,x$landmark))

# 29re14.1  Follow the first comparison against the remaining expressed genes ----
# Direct weights give each member equal mass. The matched
# comparison balances the same ten terms as 29re09. Omitting
# a gene rescales the other weights without repeating the fit.
selected <- x$panels[[1L]]$code==7L
matched <- rotation_fit(d,selected,!selected,"matched")
print(matched$stats)
print(omitting_genes(x$values[,..contrast_fields],matched$w)[,.(adult,adult_least,adult_largest)])

# 29re14.2  Test all assignments on each eligible population ----
# Only the initial split adds comparisons with two of three
# criteria satisfied. Section 29re16 repeats those comparisons
# on all 144 splits. The vector digest records duplicated sets.
passed <- failed <- registry <- list()
for (scope in c("all","located")) {
  keep <- if (scope=="all") rep(TRUE,nrow(d)) else d$at_701
  genes <- d[keep]
  values <- x$values[keep]
  if (scope=="all") values <- values[,c(contrast_fields,"body_ac","body_ub"),with=FALSE]
  stopifnot(all(is.finite(as.matrix(values))))
  for (i in seq_along(x$panels)) {
    code <- x$panels[[i]]$code[keep]
    chosen <- code==7L
    checksum <- digest::digest(as.raw(chosen),algo="sha256",serialize=FALSE)
    panels <- list(rest=list(use=!chosen,terms=character()))
    if (i==1L) for (mark in names(without_one)) {
      panels[[paste0("without_",mark)]] <- list(use=code==reference_code[mark],terms=without_one[[mark]])
    }
    for (ref in names(panels)) {
      b <- panels[[ref]]
      rules <- if (length(b$terms)) c("direct","matched","plus") else c("direct","matched")
      for (rule in rules) {
        stamp <- cbind(data.table(population=scope,reference=ref,method=rule),x$plan[i],
                       n_high=sum(chosen),n_low=sum(b$use))
        stamp[,key:=checksum]
        fit <- tryCatch(rotation_fit(genes,chosen,b$use,rule,b$terms),BalanceFailure=function(e)e)
        if (inherits(fit,"BalanceFailure")) {
          failed[[length(failed)+1L]] <- cbind(stamp,why=conditionMessage(fit))
          next
        }
        if (i==1L && ref=="rest") {
          baseline <- original[population==scope & method==rule]
          stopifnot(identical(baseline$id,genes$id10),
              max(abs(as.matrix(baseline[,.(higher,comparison)])-fit$w))<1e-8)
        }
        identifier <- paste(scope,ref,rule,sep="/")
        registry[[identifier]][[as.character(i-1L)]] <- fit$w
        passed[[length(passed)+1L]] <- cbind(stamp,fit$stats,omitting_genes(values,fit$w))
      }
    }
  }
}
accepted <- rbindlist(passed,fill=TRUE)
rejected <- rbindlist(failed)
if (!ncol(rejected)) rejected <- data.table(population=character(),reference=character(),method=character(),
                                            split=integer(),why=character())
stopifnot(nrow(accepted)+nrow(rejected)==2L*(144L*2L+9L))
print(rejected)
write_precise(accepted,file.path(out,"residue_rotation_assignments.tsv.gz"))
write_precise(rejected,file.path(out,"residue_rotation_unsupported.tsv"))
saveRDS(registry,file.path(out,"rotation_split_weights.rds"))

# 29re14.3  Pool the main contrast only with a complete set of rotations ----
# Distinct rotations yielding the same target genes are still
# part of the specified average. Their number is reported separately.
support <- accepted[,.(n=.N,n_unique=uniqueN(key),min_high=min(n_high),max_high=max(n_high),
                       min_ess=min(upper_ess),max_weight=max(max_weight)),by=rotation_keys]
print(support[reference=="rest"])
pooled <- list()
for (i in seq_len(nrow(support))) {
  tag <- support[i]
  if (tag$reference=="rest" && tag$n<144L) next
  genes <- if (tag$population=="all") d else d[at_701==TRUE]
  members <- registry[[paste(tag$population,tag$reference,tag$method,sep="/")]]
  stopifnot(length(members)==tag$n)
  w <- Reduce("+",members)/length(members)
  stopifnot(min(chromosome_totals(w,genes$chrom,chromosome_draws(genes$chrom)))>0)
  pooled[[length(pooled)+1L]] <- cbind(tag[,..rotation_keys],genes[,.(landmark,id10)],
                                         higher=w[,1],comparison=w[,2])
}
write_precise(support,file.path(out,"residue_rotation_support.tsv"))
write_precise(rbindlist(pooled),file.path(out,"residue_rotation_weights.tsv.gz"))
cat("Saved",nrow(accepted),"supported and",nrow(rejected),"unsupported fits in",out,"\n")
