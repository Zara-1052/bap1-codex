# Rscript verification/external/check_47r.R
# Raw fitted and displayed effects from a Cholesky ridge. Allow one
# decimal step at ten digits or 1e-10 absolute. Require identical signs
# of held-out effects and gains, assignment keys and context variables.
source("verification/core/compare.R")
source("shared/precision.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
out <- "verification/external"
checks <- list()
for (type in c("scores","increments","predictions")) {
  file <- paste0("conditional_",type,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  fields <- switch(type,scores=c("q2","rho"),increments="q2_gain",predictions=setdiff(names(x),c("id","chrom")))
  checks[[type]] <- compare_tables(x,y,type,numeric_fields=fields,atol=1e-10,rtol=1e-9)
  key <- paste0(type,"_sign")
  checks[[key]] <- compare_tables(as.data.frame(sign(x[fields])),as.data.frame(sign(y[fields])),key)
}
save_comparison(do.call(rbind,checks),file.path(out,"47r.tsv"))

# Use the two 47l exchanges, varying only the zero-rank correction.
# Include full-precision predictions, ancestry of assignment fields
# and every threshold comparison that can receive a changed input.
corrected <- "47_progression/rank_ties"
files <- c("switch_genes.tsv.gz","switch_characteristics.tsv","switch_rna.tsv",
           "all_quintiles.tsv.gz","switch_quintiles.tsv.gz","switch_extremes.tsv",
           "switch_forecast.tsv","conditional_scores.tsv.gz","conditional_predictions.tsv.gz",
           "conditional_increments.tsv.gz")
impact <- list()
for (file in files) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(corrected,file))
  stopifnot(identical(dim(x),dim(y)),identical(names(x),names(y)))
  tab <- compare_tables(y,x,file)
  for (column in tab$field[tab$changed>0]) {
    a <- x[[column]]
    b <- y[[column]]
    stopifnot(is.numeric(a),is.numeric(b),identical(is.na(a),is.na(b)))
    different <- which(a!=b)
    if (file=="switch_characteristics.tsv") stopifnot(all(x$panel[different]=="remaining"))
    if (file=="switch_genes.tsv.gz") stopifnot(!any(x$early_class[different]))
    if (file=="switch_extremes.tsv") stopifnot(all(sign(a)==sign(b)))
    impact[[paste(file,column)]] <- data.frame(file,column,row=different,earlier=a[different],exact=b[different])
  }
}
diff <- do.call(rbind,impact)
print(table(diff$file))
write_precise(diff,file.path(out,"47l2_changes.tsv"))
for (file in c("forecast.rds","conditional.rds")) {
  x <- readRDS(file.path(tables,file))
  y <- readRDS(file.path(corrected,file))
  stopifnot(identical(names(x),names(y)))
  for (name in names(x)) {
    a <- x[[name]]$pred
    b <- y[[name]]$pred
    stopifnot(identical(dimnames(a),dimnames(b)))
    key <- paste(file,name)
    impact[[key]] <- data.frame(file,model=name,rows=nrow(a),columns=ncol(a),
      changed=sum(a!=b),max_abs=max(abs(a-b)),sign_changes=sum(sign(a)!=sign(b)))
  }
}
models <- do.call(rbind,impact[vapply(impact,function(x) "model" %in% names(x),TRUE)])
print(aggregate(cbind(changed,sign_changes)~file,models,sum))
print(max(models$max_abs))
write_precise(models,file.path(out,"47l2_models.tsv"))
stopifnot(all(models$sign_changes==0))
