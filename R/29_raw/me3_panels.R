# 29_raw/me3_panels.R
# The sample order alternates control and mutant here. It differs
# from the two genotype blocks used in the raw ratio sections.
source("shared/precision.R")
source("shared/decimal_input.R")
raw_space <- "29_raw/tables/precision"
age_sets <- c("early","adult")
count_modes <- c("map30","unique")
age_samples <- function(age) {
  path <- file.path(raw_space,paste0("raw_",age,"_samples.tsv"))
  s <- as.data.frame(fread(path,colClasses=list(character="collection_date")))
  stopifnot(nrow(s)==8L,all(s$rep==rep(1:4,each=2L)),
            all(s$condition==rep(c("ctrl","mut"),4)))
  s$condition <- factor(s$condition,levels=c("ctrl","mut"))
  s$date <- factor(s$collection_date)
  s$sex <- factor(s$sex)
  s$pair <- factor(s$rep)
  s$stage <- age
  s
}
me3_counts <- function(age,mode,population,samples=age_samples(age)) {
  file <- paste0("raw_",age,"_",population,"_",mode,".tsv.gz")
  d <- fread(file.path(raw_space,file))
  stopifnot(!anyDuplicated(d$landmark),all(samples$key %in% names(d)))
  y <- as.matrix(d[,samples$key,with=FALSE])
  rownames(y) <- d$landmark
  stopifnot(all(is.finite(y)),min(y)>=0L,identical(colnames(y),samples$key))
  list(counts=y,regions=d[,!samples$key,with=FALSE])
}
# The original R stage wrote its results with write.table. Use that
# representation where downstream code rereads a text table. Save
# the full numerical values separately in RDS objects before export.
write_me3_results <- function(values,name) {
  file <- file.path(raw_space,name)
  stream <- if (grepl("[.]gz$",file)) gzfile(file,"wt") else base::file(file,"wt")
  on.exit(close(stream))
  write.table(as.data.frame(values),stream,sep="\t",row.names=FALSE,quote=FALSE)
}
panel_diagnostics <- function(fit,test) {
  stopifnot(all(is.finite(fit$s2.post)),min(fit$s2.post)>0,
            all(is.finite(test$table$PValue)),all(test$table$PValue>=0 & test$table$PValue<=1))
  data.table(n=nrow(test$table),nb=fit$dispersion,ql_mean=fit$average.ql.dispersion,
             ql_median=median(fit$s2.post),df_prior=median(fit$df.prior),df=median(test$df.total),
             min_df=min(test$df.total))
}
