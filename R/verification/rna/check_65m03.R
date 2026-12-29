# From research/R after replay_65m_pool.R   Rscript verification/rna/check_65m03.R
source("verification/rna/meth_context_checks.R")
pool <- file.path(capture4,"pool")
current <- read4("pool_models.rds")
old <- read4("pool_models.rds",pool)
needed <- c("context","chrom_class","row","mark","method")
stopifnot(nrow(current)==nrow(old),!anyDuplicated(current[needed]))
parts <- list()
for (field in names(old)) {
  parts[[field]] <- part4(paste("raw",field),current[[field]],old[[field]],tol=0,
    cut=if(field=="q") .05 else NULL,sign_test=field=="beta")
}
diag <- read4("paired_diagnostics.rds")
for (id in names(diag)) {
  prior <- readRDS(file.path(pool,paste0(id,"_paired.rds")))
  for (field in names(prior)) {
    name <- paste(id,field)
    parts[[name]] <- part4(name,diag[[id]][[field]],prior[[field]])
  }
}
sex <- read4("sex_models.rds")
for (id in names(sex)) {
  job <- sex[[id]]
  for (which_term in c("S","X")) {
    prior <- readRDS(file.path(pool,paste0(sub("_([^_]+)$","_sex_\\1",id),"_",which_term,".rds")))
    name <- paste(id,which_term)
    parts[[name]] <- part4(paste(name,"design"),job$design,prior$design)
    value <- if (which_term=="S") job$sex else job$interaction
    for (field in names(prior$fit)) {
      tag <- paste(name,field)
      parts[[tag]] <- part4(tag,value[[field]],prior$fit[[field]],cut=if(field=="p") .001 else NULL)
    }
    parts[[paste(name,"q")]] <- part4(paste(name,"q"),value$q,p.adjust(prior$fit$p,"BH"),cut=.05)
  }
}
save4(parts,"03_raw")
current <- read4("compact_models.rds")
printed <- as.data.frame(data.table::fread(file.path(old4,"pool_models.tsv.gz"),sep="\t",na.strings=c("","NA")))
stopifnot(nrow(current)==nrow(printed))
fields <- c("beta","p","q","delta_pp","ctrl_pct","s2post","df")
tests <- lapply(names(printed),function(field) {
  # The original 15-digit R text was compacted later. Show exact
  # changes against the six-digit handoff, with probability zeros intact.
  a <- current[[field]]
  b <- printed[[field]]
  part4(field,a,b,tol=if(field %in% fields) 1e-12 else 0,relative=TRUE,sign_test=field=="beta",
        cut=if (field=="q") .05 else NULL)
})
save4(tests,"03_handoff")
finish4(list(check4("sex_calibration.tsv"),
  check4("crosscheck_astra_genes.tsv",key=c("mark","method"))),"03_calibration")
