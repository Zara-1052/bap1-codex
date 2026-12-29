# Rscript verification/external/check_55bc.R
# Match the precision of 45af. Distinct ridge factorizations can add
# 1e-7 points at a single prediction. Group means allow 1e-8 absolute
# plus 5.1e-10 relative for 11-digit exports and effective sizes.
# Compare exact rank cells, Newton counts, support, sample assignments,
# biological signs and every positive weight to 1e-11 absolute.
source("verification/core/compare.R")
source("55_regulatory/chromatin_matches.R")
data.table::setDTthreads(1L)
tables <- "55_regulatory/tables"
old <- "../investigations/regulatory_dna/results"
prior <- Sys.getenv("BAP1_MATURE","../investigations/direction/results/mature_observed.tsv.gz")
ev <- list()
fields <- c("early","adult","test_sex","direction","mode","contrast","model")
keys <- list(support=fields,assignments=c(fields,"arm"),effects=c(fields[5:7],"arm","endpoint"),
             problems=fields,weights=c(fields,"site"))
for (part in c("main","pairs","others")) for (type in names(keys)) {
  tag <- paste(part,type,sep="_")
  prefix <- paste0("gain_quadratic_",tag)
  key <- keys[[type]]
  if (type=="weights") {
    if (part!="main") next
    x <- readRDS(file.path(tables,paste0(prefix,".rds")))
    y <- read_parquet(file.path(old,paste0(prefix,".parquet")))
    stopifnot(min(x$weight)>0,min(y$weight)>0)
  } else {
    file <- paste0(prefix,if (type=="problems") ".tsv" else ".tsv.gz")
    x <- read_tsv(file.path(tables,file))
    y <- read_tsv(file.path(old,file))
  }
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  fixed <- c(key,"case","cell","all_case","all_other","incl_case","incl_other","rule",
        "n_control","n_case","strata","initial_mass","variables","updates","status")
  num <- setdiff(names(y),fixed)
  ev[[tag]] <- compare_tables(x,y,tag,key,num,if (type=="weights") 1e-11 else 1e-8,
                                    if (type=="weights") 0 else 5.1e-10)
  if (type=="assignments") {
    a <- data.frame(x[key],sign(as.matrix(x[outcome_names])))
    b <- data.frame(y[key],sign(as.matrix(y[outcome_names])))
    ev[[paste0(tag,"_sign")]] <- compare_tables(a,b,paste0(tag,"_sign"),key)
  }
  if (type=="effects") {
    a <- x[x$endpoint %in% outcome_names, ]
    b <- y[y$endpoint %in% outcome_names, ]
    a[num] <- lapply(a[num],sign)
    b[num] <- lapply(b[num],sign)
    ev[[paste0(tag,"_sign")]] <- compare_tables(a,b,paste0(tag,"_sign"),key)
    if (part=="main") raw <- subset(x,mode=="core" & model=="raw")
  }
}
# This check uses the independent earlier mixture analysis only after
# estimating all unadjusted group means from the 45ae panel.
before <- read_tsv(prior)
p <- subset(before,profile=="all_lab" & unit=="windows" & restriction=="all" & design=="separate")
q <- data.frame(arm=rep(c("case","other"),each=3),endpoint=rep(c("total_adult","total_P12","total_interaction"),2))
q$value <- unlist(lapply(c("H3K4me3_RING1B","H3K27ac_loss"),function(label)
                colMeans(p[p$arm==label,c("adult","young","interaction")])))
a <- subset(raw,arm %in% q$arm & endpoint %in% q$endpoint)[names(q)]
ev$earlier <- compare_tables(a,q,"earlier",c("arm","endpoint"),"value",1e-5)
save_comparison(do.call(rbind,ev),Sys.getenv("BAP1_55BC","verification/external/55bc.tsv"))
