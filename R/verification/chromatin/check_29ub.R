source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_coding/gene_regions.R")
# All references here were made in an isolated replay of an optional
# command path. No historical execution of this extension is inferred.
reference <- Sys.getenv("BAP1_UB_REPLAY")
stopifnot(dir.exists(file.path(reference,"raw_counts")))
coding <- "29_coding/tables"
out <- file.path(coding,"extension")
sites <- record(coding,"count_sites.tsv.gz")
libraries <- new("fragment_depth_ub.tsv")
depth <- old("fragment_depth_ub.tsv")
fields <- setdiff(names(depth),c("sha256","code"))
libraries[,source:=sha256]
compare_tables("29ub_depth",libraries[,..fields],depth[,..fields],"key")
checks <- list()
for (j in seq_len(nrow(libraries))) {
  id <- libraries$key[j]
  x <- readRDS(file.path(coding,"counts",paste0(id,".rds")))
  file <- file.path(reference,"raw_counts",paste0(id,".parquet"))
  proof <- jsonlite::fromJSON(sub("[.]parquet$",".json",file))
  stopifnot(fingerprint(file)==proof$sha256,proof$source==libraries$source[j],
            all(x$depths==unlist(proof[names(x$depths)])),x$checks["sites"]==proof$checked)
  y <- as.data.table(read_parquet(file))
  obs <- x$values$sites
  stopifnot(identical(y$landmark,sites$landmark),setequal(names(y)[-1L],colnames(obs)))
  for (field in colnames(obs)) {
    bad <- which(obs[,field]!=y[[field]])
    if (length(bad)) stop(id," ",field," ",y$landmark[bad[1L]])
  }
  checks[[j]] <- data.table(library=id,source=proof$source,n=nrow(y),fields=ncol(obs),
                      cells=length(obs),checked=proof$checked,replay_hash=proof$sha256)
}
details <- rbindlist(checks)
write_precise(details,"verification/chromatin/fields/29ub_counts.tsv")
cat(sum(details$cells),"site cells exact for",nrow(details),"libraries\n")
identity <- record("29_polycomb/tables/bam","fragment_identity.tsv")[assay=="ub"][,!"assay"]
compare_tables("29ub_identity",identity,old("fragment_identity_ub.tsv"),c("track","key"),c("rho","log_pearson"),
               atol=2e-12,thresholds=list(rho=0,log_pearson=0))
files <- list(coding_counts=c("scope","mode","id"),coding_libraries="key",side_counts="landmark",
       side_depth="key",gene_fragment_counts=c("area","mode","ensembl"),gene_fragment_depth="key",
       me1_blocks_counts=c("block","mode"),me1_blocks_validation="key")
for (name in names(files)) {
  suffix <- sub(".*_","",name)
  prefix <- sub("_[^_]+$","",name)
  filename <- paste0(prefix,"_ub_",suffix,".tsv",if (suffix=="counts") ".gz" else "")
  compare_tables(paste0("29ub_",name),new(filename),old(filename),files[[name]])
}
# Check the two sets of previously unreported estimates with the same
# tolerances as the historical assays in 29r02 and 29gt12.
out <- "29_raw/tables/extension"
file <- "fragment_sites_ub.tsv.gz"
compare_tables("29ub_sites",new(file),old(file),c("landmark","mode","key"),"CPM",atol=2e-13,rtol=2e-14)
file <- "fragment_readouts_ub.tsv.gz"
compare_tables("29ub_readouts",new(file),old(file),c("group","mode","region","key"),
       c("high_cpm","low_cpm","logratio"),atol=2e-8,rtol=2e-10,thresholds=list(logratio=0))
file <- "fragment_effects_ub.tsv.gz"
key <- c("group","mode","region","cohort")
x <- new(file)
fields <- setdiff(names(x),c(key,"n","n_high","n_low"))
compare_tables("29ub_raw",x,old(file),key,fields,atol=2e-8,rtol=2e-10,
    thresholds=setNames(rep(list(0),length(fields)),fields))
source("verification/chromatin/compare_29s.R")
out <- "29_gene_timing/tables/extension"
side_check("29ub_location_samples","gene_fragment_ub_samples.tsv",c("mode","area","key"),"rep","contrast")
side_check("29ub_location_effects","gene_fragment_ub_effects.tsv",c("mode","area","pop"),"n_per_group",
           c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high"))
