source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_coding/gene_regions.R")
out <- "29_polycomb/tables/rebalance"
base <- file.path(reference,"rebalance")
# Byte counts and digests identify every file in the frozen handoff.
for (folder in c(out,base)) {
  d <- record(folder,"inventory.tsv")
  paths <- file.path(folder,d$name)
  stopifnot(all(file.size(paths)==d$bytes),all(fingerprint(paths)==d$sha256))
  cat(folder,nrow(d),"file identities confirmed\n")
}
d <- readRDS(file.path(out,"d.rds"))
x <- as.data.table(read_parquet(file.path(base,"d.parquet")))
stopifnot(identical(names(d),names(x)),identical(d$landmark,x$landmark))
# Exact binary32 signal fields and calls. Arithmetic on several
# ordered binary64 means or transferred logs permits 1e-12, as in 29l0.
fields <- c("lnwidth","lnref","lntss","lntss_coding","f_lnref","hidden","initial_rna","held_rna","window_ctrl",
            "k36me2_ctrl","k36me2_change","k36me3_ctrl","k36me3_change",
            "ref_ctrl","ref_mut","ref_ctrl_a","ref_ctrl_b","ref_mut_a","ref_mut_b","ref_diff")
compare_tables("29l3_complete",d,x,"landmark",fields,atol=1e-12,thresholds=setNames(rep(list(0),length(fields)),fields))
follow <- as.data.table(read_parquet(file.path(base,"follow.parquet")))
compare_tables("29l3_follow",cbind(d[,.(landmark)],readRDS(file.path(out,"follow.rds"))),
               cbind(d[,.(landmark)],follow),"landmark",names(follow),atol=1e-12,rtol=2e-14)
compare_tables("29l3_samples",new("libraries.tsv",chars="collection"),record(base,"libraries.tsv",chars="collection"),
               c("assay","group_index","sample_index"))
a <- read_npz(file.path(base,"arrays.npz"))
b <- readRDS(file.path(out,"arrays.rds"))
stopifnot(setequal(names(a),names(b)))
for (id in names(a)) {
  stopifnot(identical(dim(a[[id]]),dim(b[[id]])),all(a[[id]]==b[[id]]))
  cat("Exact",id,length(a[[id]]),"entries\n")
}
# Source retained one text round trip of the weights. The fresh
# weights differ at the tolerance of the entropy solver, see 29l2.
arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
compare_tables("29l3_keys",new("keys.tsv"),record(base,"keys.tsv"),"landmark",arms,atol=2e-15,
               thresholds=setNames(rep(list(0),4),arms))
chars <- c("choose_m","choose_k","baseline_k_ids","verify_k")
compare_tables("29l3_rotations",new("rotations.tsv",chars=chars),record(base,"rotations.tsv",chars=chars),
               c("split","fold"),c("threshold_m","threshold_k"),atol=1e-12)
meta <- readRDS(file.path(out,"meta.rds"))
old_meta <- jsonlite::fromJSON(file.path(base,"meta.json"))
for (field in setdiff(names(meta),"axes")) {
  if (!all(meta[[field]]==old_meta[[field]])) stop(field)
}
stopifnot(nrow(new("refit_checks.tsv"))==8L,max(new("refit_checks.tsv")$max_diff)<1e-8)
print(new("refit_checks.tsv"))
