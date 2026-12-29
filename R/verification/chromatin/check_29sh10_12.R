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
out <- "29_shipman/tables"
archive <- file.path(retained,"assay_controls")

# Integer bin counts, positions and assignments exact. Allow 2e-11
# absolute for double reduction and Student quantile evaluations,
# 2e-12 relative on larger effects. Keep zero crossings explicit.
replay <- "verification/chromatin/shipman_replay"
samples <- readRDS(file.path(out,"sampled.rds"))
expected <- read_npz(file.path(replay,"observed_counts.npz"))
stopifnot(length(expected)==33L,all(names(expected) %in% colnames(samples)))
for (name in names(expected)) {
  v <- expected[[name]]
  u <- samples[,name]
  if (!all(v==u)) stop("Count differs at ",name," ",which(v!=u)[1L])
}
cat(length(expected)*nrow(samples),"exact bin counts from the three original counting programs.\n")
compare_tables("29sh_read_quality",new("shipman_read_quality.tsv"),old("shipman_read_quality.tsv"),
               c("accession","definition"))
compare_tables("29sh_subset_counts",new("shipman_subset_counts.tsv"),old("shipman_subset_counts.tsv"),
               c("run","method","reference"))
key <- c("region","selector","rep","match")
fields <- c("input_mean","ip_mean","effect","low","high","df","chr_low","chr_high")
thresholds <- setNames(rep(list(0),length(fields)),fields)
lib <- new("shipman_input_libraries.tsv.gz")
compare_tables("29sh_input_libraries",lib,old("shipman_input_libraries.tsv.gz"),c(key,"assay","library"),
                c("high","low","log_ratio"),2e-11,2e-12,thresholds=list(log_ratio=0))
effects <- new("shipman_input_effects.tsv")
compare_tables("29sh_input_effects",effects,old("shipman_input_effects.tsv"),c(key,"filter","IP"),
               fields,2e-11,2e-12,thresholds=thresholds)
subset <- new("shipman_subset_contrasts.tsv")
subset_keys <- c("region","selector","selector_rep","match","method","index")
limits <- c("input_1","input_2","ip_1","estimate","chr_low","chr_high","hard_six_prior")
compare_tables("29sh_reference_subset",subset,old("shipman_subset_contrasts.tsv"),subset_keys,
            limits,2e-11,2e-12,thresholds=setNames(rep(list(0),length(limits)),limits))
# Recover the complete hard-index design through the independent sorted
# endpoint counts. The original six-sample full design never reached a table.
complete <- new("complete_reference_effects.tsv")[reference=="hard"]
setnames(complete,c("adjustment","method","input","ip","estimate"),
                  c("match","filter","input_mean","ip_mean","effect"))
cols <- c(key,"filter",fields)
compare_tables("29sh_complete_hard",complete[,..cols],effects[IP=="resampled",..cols],
               c(key,"filter"),fields,2e-11,2e-12,thresholds=thresholds)
cat("The five independent readouts agree. Reviewed historical ranking next.\n")
previous <- new("historical/earlier_contrasts.tsv")[index=="hard",
               .(region,selector,rep=selector_rep,match,filter=method,earlier=six)]
compare_tables("29sh_legacy_rank",previous,record(replay,"earlier_contrasts.tsv"),
               c(key,"filter"),"earlier",2e-11,2e-12,thresholds=list(earlier=0))
for (f in list.files(file.path(out,"historical"),pattern="[.]rds$")) {
  plan <- readRDS(file.path(out,"historical",f))
  ref <- read_npz(file.path(replay,paste0("float32_",sub("_QuiKO","",sub("[.]rds$","",f)),".npz")))
  stopifnot(all(plan$other==ref$quintile))
  for (model in names(plan$weights)) {
    w <- plan$weights[[model]]
    for (side in c("high","low")) {
      a <- w[[side]]
      b <- ref[[paste0(model,"_",side)]]
      if (!all((a>0)==(b>0)) || max(abs(a-b))>=5e-14)
        stop("Legacy precision differs at ",f," ",model," ",side)
    }
  }
}
stopped <- new("historical/earlier_contrasts.tsv")[execution=="first discrepancy"]
history <- readLines("../investigations/polycomb/logs/depletion_subsample_verified.log",warn=FALSE)
stopifnot(nrow(stopped)==1L,any(grepl(sprintf("ACTUAL: array(%.6f)",stopped$six),history,fixed=TRUE)),
       any(grepl(sprintf("DESIRED: array(%.6f)",stopped$required),history,fixed=TRUE)))
isolated <- new("historical/cutoff_sensitivity.tsv")
print(isolated[id=="no_islands_QuiKO_H3K27me3_1" & method=="adjusted" & rule=="mq30"])
cat("Physical membership and isolated precision check passed.\n")
