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

# Frozen high and low assignments, mask membership, count categories,
# selected and held inputs, raw brain means and visibility exact.
# Use 5e-14 absolute for the normalized weights. Require double-scale
# effects and intervals within 2e-11 absolute plus 2e-12 relative
# for sums, effective counts and t quantiles. No tolerance on signs.
replay <- "verification/chromatin/shipman_replay"
brain <- readRDS(file.path(out,"brain_inputs.rds"))
v <- new("brain_visibility.tsv.gz")
b <- read_npz(file.path(replay,"brain.npz"))
stopifnot(all(brain==b$raw),all(v$row0==b$rows),all(v$visibility==b$visibility))
prior <- readRDS(file.path(out,"historical/earlier_neighbors.rds"))
stopifnot(identical(is.na(prior),is.na(b$earlier)) ||
             all(is.na(prior)==is.na(b$earlier)))
stopifnot(all(prior==b$earlier,na.rm=TRUE))
failure <- new("historical/neighbor_checks.tsv")[pass==FALSE]
initial <- failure[chrom==failure$chrom[1L] & center0==failure$center0[1L]]
print(initial[1L])
text <- readLines("../investigations/polycomb/logs/shipman_controls.log",warn=FALSE)
stopifnot(nrow(initial)==11L,any(grepl(sprintf("%.8e",max(initial$error)),text,fixed=TRUE)))
broad <- readRDS(file.path(out,"neighbors.rds"))
observed <- new("neighbor_support.tsv.gz")
reference_flanks <- read_npz(file.path(replay,"flank_profiles.npz"))
stopifnot(all(observed$support==reference_flanks$ok))
for (assay in names(broad)) {
  x <- broad[[assay]]
  y <- reference_flanks[[assay]]
  stopifnot(all(dim(x)==dim(y)),all(is.na(x)==is.na(y)),all(x==y,na.rm=TRUE))
  cat(assay,length(x),"ordered neighboring-bin means agree.\n")
}
lib <- new("shipman_recovery_flanks.tsv")
compare_tables("29sh_flanks",lib,old("shipman_recovery_flanks.tsv"),
        c("selector","rep","assay","number"),c("center","neighbor","delta"),2e-11,2e-12,
        thresholds=list(center=0,neighbor=0,delta=0))
choices <- new("selectors.tsv")[region=="intergenic" & condition=="QuiKO"]
for (i in seq_len(nrow(choices))) {
  key <- paste(choices$selector[i],choices$rep[i],sep="_")
  x <- readRDS(file.path(out,paste0("flank_weights_",key,".rds")))
  y <- read_npz(file.path(replay,paste0("flanks_",key,".npz")))
  stopifnot(max(abs(x$high-y$high),abs(x$low-y$low))<5e-14,
            all((x$high>0)==(y$high>0)),all((x$low>0)==(y$low>0)))
}
compare_tables("29sh_groups",new("shipman_recovery_groups.tsv"),old("shipman_recovery_groups.tsv"),
               c("selector","rep","method","filter","held_input"),
               c("ess_high","ess_low","input","IP","unrelated","full","check","IP_minus_input","full_minus_input"),
               2e-11,2e-12,thresholds=list(IP_minus_input=0,full_minus_input=0))
summary <- new("shipman_recovery_effects.tsv")
compare_tables("29sh_recovery",summary,old("shipman_recovery_effects.tsv"),
       c("selector","rep","method","filter","assay"),c("min_held","max_held","estimate","low","high"),
       2e-11,2e-12,thresholds=list(estimate=0,low=0,high=0))
support <- list()
for (f in list.files(file.path(out,"recovery"))) {
  name <- sub("^intergenic_QuiKO_","",sub("[.]rds$","",f))
  design <- readRDS(file.path(out,"recovery",f))
  expected <- read_npz(file.path(replay,paste0("recovery_",name,".npz")))
  for (method in names(design)) {
    w <- design[[method]]
    keep <- expected[[paste0(method,"_keep")]]
    high <- expected[[paste0(method,"_high")]]
    low <- expected[[paste0(method,"_low")]]
    extra <- expected[[paste0(method,"_extra")]]
    if (any(w$keep!=keep) || !identical(is.null(w$extra),is.null(extra)) ||
        (!is.null(extra) && any(w$extra!=extra))) stop("Eligibility or category ",name," ",method)
    stopifnot(all((w$high>0)==(high>0)),all((w$low>0)==(low>0)))
    error <- max(abs(w$high-high),abs(w$low-low))
    if (error>=5e-14) stop("Weights ",name," ",method)
    support[[paste(name,method)]] <- data.table(name,method,bins=length(keep),high=sum(high>0),
       low=sum(low>0),max_difference=error)
  }
}
checks <- rbindlist(support)
write_precise(checks,"verification/chromatin/fields/29sh_recovery_weights.tsv")
print(checks[,.(groups=.N,bins=sum(bins),maximum_weight_difference=max(max_difference))])
cat("All deposited control inputs, masks, cutoffs and contrasts verified.\n")
