# Rscript verification/contacts/check_92bc.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit"
v <- file.path(study,"upstream/verify/results/o2")
j <- file.path(study,"code_main/verify/results")
q <- file.path(study,"code_main/results")
u <- file.path(study,"upstream/results/temporal_fullpairs")
out <- "92_provenance/tables/time"
read <- function(f) fread(file.path(out,f))
check <- function(a,b,label,keys=NULL,fields=NULL) check_columns(a,b,label,keys=keys,fields=fields,
           tolerance=1e-11,exact=c("n","n_min","n_max","half_readable","full_readable","orig_readable"))
# Assignments and counters are discrete. For mean log2 effects compare
# at 1e-11 absolute for count-to-CPM and the two reductions.
counts <- readRDS(file.path(out,"recounts.rds"))
panel <- function(version) {
    x <- counts[[version]]$counts
    cbind(data.table(id=rownames(x)),as.data.table(x))
}
checks <- list()
for (kind in c("half","fixed","pair_min")) {
    path <- switch(kind,half="22_ubiquitin/tables/historical/temporal/peak_counts.tsv.gz",
                    fixed=file.path(q,"temporal_fixedfrag/peak_counts.tsv.gz"),
                    pair_min=file.path(u,"peak_counts.tsv.gz"))
    checks[[kind]] <- check_columns(panel(kind),fread(path),paste(kind,"every signal"),keys="id")
}
checks$second <- check_columns(panel("pair_min"),fread(file.path(j,"p12_p12_full_counts.tsv.gz")),
                 "second direct recount",keys="id")
checks$adult <- check_columns(read("all_adult_groups.tsv.gz"),fread(file.path(u,"element_effects.tsv.gz")),
                "adult site criteria",keys="id",fields=c("adult_ub","adult_ac"),tolerance=1e-12)
support <- read("library_support.tsv")
a <- support[,.(library=name,half_vs_original_maxdiff=0,half_readable=half,orig_readable=half,
                full_readable=pair_min,full_over_half_readable,full_over_half_peaksum)]
checks$counter <- check(a,fread(file.path(j,"temporal/verify_temporal_counter_check.tsv")),"sums and support","library")
b <- fread(file.path(v,"o2_p12_readable_totals.tsv"))
setnames(b,1L,"name")
checks$left <- check(support[,.(name,half_readable=half,full_readable=left_mate,ratio)],b,"leftmost quality","name")
dates <- read("by_date.tsv")
checks$fixed_date <- check(dates[version=="fixed"],fread(file.path(q,"effects_by_date_fixedfrag.tsv")),
                          "fixed date effects",c("mark","age","date","group"))
a <- dates[age=="P12" & version %in% c("half","pair_min")]
a[,tag:=ifelse(version=="half","original","all_pairs")]
checks$per_date <- check(a,fread(file.path(j,"p12_p12_by_date.tsv")),"both P12 releases",c("tag","mark","date","group"))
s <- read("splits.tsv")
summ <- read("summary.tsv")
checks$full <- check(s[version=="pair_min"],fread(file.path(u,"heldout_groups.tsv")),
                     "inherited original temporal model",c("ub_sel","ac_sel","group"))
for (kind in c("half","full")) {
    checks[[paste0("upstream_",kind)]] <- check(s[version==kind & n>=20],
              fread(file.path(v,paste0("o2_splits_",kind,".tsv"))),paste("ordered audit splits",kind))
    checks[[paste0("average_",kind)]] <- check(summ[version==kind],
              fread(file.path(v,paste0("o2_summary_",kind,".tsv"))),paste("average",kind),"group")
}
checks$ranges <- check(read("ranges.tsv")[kind %in% c("half","full")],fread(file.path(v,"o2_split_ranges.tsv")),
                       "all split extrema",c("kind","group"))
a <- s[version %in% c("half","pair_min") & group %in% c("canonical_ubUp_acDown","neither"),
       .(tag=ifelse(version=="half","original_half_pairs","all_pairs"),
         group=ifelse(group=="neither","neither","canonical"),n,p12_ub,p12_ac,
         dev_ub_all=ctrl_dev_ub,dev_ac_all=ctrl_dev_ac,dev_ub_held=held_ub,dev_ac_held=held_ac)]
setorder(a,-tag)
checks$hold <- check(a,fread(file.path(j,"temporal/verify_temporal_splits.tsv")),
                     "canonical and neither controls")
x <- fread(file.path(j,"pseudocount_ctrl_dev.tsv"))
setnames(x,1L,"setting")
checks$offset <- check(read("offsets.tsv"),x,"quarter-depth controls",c("setting","group"))
# Parse the duplicated pandas multi-index headings positionally.
off <- fread(file.path(v,"o2_offset_mechanism.tsv"),skip=3,header=FALSE)
setnames(off,1L,"group")
for (i in 1:3) {
    tag <- c("half","half_quarter","full")[i]
    d <- off[,c(1L,1L+4L*(i-1L)+1:4),with=FALSE]
    setnames(d,c("group","p12_ub","p12_ac","ctrl_dev_ub","ctrl_dev_ac"))
    checks[[paste0("offset_",tag)]] <- check(summ[version==tag],d,paste("five groups",tag),"group")
}
write_comparisons(checks,"92bc.tsv")
