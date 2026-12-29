# verification/chromatin/check_28hij.R
# Exact eligibility, strata and all counts, 1e-11 absolute tolerance
# for log ratios and 1e-12 for correlations. Check printed precision
# for Hox percentiles, initial control estimates and sample diagnostics.
# Working directory: research/R
# Rscript verification/chromatin/check_28hij.R
source("verification/chromatin/compare_tables.R")
root <- "28_specificity/tables"
folder <- file.path(root,"local")
ref <- "../investigations/ub_composition/specific/results"
source <- "../reviews/opus_audit/code_delegates_1"
read <- function(file) fread(file,na.strings=c("NA",""))
for (table in c("tfilter_heldout","tfilter_heldout_summary")) {
  file <- paste0(table,".tsv")
  x <- read(file.path(folder,"sensitivity",file))
  y <- read(file.path(source,"results",paste0("c9_",file)))
  key <- intersect(c("ref","T_definition","sel","tail"),names(x))
  numeric <- setdiff(names(x),c(key,"n_peaks"))
  compare_tables(paste0("28_",table),x,y,key,numeric,1e-11,thresholds=list(diff=0))
}
d <- read(file.path(folder,"sensitivity/aggregate_domains.tsv"))
lines <- grep("^.* n [0-9]+ set excess by date ",readLines(file.path(source,"logs/c1_specific_aggregate.log")),value=TRUE)
record <- rbindlist(lapply(lines,function(s) {
  tokens <- strsplit(gsub("\\[|\\]","",s)," +")[[1L]]
  data.table(ref=tokens[1L],subset=tokens[2L],n=as.integer(tokens[4L]),date=sort(unique(d$date)),
             aggregate=as.numeric(tokens[9:12]),median=as.numeric(tail(tokens,4L)))
}))
compare_tables("28_aggregate",d[,c("aggregate","median"):=list(round(aggregate,3L),round(median,3L))],
               record,c("ref","subset","date"))
hox <- read(file.path(folder,"sensitivity/hox_percentiles.tsv"))[cluster!="HoxB_expanded"]
stopifnot(all(hox$peak_ties==0 & hox$window_ties==0))
hox[,mean_excess_4dates:=round(mean_excess_4dates,3L)]
hox[,pct_among_me3_peaks:=round(pct_among_me3_peaks,2L)]
hox[,pct_among_quiet_windows:=round(pct_among_quiet_windows,2L)]
compare_tables("28_hox_ranks",hox[,!c("peak_ties","window_ties")],file.path(ref,"hox_percentiles.tsv"),
               c("ref","tmin","cluster"))
density <- file.path(folder,"density")
values <- read(file.path(density,"density_strata.tsv"))
means <- read(file.path(density,"summary.tsv"))
counts <- read(file.path(density,"touch_by_split.tsv"))
numeric <- c("dens_lo","dens_hi","held_set_excess","insample_set_excess","ctrl_frag_share_held")
for (k in c("q01","local250")) {
  before <- file.path(ref,paste0("density_strata_ubpeak_check_",k))
  compare_tables(paste0("28_dens_",k),values[ref==k & readable_bp_version=="original_nominal_bp",!"readable_bp_version"],
              paste0(before,".tsv"),c("set","sel","decile"),numeric,1e-11)
  compare_tables(paste0("28_dens_summary_",k),means[ref==k & readable_bp_version=="original_nominal_bp",
       !c("ref","readable_bp_version","supported_splits")],paste0(before,"_summary.tsv"),
       c("set","decile"),c("n","held","held_min","held_max"),1e-11)
}
compare_tables("28_density_overlap",counts[readable_bp_version=="original_nominal_bp",!"readable_bp_version"],
             file.path(ref,"density_null_ubpeak_touch.tsv"),c("ref","null","sel","decile"))
compare_tables("28_rfraction",file.path(density,"readable_fraction.tsv"),
      file.path(source,"results/c4_null_readable_ratio.tsv"),"ref",c("mean_true_over_nominal","median","p05"),1e-11)
tags <- c("peaks","primary_all","primary_no_ub_peak")
group <- c("ref","set","decile","readable_bp_version")
compare_tables("28_corrected_dens",values[set %in% tags & is.finite(held_set_excess)],
     file.path(source,"results/c4_density_strata_corrected.tsv"),c(group,"sel"),numeric,1e-11)
compare_tables("28_corrected_dens_summary",means[set %in% tags,!c("held_min","held_max","supported_splits")],
     file.path(source,"results/c4_density_strata_corrected_summary.tsv"),group,c("n","held"),1e-11)
region <- file.path(root,"megabase")
compare_tables("28_density_association",file.path(region,"map_vs_density_1mb.tsv"),
        file.path(ref,"map_vs_density_1mb.tsv"),c("density_dates","map_dates"),c("pearson","spearman"),1e-12)
old <- read(file.path(ref,"extreme_1mb_bins_genes.tsv"))
updated <- read(file.path(region,"extreme_genes.tsv"))
fields <- names(old)
updated[example_genes=="",example_genes:=NA_character_]
compare_tables("28_gene_windows",updated[,..fields],old,c("chrom","mb"))
stopifnot(all(updated$n_genes==updated$n_protein_coding_corrected),
          sum(updated$n_genes!=updated$n_protein_coding)==30L,
          all(updated$n_gene_end_sensitivity==updated$n_genes))
sample <- read(file.path(region,"gene_denominators.tsv"))
stopifnot(round(sample[rule=="historical_300",mean_genes],1L)==8.9,
          sample[rule=="all_eligible",n]==2343L)
cat("Verified historical all-zero coding field, 30 restored values and sampled denominator\n")
