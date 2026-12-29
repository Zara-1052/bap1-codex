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
reference <- "../reviews/opus_audit/chromhmm/results"
out <- "29_chromhmm/tables"
verify <- file.path(dirname(reference),"verify/results")
# Use the p99 and sample associations appropriate to the original
# dates first. Then inspect the identity-corrected effects separately.
sums <- new("tracks/library_sums.tsv",chars=c("old_date","date"))
roster <- old("state_genotype_library_sums.tsv",chars="date")
x <- sums[,.(mark,track,genotype,date=old_date,state,readable_total,seg_sum,win_sum)]
compare_printed("29ch11_sums",x,roster,c("track","state"),"%.6g",
    quantities=c("readable_total","seg_sum","win_sum"))
adjusted <- new("tracks/state_genotype_scale.tsv")
earlier <- new("tracks/number_based_dates.tsv")
signals <- c("lab_pooled","depth_pooled","offset_pooled","lab_dated","depth_dated",
             "depth_dated_min","depth_dated_max")
compare_printed("29ch12_contrasts",earlier,old("state_genotype_scale.tsv"),
     c("mark","state","region"),"%.4f",quantities=signals)
compare_tables("29ch12_current",adjusted,earlier,c("mark","state","region"),signals,1e-13,
    thresholds=setNames(rep(list(0),length(signals)),signals))
past <- old("state_genotype_scale_ub_4v4.tsv")
columns <- names(past)
four <- new("tracks/four_by_four_printed.tsv")
compare_printed("29ch12_subset",four[,..columns],past,c("state","region"),
   "%.4f",quantities=c("lab_pooled","depth_pooled","depth_dated"))
labels <- new("tracks/corrected_me3_dates.tsv")
print(labels[,.(date_labels_changed=sum(difference!=0),raw_sign_changes=sum(sign(lab_number)!=sign(lab_identity)),
    normalized_sign_changes=sum(sign(depth_number)!=sign(depth_identity)),max_difference=max(abs(difference))),by=panel])
# The direct BigWig script used an older single-precision depth
# calculation. Use the original log's six decimals in scientific
# notation, then the original full-precision contrast. Summing
# bin-area vs run contributions should agree to 1e-11 log2.
direct <- new("tracks/bigwig_totals.tsv")
log <- readLines(file.path(dirname(reference),"logs/verify_1L_bigwig.log"))
historical <- fread(text=trimws(log[3:14]),header=FALSE,col.names=c("i","track","genotype","s3","readable_total"))
actual <- direct[,.(track,genotype=ifelse(genotype=="ctrl","Ctrl","Mut"),s3,readable_total=old_total)]
compare_printed("29ch13_area",actual,historical[,!c("i")],"track","%.6e",quantities=c("s3","readable_total"))
change <- new("tracks/bigwig_effects.tsv")
print(change)
stopifnot(abs(change$lab-(-.22242808299722241))<1e-11,abs(change$depth_earlier-.02091230865709663)<1e-11)
# Intrachromosomal weights are checked via direct endpoint sums
# on the 02b values in a second, separate comparison.
f <- new("fragments/fragment_counts.tsv",chars="date")
original <- record(verify,"fragment_counts.tsv",chars="date")
keys <- names(original)
compare_tables("29ch14_counts",f[,..keys],original,"public_name")
terms <- c("depth_pooled_6v6","depth_4v4","depth_no_ctrl3","depth_dated_mean")
first <- new("fragments/fragment_share_effects.tsv")
matched <- new("fragments/matched_exclusions.tsv")
compare_printed("29ch15_depth",first,record(verify,"fragment_share_effects.tsv"),
       c("state","region","denominator"),"%.4f",quantities=terms)
stopifnot(all(sign(first$depth_pooled_6v6)==sign(matched$depth_pooled_6v6)))
cat("Matched-mask maximum pooled difference",max(abs(first$depth_pooled_6v6-matched$depth_pooled_6v6)),"\n")
compare_printed("29ch16_ratios",new("fragments/scale_free.tsv"),record(verify,"scale_free.tsv"),
           c("contrast","region"),"%.4f",quantities="pooled_6v6")
compare_printed("29ch16_matrices",new("fragments/matrix_scale_free.tsv"),record(verify,"matrix_scale_free.tsv"),
     c("contrast","source","region"),"%.4f",quantities="log2_mut_ctrl")
p <- new("fragments/matrix_scale_free.tsv")
q <- new("fragments/matrix_full_precision.tsv")
cat("Largest change due to six significant figures",max(abs(p$log2_mut_ctrl-q$log2_mut_ctrl)),"\n")
stopifnot(all(sign(p$log2_mut_ctrl)==sign(q$log2_mut_ctrl)))

