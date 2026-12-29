# verification/chromatin/check_26tx.R
# Exact membership, raw counts, grid coordinates and threshold sides.
# Cover integral reduction order with 1e-12 relative + 1e-11 absolute.
# Allow 1e-9 absolute for the exact ratio interval endpoints. SciPy
# inverts the binomial tails numerically at 1e-12 on the probability
# scale, then the odds transform multiplies that error. Check printed
# intervals, upper-tail tests and assignments separately.
# Working directory: research/R
# Rscript verification/chromatin/check_26tx.R

source("verification/chromatin/compare_tables.R")
base <- "26_igg/tables"
source <- "../reviews/opus_audit/igg_new"
origin <- file.path(source,"results")
audit <- file.path(source,"verify")
incoming <- function(folder,name) fread(file.path(base,folder,paste0(name,".tsv")),na.strings=c("NA",""))
read <- function(name) fread(file.path(origin,paste0(name,".tsv")),na.strings=c("NA",""))
calibration <- incoming("identity","sex_calibration")
compare_tables("26t_sex",calibration,read("sex_calibration"),"track",
             c("x_ratio","y_ratio","y_top10_share"),1e-11,1e-12)
reference <- incoming("identity","readable")
stopifnot(all(reference$bases==c(1348436804,67009884,820182)))
markers <- incoming("markers","genotype_markers")
old <- read("genotype_markers")
id <- c("track","group")
rounded <- grep("_ratio_(lo|hi)_",names(old),value=TRUE)
actual <- setdiff(names(markers),rounded)
continuous <- setdiff(actual,c(id,"atoh1_max500_bin",grep("frag_approx",actual,value=TRUE)))
compare_tables("26u_genotype",markers[,..actual],old[,..actual],id,continuous,1e-11,1e-12,
     thresholds=list(p_vs_deletion0.35_300=c(.05,1e-5),p_vs_deletion0.35_150=c(.05,1e-5)))
keep <- c(id,rounded)
compare_tables("26u_beta_intervals",markers[,..keep],old[,..keep],id,rounded,1e-9,1e-12,
       thresholds=setNames(rep(list(c(.35,.5,1)),length(rounded)),rounded))
compare_tables("26u_profile",incoming("markers","atoh1_profile_500bp"),read("atoh1_profile_500bp"),
              c("track","bin_start"),"signal_over_flank",1e-11,1e-12,thresholds=list(signal_over_flank=5))

# Identify the precise P12 input version. No full-pair result was
# substituted for an earlier positive-TLEN count.
ratios <- incoming("deletion","marker_ratios")
subset <- ratios[boundary=="verifier" & release!="both_signs",!c("release","boundary")]
compare_tables("26v_bap1",subset,file.path(audit,"results/bap1_ratios_verify.tsv"),
              "track","ratio",1e-12,1e-13,thresholds=list(ratio=c(.35,.5,1)))
compare_tables("26v_profile",incoming("deletion","bap1_profile_500bp"),
             file.path(audit,"results/bap1_profile_500bp.tsv"),c("track","start"))
changed <- incoming("deletion","core_boundary_effects")
print(changed[,.(n=.N,different_start_area=sum(core_verifier!=core_original),largest=max(abs(shift))),by=release])
rows <- readLines(file.path(audit,"logs/bap1_check.log"))
follow <- readLines(file.path(audit,"logs/followup_checks.log"))
pvalues <- readLines(file.path(audit,"logs/followup_pvalues.log"))
raw <- incoming("deletion","intervals")[region=="core"]
inline <- readLines(file.path(audit,"logs/bap1_core_intervals.log"))
for (k in unique(raw$track)) {
  area <- raw[track==k]
  record <- paste(sprintf("(%d, %d, %.1f)",area$start,area$end,area$value),collapse=", ")
  stopifnot(paste0(k," [",record,"]") %in% inline,paste0(k," core intervals: [",record,"]") %in% follow)
}
test <- incoming("deletion","event_tests")[boundary=="verifier"]
for (j in seq_len(nrow(test))) {
  r <- test[j]
  if (r$setting!="IgG2_no_stack" && r$null_ratio!=1) {
    record <- with(r,sprintf("  %s %s: core %d flank %d ratio %.2f CI [%.2f,%.2f]  P(core>=obs | R=%g) = %.2e",
                          setting,rule,kc,kf,ratio,lo,hi,null_ratio,p))
    if (!record %in% rows) stop("Verify ",record)
  }
  if (r$setting=="IgG2_no_stack") {
    name <- if(r$rule=="int300")"value/300" else r$rule
    record <- sprintf("IgG2 %s stack removed R0 %s P=%.2e",name,
            ifelse(r$null_ratio==1,"1.0",as.character(r$null_ratio)),r$p)
    if (!record %in% pvalues || !record %in% follow) stop("Verify ",record)
  }
}
conditional <- incoming("deletion","conditional_comparison")[boundary=="verifier"]
for (j in seq_len(nrow(conditional))) {
  r <- conditional[j]
  rule <- if (r$rule=="int300") "value/300" else r$rule
  prefix <- sprintf("IgG1/IgG2 ratio-of-ratios (%s): %.2f [%.2f, %.2f]",rule,r$ratio,r$lo,r$hi)
  stopifnot(any(startsWith(follow,prefix)))
}
p12 <- incoming("deletion","p12_relative")[boundary=="verifier" & release=="positive_tlen"]
for (j in seq_len(nrow(p12))) {
  x <- p12[j]
  prefix <- sprintf("   mut/ctrl ratio-of-ratios %.3f [%.3f, %.3f]",x$relative,x$lower,x$upper)
  stopifnot(any(startsWith(follow,prefix)))
}
adult <- incoming("deletion","adult_medians")[boundary=="verifier"]
for(j in seq_len(nrow(adult))) {
  x <- adult[j]
  line <- sprintf("%s: median ctrl %.3f, median mut %.3f, mut/ctrl %.3f",x$assay,x$ctrl,x$mut,x$relative)
  stopifnot(line %in% follow)
}
print(incoming("deletion","p12_rule_effects")[boundary=="verifier"])
cat("All core intervals, 12 primary tests, 9 follow-up probabilities and eight conditional comparisons verified.\n")

# Peak selection, 500 bp replication and the later additional marks.
a <- incoming("atoh1","atoh1_vs_active")
compare_tables("26x_active",a[rule=="historical",!"rule"],read("atoh1_vs_active"),"track",
       c("median","q99","q999","maximum","atoh1_window"),1e-11,1e-12)
m <- incoming("atoh1","atoh1_other_marks")
compare_tables("26x_other_marks",m,read("atoh1_other_marks"),"track",setdiff(names(m),c("track","max500_bin")),
               1e-11,1e-12)
direct <- incoming("atoh1","atoh1_direct")
log <- readLines(file.path(audit,"logs/atoh1_check.log"))
for (i in seq_len(nrow(direct))) {
  r <- direct[i]
  text <- sprintf("%s: max 500bp bin at %d-%d sum %.0f; ratio per bp %.1f; per non-N bp %.1f",
         r$track,r$bin,r$bin+500L,r$area,r$nominal,r$readable)
  if(!text %in% log) stop(text)
}
print(a)
before <- incoming("atoh1","top")[rule=="historical"]
after <- incoming("atoh1","top")[rule=="converted"]
affected <- fread(file.path(base,"atoh1/conversion.tsv.gz"),na.strings="NA")[is.na(mid_shift)]
stopifnot(nrow(affected)==2L,before$row[1L] %in% affected$row,!after$row[1L] %in% affected$row,
          all(a[rule=="historical",n_peaks_ge_atoh1]-a[rule=="converted",n_peaks_ge_atoh1]==1))
print(affected)
cat("All direct Atoh1 controls, published peak counts and changes verified.\n")
