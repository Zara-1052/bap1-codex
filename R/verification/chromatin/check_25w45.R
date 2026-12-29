source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
fig <- file.path(out,"figure7")
labfigure <- "/data2/rs_256/hic/cool/paper/Figure7_ring1b/results"
points <- take(fig,"volcano.tsv.gz")
prepared <- points[,.(seqnames,Peak_Start=start,Peak_End=end,Fold=printed_fold,
                       p.value=printed_p,FDR=printed_fdr,SYMBOL)]
# Numeric Excel cells can enter these text columns via a string,
# then be parsed and rewritten by the original pandas export. Allow
# 2e-15 relative error for Excel and CSV conversion, exact signs and
# FDR crossing. Check the unrounded laboratory refit separately.
for (file in c("F7B_volcano.csv","ring1b_volcano.csv")) {
  original <- take(labfigure,file)
  original[SYMBOL=="",SYMBOL:=NA_character_]
  stopifnot(identical(prepared$seqnames,original$seqnames),all(prepared$Peak_Start==original$Peak_Start))
  compare_tables(paste0("25w4_",sub(".csv","",file,fixed=TRUE)),prepared,original,
     c("seqnames","Peak_Start","Peak_End"),c("Fold","p.value","FDR"),
     rtol=2e-15,thresholds=list(Fold=0,FDR=.05))
}
# The workbook printed effects with nine decimal places. Preserve
# any discrepancy outside that bound instead of widening it.
d <- points[,.(peak,printed_fold,Fold,fold_rounding,abs_error_p=abs(p.value-printed_p),
              abs_error_fdr=abs(FDR-printed_fdr),sign_change=sign(Fold)!=sign(printed_fold),
              call_change=(FDR<.05)!=(printed_fdr<.05))]
exceptions <- d[fold_rounding>5.0001e-10 | abs_error_p>5.0001e-10 |
                  abs_error_fdr>5.0001e-10 | sign_change | call_change]
print(exceptions)
fwrite(exceptions,"verification/chromatin/25w4_display_exceptions.tsv",sep="\t")
stopifnot(nrow(exceptions)==1L,exceptions$peak=="chr7 141480417 141482012",
          !any(d$sign_change),!any(d$call_change))
l <- take(fig,"limits.tsv")
limits <- c(x=quantile(abs(original$Fold),.998,type=7),y=1.05*quantile(-log10(pmax(original$FDR,1e-300)),.999))
stopifnot(max(abs(c(l$xmax,l$ymax)-limits))<1e-12,l$clipped==35L,
  all(points$minus_log10_fdr== -log10(pmax(points$printed_fdr,1e-300)) |
      abs(points$minus_log10_fdr+log10(pmax(points$printed_fdr,1e-300)))<1e-13))
expected <- data.table(cohort=c("three_pairs","four_pairs","raw_no_sex_mt","workbook_no_sex_mt","strict_autosomes"),
  n=c(17175L,17528L,16884L,16881L,16862L),up=c(789L,112L,784L,784L,784L),down=c(1061L,42L,1039L,1039L,1038L))
expected[,unchanged:=n-up-down]
compare_tables("25w4_cohorts",take(fig,"cohorts.tsv"),expected,"cohort")
map <- take(fig,"full_map.tsv.gz")
print(map[reason=="absent from workbook",.(peak,FDR)])
stopifnot(identical(sort(map[reason=="absent from workbook",seqnames]),
                    sort(c("chrUn_GL456359","chrUn_GL456239","chrUn_GL456370"))),
          map[reason=="plotted" & !autosomal & FDR<.05,peak]=="chr4_GL456216_random 15717 17588")
cat("Figure 7B cohort, order, labelling and axes verified. Three non-significant unplaced intervals lack workbook entries.\n")
