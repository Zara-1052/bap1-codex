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

# Compare the marks, filters, raw directions and both interval types
# against the unrounded calculations. Check 17-digit TSV values to
# 2e-11 absolute for cross-language arithmetic, exact marker positions.
p <- new("plot_library_ratios.tsv")
r <- old("shipman_input_libraries.tsv.gz")[match=="adjusted" & region=="intergenic" &
        assay %in% c("mq3_input","mq3_H3K36me3")]
stopifnot(nrow(p)==24L,all(p$label==ifelse(p$assay=="mq3_input","Input DNA","H3K36me3 IP")),
      all(round(p$row)==3L-p$rep))
compare_tables("29sh_plot_libraries",p[,names(r),with=FALSE],r,c("selector","rep","assay","library"),
                c("high","low","log_ratio"),2e-11,thresholds=list(log_ratio=0))
w <- new("plot_welch.tsv")
q <- old("shipman_input_effects.tsv")[match=="adjusted" & region=="intergenic" & IP=="resampled" & filter=="mq3"]
stopifnot(nrow(w)==4L,all(w$label==paste(w$selector,w$rep,sep="   ·   ")))
compare_tables("29sh_plot_welch",w[,names(q),with=FALSE],q,c("selector","rep"),
       c("input_mean","ip_mean","effect","low","high","df","chr_low","chr_high"),2e-11,
       thresholds=list(effect=0,low=0,high=0))
reference_panel <- new("plot_reference.tsv")
t <- old("shipman_subset_contrasts.tsv")[match=="adjusted" & region=="intergenic" &
           selector=="H3K27me3" & method=="mq30" & index!="change"]
stopifnot(nrow(reference_panel)==4L,all(reference_panel$label==ifelse(reference_panel$index=="hard","Laboratory","Full")))
compare_tables("29sh_plot_reference",reference_panel[,names(t),with=FALSE],t,c("selector_rep","index"),
    c("input_1","input_2","ip_1","estimate","chr_low","chr_high","hard_six_prior"),2e-11,
    thresholds=list(estimate=0,chr_low=0,chr_high=0))
cat("All three panels checked against the earlier measurements and contrasts.\n")
