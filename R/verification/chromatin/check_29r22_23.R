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
# Use the plotting program's exact inputs as the reference. Check
# thresholds, the logical groups, coordinates before and after log10
# projection, both sets of axis limits, sums, legends and the explicit
# Welch rather than paired uncertainty readout. Underlying matched
# estimates retain 29r07 tolerance. Formatting is checked separately.
out <- "29_raw/tables/history"
sites <- old("ring_site_support.tsv.gz")
ref <- old("joint_references_all.tsv")[group=="reference" & quantile==.1,threshold]
labels <- c("Neither event","RING1B gain","New H3K27me3 peak","Both events")
points <- sites[,.(landmark,ref_ctrl,ref_mut,relative_new,ring_gain)]
points[,group:=ifelse(relative_new,ifelse(ring_gain,labels[4],labels[3]),ifelse(ring_gain,labels[2],labels[1]))]
points[,log_control:=log10(ref_ctrl)]
points[,log_mutant:=log10(ref_mut)]
limits <- data.table(version=c("initial","full"),xmin=c(.0008,min(.0008,.8*min(sites$ref_ctrl))),
                     ymin=c(.0018,min(.0018,.8*min(sites$ref_mut))),xmax=1.1,ymax=3.5,reference=ref)
for (i in 1:2)
  points[,(limits$version[i]):=ref_ctrl>=limits$xmin[i] & ref_ctrl<=1.1 & ref_mut>=limits$ymin[i] & ref_mut<=3.5]
compare_tables("29r22_points",new("plot_ring_points.tsv.gz"),points,"landmark",
               c("ref_ctrl","ref_mut","log_control","log_mutant"),atol=2e-13)
compare_tables("29r22_axes",new("plot_ring_limits.tsv"),limits,"version",
               c("xmin","ymin","xmax","ymax","reference"),atol=2e-13)
group <- old("history_overview.tsv")[group %in% c("new_P12_both","new_P12_new","new_P12_neither")]
cells <- new("plot_ring_history.tsv")
for (i in 1:3) {
  row <- group[i]
  observed <- cells[group==row$group]
  totals <- c(row$always_gain,row$raw_gain,row$n)
  stopifnot(all(observed$right==totals),all(observed$left==c(0,totals[1:2])),all(observed$n==row$n),
            all(observed$sites==diff(c(0,totals))),all(observed$y==4-i),
            all(observed$label_x==(observed$left+observed$right)/2))
}
rates <- old("ring_rates.tsv")[subset=="primary"]
bars <- new("plot_ring_frequency.tsv")
for (i in seq_len(nrow(bars))) {
  row <- bars[i]
  z <- rates[endpoint==row$endpoint]
  new_site <- row$population=="new"
  k <- if (new_site) z$events_case else z$events_other
  n <- if (new_site) z$n_case else z$n_other
  y <- 4-match(row$endpoint,c("ring_gain","map30_both_strict","map30_plus"))+ifelse(new_site,.13,-.13)
  stopifnot(row$events==k,row$n==n,abs(row$y-y)<1e-14,abs(row$percent-100*k/n)<1e-12)
}
raw <- old("ring_robustness.tsv.gz")[mode=="map30" & measure=="mean" & scope=="all"]
models <- c("unweighted","simple","other_control")
expected <- raw[match(models,adjustment),.(adjustment,estimate,welch_low,welch_high)]
expected[,y:=3:1]
actual <- new("plot_ring_strength.tsv")
compare_tables("29r22_strength",actual,expected,"adjustment",c("estimate","welch_low","welch_high"),atol=2e-8)
stopifnot(identical(sprintf("%+.2f",actual$estimate),sprintf("%+.2f",expected$estimate)))
figure <- "29_raw/figures/ring_history.pdf"
content <- paste(system2("pdftotext",c("-layout",figure,"-"),stdout=TRUE),collapse=" ")
for (phrase in c("RING1B gain (75)","Both events (19)","95% Welch","17/54","1,935/4,698",
                 "Gain in all eight analyses",sprintf("%+.2f",expected$estimate)))
   if (!grepl(phrase,content,fixed=TRUE)) stop("Missing figure text ",phrase)
for (file in c(figure,"29_raw/figures/initial_ring_axes.pdf","29_raw/figures/ring_history.png"))
   cat(file,file.size(file),"bytes\n")
cat("All 9 segments, 6 fractions, 3 Welch estimates and required labels checked\n")
