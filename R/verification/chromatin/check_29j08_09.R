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
out <- "29_joint/tables"
site <- new("joint_sites_plotted.tsv.gz")
compare_tables("29j08_handoff",site,old("joint_sites_all.tsv.gz"),"landmark")
expected <- site[,.(n=.N,new=sum(relative_new),mean_log2=mean(me3_d),percent=100*mean(relative_new)),by=.(early,k36)]
compare_tables("29j08_matrix",new("joint_heatmap.tsv"),expected,c("early","k36"),
                c("mean_log2","percent"),atol=1e-13)
# Decimal reading can move an endpoint by the final digit. Require
# identical fractions and denominators, and 1e-13 for level values.
a <- new("survival_plot.tsv")
b <- old("survival_plot.tsv")
a[,i:=.I]; b[,i:=.I]
compare_tables("29j08_survival",a,b,c("group","i"),c("fraction","level"),atol=1e-13)
first <- new("initial_survival.tsv")
stopifnot(nrow(first)==1351L,first[,all(fraction==rev(seq_len(.N))/.N),by=group][,all(V1)])
compare_tables("29j08_pairs",new("paired_plot.tsv"),old("paired_plot.tsv"),c("group","track_pair"),
             "ratioD",atol=2e-9)
for (scope in c("training","holdout","all")) {
  report <- old(paste0("joint_ratio_",scope,".tsv.gz"))[test=="combined" & window=="local" & mode=="loc"]
  estimate <- new("paired_summary.tsv")[group==scope]
  fields <- c("ratioD","ratio_low","ratio_high")
  stopifnot(max(abs(as.matrix(estimate[,..fields])-as.matrix(report[,..fields])))<2e-9)
}
print(new("survival_denominators.tsv"))
for (plot in c("joint.pdf","joint.png","initial_curve.pdf")) {
  path <- file.path("29_joint/figures",plot)
  stopifnot(file.size(path)>1000)
  cat(path,file.size(path),"bytes\n")
}
