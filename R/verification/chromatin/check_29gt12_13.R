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
source("verification/chromatin/compare_29gt.R")
for (mark in c("early","adult","k4","ac","me1")) {
  stem <- paste0("gene_fragment_",mark,"_")
  side_check(paste0("29gt12_",mark,"_samples"),paste0(stem,"samples.tsv"),c("mode","area","key"),
                "rep","contrast")
  side_check(paste0("29gt12_",mark,"_effects"),paste0(stem,"effects.tsv"),c("mode","area","pop"),
                "n_per_group",c("estimate",gene_intervals))
  source <- record("29_coding/tables",paste0(stem,"depth.tsv"))
  reads <- new(paste0(stem,"samples.tsv"))
  for (method in unique(reads$mode)) for (location in unique(reads$area)) {
    x <- reads[mode==method & area==location]
    stopifnot(identical(x$key,source$key),all(abs(log2(x$high/x$low)-x$contrast)<1e-10))
  }
}
side_check("29gt12_age","gene_fragment_age.tsv",c("mode","area"),c("p12_n","adult_n"),effect_limits)
side_check("29gt13_comparison","gene_activity_comparison.tsv",c("spec","mode","area"),
    c("k4_ctrl","k4_mut","ac_ctrl","ac_mut"),c("k4","ac","effect","low","high","chr_low","chr_high"))
side_check("29gt13_arms","gene_activity_arms.tsv",c("spec","mode","area","mark","condition"),"n","mean_ratio")

