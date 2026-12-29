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
source("shared/measurements.R")
keys <- c("contrast","area","stage","mark","measure")
side_check("29gt09_locations","gene_locations.tsv.gz",keys,c("n","n_per_group"),c("estimate",gene_intervals))
side_check("29gt09_library","gene_location_library.tsv.gz",c(keys,"track"),"n","comparison")
side_check("29gt09_age","gene_location_timing.tsv",c("contrast","area","measure"),
           c("n","p12_n","adult_n"),effect_limits)
v <- new("gene_location_timing.tsv")[area=="local" & measure=="ratio"]
initial <- new("timing_gene_histone.tsv")[contrast=="expressed"]
for (field in c("early","adult","interaction")) stopifnot(abs(v[[field]]-initial[[field]])<1e-8)
checks <- c("estimate",gene_intervals)
side_check("29gt10_locations","gene_cross_location.tsv",c("area","assay","scheme"),c("n_per_group","local_minus_n_per_group"),
           c(checks,paste0("local_minus_",checks)))
side_check("29gt10_library","gene_cross_library.tsv.gz",c("region","assay","track","scheme"),signs="ratio")
base <- new("gene_locations.tsv.gz")[stage=="adult" & endsWith(area,"_common") & measure=="ratio"]
base[,area:=sub("_common","",area,fixed=TRUE)]
y <- new("gene_cross_location.tsv")[scheme=="projection"]
i <- base[y,on=c("area","mark"="assay"),which=TRUE]
stopifnot(length(i)==18L,!anyNA(i),!anyDuplicated(i),all(abs(base$estimate[i]-y$estimate)<1e-8))
for (name in c("gene_cross_location.tsv","gene_cross_library.tsv.gz")) {
  key <- c("scheme","assay",if (name=="gene_cross_location.tsv") "area" else c("region","track"))
  x <- new(name)[scheme!="both"]
  y <- record(earlier,name)
  fields <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c("n_per_group","local_minus_n_per_group"))
  compare_tables(paste0("29gt10_earlier_",sub("[.]tsv.*","",name)),x,y,key,fields,atol=2e-10,rtol=2e-8)
}
for (copy in c("current","earlier")) {
  path <- if (copy=="current") reference else earlier
  x <- new("gene_illustration.tsv.gz")
  y <- record(path,"gene_illustration.tsv.gz")
  for (field in c("local_K27","local_ub","local_ac")) set(y,j=field,value=float32(y[[field]]))
  fields <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],"center")
  compare_tables(paste0("29gt11_",copy),x,y,"landmark",fields,atol=1e-12,
     thresholds=setNames(as.list(rep(.05,3L)),grep("^padj",fields,value=TRUE)))
  name <- if (copy=="current") "gene_illustration_counts.tsv" else "gene_illustration_counts_initial.tsv"
  compare_tables(paste0("29gt11_counts_",copy),new(name),record(path,"gene_illustration_counts.tsv"),
           c("stage","quarter"),c("mean","median","q10","q90","chosen","held"),atol=1e-12)
}
a <- new("gene_illustration_counts.tsv")
b <- new("gene_illustration_counts_initial.tsv")
cat("Earlier tested denominator changes",sum(a$n_tested!=b$n_tested),"of",nrow(a),"groups\n")
side_check("29gt11_events","gene_illustration_rates.tsv",c("subset","endpoint"),
  exact=c("events_case","n_case","events_other","n_other","nchrom","eligible_boot",
          "nonzero_boot","n_case_chr","n_other_chr"),signs=c("diff","diff_lo","diff_hi"),atol=1e-12,rtol=0)

