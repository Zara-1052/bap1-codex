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
out <- "29_coding/tables"
# Against input files originally emitted at 15 significant digits,
# use 2e-11 for arithmetic-order differences in ranked correlations
# and least squares. Keep exact region and sample membership and
# every decision count, including directions and ties. Thresholds
# are tested independently for the 95% limits of interest.
for (assay in c("me1","adult","early","normal","ac")) {
  file <- paste0("coding_",assay,"_subsets.tsv")
  compare_tables(paste0("29c19_subsets_",assay),new(file),old(file),c("mark","group"),
    c("median","mean","q10","q90","rho_adult","rho_early","rho_age"),atol=2e-11)
  file <- paste0("coding_",assay,"_examples.tsv")
  a <- new(file)
  b <- old(file)
  real <- intersect(c("fraction","min_overlap","Fold","FDR","minimum_reciprocal10","baseMean",
        "early_lfc","early_se","early_q","adult_lfc","adult_se","adult_q","interaction_lfc","interaction_se",
        "interaction_q","logFC","p","q"),names(a))
  compare_tables(paste0("29c19_examples_",assay),a,b,"id",real,atol=2e-11,
                 thresholds=list(logFC=0,q=.05))
}
files <- list(release_correlations=c("model","region"),release_direction=c("model","region","selection"),
    methyl_associations=c("model","group","predictor","outcome"),
    methyl_omissions=c("model","group","predictor","outcome","held"),
    methyl_rates=c("predictor","outcome","subset","endpoint"))
counts <- c("n","n_input","n_chr","n_historical","n_excluded","opposite","same","neg","pos","up","down","fitted",
      "n_q_lower","n_q_upper","events_case","n_case","events_other","n_other","nchrom","eligible_boot","nonzero_boot",
      "n_case_chr","n_other_chr")
for (label in names(files)) {
  file <- paste0("coding_",label,if (label=="methyl_omissions") ".tsv.gz" else ".tsv")
  a <- new(file)
  b <- old(file)
  real <- setdiff(names(b),c(counts,files[[label]]))
  compare_tables(paste0("29c_",label),a,b,files[[label]],real,atol=2e-11,rtol=1e-12,
                 thresholds=list(rho=0,pearson=0,R2cv=0,low=0,high=0,diff_lo=0,diff_hi=0,rr_lo=1,rr_hi=1))
}
cat("All subgroup summaries, direction counts, associations, omissions and quartile comparisons checked.\n")
