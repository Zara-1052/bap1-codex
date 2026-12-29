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
source("verification/chromatin/three_marks.R")
# Keep the original 1e-7 validation criterion on the independent
# refits. Inter-implementation agreement is stricter, 1e-9 plus
# 1e-10 relative for weighted lengths and t intervals.
base <- c("population","selection","reference","method")
keys <- list(assignment=base,weights=c(base,"id","landmark"),events=c(base,"event"),
         rna=c(base,"age","arm","library_set"),rna_libraries=c(base,"public_name","arm","library_set"),
         markers=c(base,"scale","area","assay"),marker_libraries=c(base,"key","scale","area","assay"))
counts <- c("n","high","low","n_chr_high","n_chr_low","high_all","high_events","low_all","low_events",
            "positive_draws","draws","high_chrom","low_chrom","age_days")
for (phase in c("initial","ub")) {
  for (name in names(keys)) {
    compressed <- name=="weights" || endsWith(name,"libraries")
    file <- paste0("residue_genes_",phase,"_",name,".tsv",if (compressed) ".gz" else "")
    y <- re_old(file)
    discrete <- if (name=="assignment") counts else setdiff(counts,c("high","low"))
    fields <- setdiff(re_numeric(y),discrete)
    thresholds <- list(high_ess=15,low_ess=15,max_weight=.15,higher=0,comparison=0,estimate=0,low=0,high=0,
          chr_low=0,chr_high=0,score=0,diff=0,ratio=1,ratio_low=1,ratio_high=1)
    re_compare(paste0("29re09_",phase,"_",name),file,keys[[name]],fields,thresholds=thresholds)
  }
  prefix <- paste0("residue_gene_check_",phase,"_")
  name <- paste0(prefix,"weights.tsv")
  both <- rbind(new(name),re_old(name))
  stopifnot(max(both$higher_error,both$comparison_error)<1e-7)
  re_compare(paste0("29re12_",phase,"_weights"),name,c("population","method"),c("higher_error","comparison_error"))
  name <- paste0(prefix,"effects.tsv")
  a <- new(name)
  b <- re_old(name)
  stopifnot(max(a$maximum_error,b$maximum_error,na.rm=TRUE)<1e-7)
  re_compare(paste0("29re12_",phase,"_estimates"),name,
      c("population","method","assay","group","location","contrast","kind"),
      c("estimate","low","high","df","maximum_error"),thresholds=list(estimate=0,low=0,high=0))
}
first <- record("29_residue/historical","first_comparison_mass.tsv")[first_attempt==TRUE]
log <- readLines("../investigations/polycomb/logs/residue_gene_validation.log")
expected <- grep("^Error in err.*Difference",log,value=TRUE)
stopifnot(nrow(first)==1L,length(expected)==1L,endsWith(expected,sprintf("%.12f",first$largest_error)),
          first$original_mass==716,first$corrected_mass==1)
cat("Verified earlier failed comparison and corrected proportions, all arm and marker refits.\n")
