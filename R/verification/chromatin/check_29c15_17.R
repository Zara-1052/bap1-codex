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
# The R and statsmodels fits use the same unpenalized score equations
# but different IRLS steps and stopping rules. Require all pair IDs,
# roles, assignments, membership, thresholds and discrete signs exactly.
# Absolute 1e-10 mass discrepancy is negligible against a typical 1/1451
# weight. Residual standardized differences and estimates use 1e-8,
# with 1e-10 relative for ESS and bp separations. The validation flags
# remain strict. The unweighted profile arithmetic allows 2e-12.
readback <- function(file,cols,real,atol,rtol=0,threshold=list()) {
  a <- new(file)
  b <- old(file)
  if (!setequal(names(a),names(b))) print(list(extra=setdiff(names(a),names(b)),absent=setdiff(names(b),names(a))))
  if (is.function(real)) real <- real(b)
  compare_tables(paste0("29c_",sub("[.].*","",file)),a,b,cols,real,atol,rtol,thresholds=threshold)
}
base <- c("mode","area","driver","match","baseline")
readback("within_orientation_initial_pairs.tsv.gz",c(base,"split","id"),
         c("weight","selected_gap","held_gap"),1e-10,threshold=list(weight=0,selected_gap=0,held_gap=0))
readback("within_orientation_initial_weights.tsv.gz",c(base,"block","id","nomination"),c("high","low"),1e-10,
         threshold=list(high=0,low=0))
readback("within_orientation_initial_support.tsv.gz",c(base,"split"),
         c("mass_nearer","ess","max_weight","smd","mean_separation","held_rate","adult_lower_rate",
           "assigned","validation","me1_effect","early_effect","adult_effect","k36_effect","ac_effect",
           "midpoint","hidden"),1e-8,1e-10,list(assigned=0,validation=0,ess=100,smd=1e-5))
readback("within_orientation_initial_summary.tsv",base,
         c("min_ess","maximum_smd","assignment","held","held_min","held_max","held_rate","gap","adult_lower_rate"),
         1e-8,1e-10,list(min_ess=100,maximum_smd=1e-5))
readback("within_orientation_initial_failures.tsv",c(base,"split"),character(),0)
early <- c("mode","area","nomination","match","baseline")
readback("me1_within_initial_weights.tsv.gz",c(early,"id"),"weight",1e-10,threshold=list(weight=0))
readback("me1_within_initial_support.tsv",early,function(t)
   setdiff(names(t),c(early,"n","n5","median_distance","tie_high","tie_low",
        grep("_(positive|negative|zero)$",names(t),value=TRUE))),1e-8,1e-10,list(effective=100,max_smd=1e-5))
readback("me1_within_initial_unsupported.tsv",early,character(),0)
readback("me1_within_initial_depth.tsv",c("mode","key","assay","area"),c("mean","p10","p90"),2e-12)
readback("me1_within_initial_data.tsv.gz","block",function(t)names(t)[vapply(t,is.double,TRUE)],2e-12)
cat("Verified the two-half decisions and every three-way H3K36 permutation.\n")
