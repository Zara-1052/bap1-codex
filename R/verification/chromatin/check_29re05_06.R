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
# 1e-9 absolute and 1e-10 relative after overlap weighting.
# The validation residuals are accuracy diagnostics near zero.
# Demand nonnegative errors under 1e-8 in either implementation.
for (phase in c("initial","ub")) {
  prefix <- paste0("residue_",phase,"_")
  label <- paste0("29re_",phase,"_")
  key <- c("cut","method","outcome","scale")
  for (result in c("effects.tsv","samples.tsv.gz","verified.tsv")) {
     file <- paste0(prefix,result)
     by <- switch(result,effects.tsv=key,samples.tsv.gz=c(key,"sample"),verified.tsv=c(key,"group"))
     d <- re_old(file)
     fields <- re_numeric(d)
     if (result=="verified.tsv") stopifnot(all(new(file)$validation<1e-8),all(d$validation<1e-8))
     re_compare(paste0(label,sub("[.].*","",result)),file,by,fields,
              thresholds=re_zero(setdiff(fields,"validation")))
  }
  name <- paste0(prefix,"rates.tsv")
  exact <- c("high_all","high_events","low_all","low_events","high_chrom","low_chrom","positive_draws","draws")
  numeric <- setdiff(re_numeric(re_old(name)),exact)
  re_compare(paste0(label,"rates"),name,c("cut","method","event"),numeric,
       thresholds=list(ratio=1,ratio_low=1,ratio_high=1,diff=0,chr_diff_low=0,chr_diff_high=0))
  name <- paste0(prefix,"confirmed_counts.tsv")
  re_compare(paste0(label,"confirmed_counts"),name,c("scope","selection","group"),
             c("median_change","median_level","mean_rna_25kb","gene_RNA"))
  name <- paste0(prefix,"confirmed_genes.tsv")
  stopifnot(identical(new(name)$landmark,re_old(name)$landmark))
  re_compare(paste0(label,"confirmed_genes"),name,"landmark",re_numeric,
             thresholds=list(logFC=0,FDR=.05,endpoint_fdr=.05,log2_adult_genotype=0,
                       log2_early_genotype=0,use_k=.1,use_tri=-.1,use_me1=-.25))
}
impact <- new("direct_impact.tsv")
stopifnot(all(!impact$new_decision),all(impact[method=="raw",shift==0]))
print(impact[which.max(abs(shift)),.(cut,method,outcome,scale,estimate_initial,estimate_ub,shift)])
cat("Verified all three-marker calls, population means, arm-level estimates and confirmed gene identities.\n")
