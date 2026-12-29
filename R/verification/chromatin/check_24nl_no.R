# Test exact edgeR discoveries under both designs and every shifted
# mutant offset. Method-specific scales differ by <1e-13. Allow 1e-6 on
# nonlinear fit medians, a fraction of typical published precision and
# the same magnitude as changes that affect the convergence criterion.
# A discrete BH or directional difference is never accepted.
library(data.table)
source("24_normalization/bin_matrices.R")
source("verification/chromatin/compare_tables.R")
source("shared/decimal_input.R")
root <- "24_normalization/tables"
base <- "../reviews/opus_audit/norm_compare"
ref <- file.path(base,"results")
audit <- file.path(base,"verify/results")
read_section <- function(path,chars=character()) {
  d <- fread(path,integer64="double",na.strings=c("NA",""),colClasses=if (length(chars)) list(character=chars) else NULL)
  for (key in names(d)[vapply(d,is.character,TRUE)])
    set(d,i=which(d[[key]]==""),j=key,value=NA_character_)
  d
}

source("24_normalization/peak_models.R")
d <- file.path(root,"independent")
for (assay in marks) {
  name <- paste0("peak_calls_",assay,".tsv")
  key <- c("system","mark","method","design")
  compare_tables(paste0("24nl_",assay),read_section(file.path(root,name)),read_section(file.path(ref,name)),key,
                 "median_logFC",atol=1e-6,thresholds=list(median_logFC=0))
  sweep <- paste0("peak_calls_offset_sweep_",assay,".tsv")
  # seq() produces binary64 neighbors around some tenths. write.table
  # recorded a decimal key. Verify the exact pilot order and original
  # display, then require the calls at each such position to be identical.
  full <- read_section(file.path(root,sweep))
  old <- read_section(file.path(ref,sweep))
  expected <- seq(-1,1,by=.2)
  stopifnot(all(full$S==expected),all(old$S==as.numeric(format(expected,trim=TRUE,digits=15L))))
  full[,S:=as.numeric(format(S,trim=TRUE,digits=15L))]
  compare_tables(paste0("24nl_sweep_",assay),full,old,c("mark","S"))
  for (label in c("r_calls_","r_offsets_")) {
    name <- paste0(label,assay,".tsv")
    key <- if (label=="r_calls_") c("mark","scale") else c("mark","method","unit")
    x <- read_section(file.path(d,name))
    y <- read_section(file.path(audit,name))
    compare_tables(paste0("24no_",label,assay),x,y,key,intersect(names(x),"S"),atol=1e-12)
  }
  # Verify saved fits against their own BH families, explicit group
  # coding and the one-time filter. Preserve original cutoffs by ID.
  folder <- file.path(root,"fits",assay)
  cohort <- readRDS(file.path(folder,"cohort.rds"))
  counts <- readRDS(matrix_file(root,"adult",assay,"main"))$peaks
  population <- read_section(file.path(folder,"population.tsv.gz"))
  accepted <- edgeR::filterByExpr(edgeR::DGEList(counts=counts,lib.size=cohort$units$N),
               group=cohort$units$genotype)
  stopifnot(all(accepted==cohort$kept),all(accepted==population$included),
            all(cohort$counts==counts[accepted,,drop=FALSE]))
  checks <- list()
  for (file in setdiff(list.files(folder,pattern="[.]rds$"),"cohort.rds")) {
    y <- readRDS(file.path(folder,file))
    group <- cohort$units$genotype=="mut"
    result <- y$tested
    stopifnot(all(y$design[,ncol(y$design)]==group),nrow(result)==sum(accepted),
              all(abs(result$FDR-p.adjust(result$PValue,"BH"))<1e-12),
              all(y$effective_size==cohort$units$N*2^(-y$scale)))
    checks[[file]] <- data.table(file=file,n=nrow(result),above=sum(result$logFC>0),
                  below=sum(result$logFC<0),near=min(abs(result$FDR-.05)))
  }
  fwrite(rbindlist(checks),file.path("verification/chromatin/fields",paste0("24nl_verified_",assay,".tsv")),sep="\t")
}
compare_tables("24nm_diffbind",read_section(file.path(root,"depth_vs_diffbind_labels.tsv")),
       read_section(file.path(ref,"depth_vs_diffbind_labels.tsv")),c("mark","lab","edgeR_depth"))
compare_tables("24no_extra",read_section(file.path(d,"r_calls_H2AK119ub_extra.tsv")),
       read_section(file.path(audit,"r_calls_H2AK119ub_extra.tsv")),c("mark","scale"))
print(read_section(file.path(root,"corrected_peak_calls.tsv"))[version=="combined"])
print(read_section(file.path(d,"r_me3_registered.tsv")))

