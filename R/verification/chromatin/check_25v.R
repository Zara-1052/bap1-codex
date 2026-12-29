# Rscript verification/chromatin/check_25v.R
# Require exact library, group, element and side assignments. Allow
# 1e-11 absolute on log2 effects from double-precision calculations.
source("verification/chromatin/compare_tables.R")
root <- "22_ubiquitin/tables/temporal"
out <- "25_assays/tables/revisions"
audit <- "../reviews/opus_audit/code_main/results"
fixed <- file.path(audit,"temporal_fixedfrag")
peaks <- fread(file.path(root,"peak_counts.tsv.gz"))
former <- fread(file.path(fixed,"peak_counts.tsv.gz"))
stopifnot(identical(peaks$id,former$id),identical(names(peaks),names(former)))
compare_tables("25v_fixed_counts",peaks,former,"id")
flags <- fread(file.path(root,"element_effects.tsv.gz"))[,.(id,base_ok)]
compare_tables("25v_fixed_flags",flags,file.path(fixed,"element_effects.tsv.gz"),"id")
metadata <- fread(file.path(root,"libraries.tsv"))
locations <- fread("25_assays/tables/revisions/libraries_compare.tsv")
metadata[,path:=locations$path_new[match(name,locations$name)]]
metadata[age=="P12",path:=file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                   "scratch/opus_audit/code_main/fragments_fixed",paste0(name,".parquet"))]
compare_tables("25v_fixed_samples",metadata,file.path(fixed,"libraries.tsv"),"name")
effects <- fread(file.path(out,"temporal_variants.tsv"))
summary <- fread(file.path(out,"temporal_variant_summary.tsv"))
sources <- c(original_counts=file.path(audit,"temporal_audit_original_counts"),
             fixedfrag=file.path(audit,"temporal_audit_fixedfrag"),
             newcounts="../reviews/opus_audit/fix_rerun/results/temporal_audit_newcounts")
for (release in names(sources)) {
  ver <- if(release=="original_counts")"historical" else "full"
  x <- effects[version==ver,!c("version")]
  id <- c("group","ub_sel","ac_sel")
  compare_tables(paste0("25v_",release),x,paste0(sources[release],"_groups.tsv"),id,
                 setdiff(names(x),c(id,"n","shared_date_side")),1e-11)
  y <- dcast(summary[version==ver],group~quantity,value.var=c("mean","min","max"))
  setnames(y,sub("^(mean|min|max)_(.*)$","\\2_\\1",names(y)))
  file <- paste0(sources[release],"_summary.tsv")
  h <- lapply(readLines(file,n=2L),function(z)strsplit(z,"\t",fixed=TRUE)[[1]])
  old <- fread(file,skip=3L,header=FALSE)
  setnames(old,c("group",paste(h[[1]][-1L],h[[2]][-1L],sep="_")))
  compare_tables(paste0("25v_",release,"_summary"),y,old,"group",names(y)[-1L],1e-11)
}
cat("Full matrix, original half, restored count and repeated estimates all checked\n")
