# Rscript verification/chromatin/check_25tu.R
# Historical paired files print six decimals. Preserve these exactly.
# Compare the 52 report values as strings including decimal signs.
source("verification/chromatin/compare_printed.R")
out <- "25_assays/tables/revisions"
ref <- "../reviews/opus_audit/fix_rerun"
targets <- list(libraries=c("name","age","mark","genotype","date"),
  element_effects="column",heldout_groups=c("group","ub_sel","ac_sel"),
  heldout_summary=c("group","quantity"),effects_by_date=c("date","age","mark","group"),
  level_strata=c("stratifier_old","stratifier_new","q"),compartment_matched=c("focal","pc","mark","age"),
  compartment_summary=c("mark","age","table","pcq","dist","pcAB"))
for (k in names(targets)) {
  file <- paste0(k,"_compare.tsv")
  report <- fread(file.path(ref,"results",file),na.strings=c("NA",""))
  data <- fread(file.path(out,file),na.strings="NA")
  if (k=="level_strata") {
    n <- which(names(report)=="stratifier_new")
    stopifnot(length(n)==2L,identical(report[[n[1]]],report[[n[2]]]))
    setnames(report,n[1],"matching")
  }
  if (startsWith(k,"compartment")) {
    if ("pcq" %in% names(data)) data[is.na(pcq),pcq:=-9L]
    data[,affected:=NULL]
    data[,"_merge":="both"]
  }
  compare_printed(paste0("25t_",k),data,report,targets[[k]],"%.6f",
                  exact=grep("^n_|^readable_total",names(data),value=TRUE))
}
x <- fread(file.path(out,"quoted_values.tsv"),na.strings="NA")
a <- fread(file.path(ref,"number_changes.tsv"),na.strings=c("","NA"))
a[,row:=.I]
values <- c("row","old","new","changed","ring1b_260810_pairs_only_new")
compare_tables("25u_claims",x[,..values],a[,..values],"row")
fwrite(merge(x,a[,.(row,quantity,source,evidence)],by="row"),
       "verification/chromatin/25u_statement_map.tsv",sep="\t",na="NA")
cat("Quote rows map to the original rerun, before the final figure label revision\n")
