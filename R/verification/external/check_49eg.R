# Rscript verification/external/check_49eg.R
# Follow the archived 1e-8 cross-check for library contrasts. Preserve
# all positive/negative/zero calls, held-out signs and CI limits. The
# balancing equations force several fitted residuals to numerical zero,
# so record their raw signed differences separately from outcome signs.
source("verification/core/compare.R")
source("shared/precision.R")
source("49_four_dna/paired_profiles.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
ref <- "../investigations/four_dna/results"
key <- c("analysis","method")
control <- c(key,"train","band","stage","form","role","contrast")
keys <- list(control_check=control,subset_control=control,markers=c(key,"contrast"),
             rna=c(key,"contrast"),distributions=c(key,"band","arm","form"))
ev <- residuals <- list()
for (tag in names(keys)) {
  file <- paste0(tag,".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  id <- keys[[tag]]
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  exact <- c(id,"sites","typed","nonzero","positive","negative","zero")
  numeric <- setdiff(names(y),exact)
  fields <- switch(tag,rna=numeric,distributions=c("median","Q25","Q75"),markers=c("checked_m","checked_k",
    "held_control_m","held_control_k","held_rna"),"delta")
  for (field in fields) {
    used <- rep(TRUE,nrow(x))
    both <- merge(x,y,by=id,suffixes=c("_R","_archive"))
    a <- both[[paste0(field,"_R")]]
    b <- both[[paste0(field,"_archive")]]
    if (field=="delta") {
      zero <- both$role=="fit" & both$method!="frozen" & both$form %in% c("T","H")
      stopifnot(max(abs(a[zero]),abs(b[zero]))<1e-7)
      selected <- which(zero & sign(a)!=sign(b))
      residuals[[tag]] <- data.frame(both[selected,id],actual=a[selected],archived=b[selected])
      stopifnot(all(sign(a[!zero])==sign(b[!zero])))
    } else {
      x[[paste0(field,"_sign")]] <- sign(x[[field]])
      y[[paste0(field,"_sign")]] <- sign(y[[field]])
    }
  }
  ev[[tag]] <- compare_tables(x,y,tag,id,numeric,atol=1e-8,rtol=5.1e-13)
}
write_precise(do.call(rbind,residuals),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49e_zero_balance.tsv"))
earlier <- read_tsv(file.path(Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables"),"four_rna_check.tsv"))
prior <- subset(earlier,roster=="held_adult" & age=="adult")
q <- subset(read_tsv(file.path(tables,"rna.tsv")),analysis=="genes" & method=="frozen")
i <- match(old_names[q$contrast],prior$contrast)
ev$RNA <- compare_tables(q[c("estimate","lib_lo","lib_hi")],
   setNames(prior[i,c("value","lo","hi")],c("estimate","lib_lo","lib_hi")),"gene_RNA",
       numeric_fields=c("estimate","lib_lo","lib_hi"),atol=1e-8)
save_comparison(do.call(rbind,ev),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49eg.tsv"))
