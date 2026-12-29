# Rscript verification/rna/check_94c01_03.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
checks <- raw <- list()
manifest <- read_summary("inputs_inventory.tsv")
checks$inventory <- check_chip("all 19 inputs",manifest,read_ref("inputs_inventory.tsv"))
members <- read_summary("sheet_membership.tsv.gz")
for (k in seq_len(nrow(manifest))) {
  label <- manifest$label[k]
  gen <- substr(manifest$set[k],1,1)
  if (manifest$set[k]=="B_text_export") gen <- "T"
  name <- paste(gen,label,sep="_")
  x <- read_assay(gen,label)
  y <- read_frame(file.path(main,"inputs",paste0(name,".parquet")))
  checks[[name]] <- check_chip(name,x,y)
  for (field in c("FDR","p.value")) if (field %in% names(x)) {
    tag <- paste(name,field)
    raw[[tag]] <- part4(tag,x[[field]],y[[field]],1e-8,relative=TRUE,cut=.05)
  }
  if (gen!="B") next
  z <- read_frame(file.path(verifier,"inputs",paste0(label,".parquet")))
  checks[[paste(name,"second")]] <- check_chip(paste(name,"independent workbook"),x,z)
  for (tab in c("Significant","Upregulated","Downregulated")) {
    idx <- members$source_row[members$label==label & members$tab==tab]+1L
    source <- read_frame(file.path(main,"sheets",paste0(label,"_",tab,".parquet")))
    checks[[paste(name,tab)]] <- check_chip(paste(name,tab),x[idx,],source)
  }
  cat(name,"checked all four sheets\n")
}
checks$qc <- check_chip("summit QC",read_summary("summit_qc.tsv"),read_ref("summit_qc.tsv"))
d <- readRDS(file.path(table_dir,"summit_flags.rds"))
reference <- read_frame(file.path(main,"workbook_rows.parquet"))
for (label in names(d)) {
  x <- d[[label]]
  x$label <- label
  checks[[paste(label,"flags")]] <- check_chip(paste(label,"all summit flags"),x,
                            reference[reference$label==label,])
}
reference <- read_ref("regions.tsv.gz",main)
manifest <- read_summary("region_sets.tsv")
for (k in seq_len(nrow(manifest))) {
  id <- manifest$id[k]
  x <- readRDS(file.path(region_dir,paste0(id,".rds")))
  reference_rows <- reference[x$uid,]
  checks[[paste(id,"regions")]] <- check_chip(paste(id,"geometry"),x,reference_rows)
}
finish_chip(checks,"01_03")
chip_arrays(raw,"01_probability")
