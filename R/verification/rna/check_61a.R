# From research/R in mariner_env   Rscript verification/rna/check_61a.R
source("verification/rna/state_tables.R")
manifest <- rbind(read61("inputs.tsv",archived61)[c("source","role","bytes","sha256")],
  setNames(read61("retained.tsv",archived61)[c("path","role","bytes","sha256")],
           c("source","role","bytes","sha256")))
paths <- ifelse(startsWith(manifest$source,"/"),manifest$source,file.path("..",manifest$source))
manifest$available <- file.exists(paths)
manifest$size_now <- file.size(paths)
manifest$hash_now <- vapply(paths,function(path)
  if (file.exists(path)) digest::digest(file=path,algo="sha256",serialize=FALSE) else NA_character_,"")
manifest$matched <- with(manifest,size_now==bytes & hash_now==sha256)
write.table(manifest,"verification/rna/61_inputs.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(manifest[!manifest$available,])
stopifnot(all(manifest$matched[manifest$available]),
          all(basename(paths)[!manifest$available]=="Mouse_Cereb_ATAC_CREs_SE.rds"))
checks <- lapply(c("bulk.tsv","states.tsv","p63_omitted.tsv"),check61)
checks$elements <- check61("elements.parquet",read61("elements.rds"))
write_checks(do.call(rbind,checks),"verification/rna/61a.tsv")
