# Rscript verification/contacts/check_37_rebuilt.R
# Final agreement after rebuilding the network references. Require the
# same source identities and depth tables, each chapter 19 field and
# the same discrepancies in the full earlier 37e comparison.
source("verification/contacts/compare.R")
source("verification/contacts/rebuilt_references.R")
source("shared/formats.R")
base <- "verification/contacts"
out <- file.path(base,"rebuilt")
prior <- "../investigations/nuclear/results"
inputs <- reference_directory(37)
reports <- file.path(inputs,"metadata")
sha <- function(path) digest::digest(file=path,algo="sha256")
checks <- list()
groups <- c("lab100","public_unmasked","public_extended","public_common","lab25")

# 1. Read the fresh native scope records. In the 25 kb laboratory
# study one file was held at a time, so the separately derived mask
# comparison in check_37c.R takes the place of the old source report.
native <- library_records <- list()
for(study in groups) {
  roster <- readRDS(file.path("37_nuclear/tables",paste0(study,"_grid.rds")))$sources
  generation <- list()
  for(name in roster$sample) {
      location <- file.path(inputs,study,name)
      record <- jsonlite::fromJSON(paste0(location,".json"))
      stopifnot(record$details$sample==name,
                record$bins_sha==sha(paste0(location,".parquet")),
                record$blocks_sha==sha(paste0(location,".npz")))
      generation[[name]] <- as.data.table(record$details)
      library_records[[paste(study,name)]] <- data.table(study,sample=name,
                       bins=record$details$n,pixels=record$details$pixels,
                       masks=record$key$masks,panels=record$key$panels,
                       code=record$key$version,blocks=record$blocks_sha,table=record$bins_sha)
  }
  current <- rbindlist(generation)
  old <- fread(file.path(prior,paste0(study,"_depth.tsv")))
  # Exact raw counts. JSON and Python text round trips can move the
  # floating balanced total by one final digit. Retain the 37e allowance.
  checks[[study]] <- check_columns(current,old,paste(study,"depth"),keys="sample",
             relative=1e-11,exact=setdiff(names(old),"valid_trans_balanced"))
  if(study!="lab25") {
      companions <- if(study %in% c("lab100","public_unmasked"))
          c("depth","sources","support") else c("depth","coverage")
      for(kind in companions) {
          filename <- paste0(study,"_",kind,".tsv")
          fresh <- file.path(reports,filename)
          original <- file.path(prior,filename)
          native[[filename]] <- data.table(file=filename,new=sha(fresh),original=sha(original))
          a <- fread(fresh,integer64="character")
          b <- fread(original,integer64="character")
          # Preserve the order of individual sample rows and panel labels.
          checks[[filename]] <- check_columns(a,b,filename)
      }
  }
}
scope <- rbindlist(library_records)
stopifnot(nrow(scope)==38L,!anyDuplicated(scope,by=c("study","sample")))
write_precise(scope,file.path(out,"37_references.tsv"))
identity <- rbindlist(native)
identity[,same:=new==original]
print(identity[,.(file,same)])
write_precise(identity,file.path(out,"37_native_exports.tsv"))

# 2. The reference comparison was originally split over four logs.
# Require the same reported maximum and affected rows for every field.
initial <- rbindlist(lapply(setdiff(groups,"public_extended"),function(x)
    fread(file.path(base,paste0("37e_",x,".tsv")))))
rerun <- fread(file.path(out,"37e_lab100.tsv"))
stopifnot(nrow(rerun)==38L*148L)
checks$original <- check_columns(rerun,initial,"all 37e discrepancy records",
                               keys=c("stage","field"))
older <- fread(file.path(base,"37_order.tsv"))
now <- fread(file.path(out,"37_order_lab100.tsv"))
comparison <- now[,.(study,sample,bins=positions,cells_19d=used,different_19d=different_used,
                         other_numerical=other,max_other=largest,sha256=current_bins)]
checks$order <- check_columns(comparison,older,"31 maps in source order",keys=c("study","sample"))
stopifnot(sum(now$used)==54615708,all(now$different_used==0))
checks$bridge <- check_columns(fread(file.path(out,"37_bridge.tsv")),
    fread(file.path(base,"37_bridge.tsv")),"reconstructed chapter 19 effects",
    keys=c("study","gene","gid","target"))
write_comparisons(checks,"rebuilt/37_reconciliation.tsv")
