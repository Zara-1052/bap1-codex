# Rscript verification/contacts/check_37_order_rebuilt.R
# Can the saved chapter 19 reference-order measurements be distinguished
# from an independent remeasurement of each source map? Check every bin
# and three complete block products in the previously generated R results.
# These are a separate target from the native-order results in check_37e.R.
source("verification/contacts/compare.R")
source("verification/contacts/rebuilt_references.R")
source("shared/formats.R")
root <- "verification/contacts/network_order"
native <- reference_directory(37)
tables <- "37_nuclear/tables"
studies <- strsplit(Sys.getenv("HIC_NUCLEAR_STUDIES",
    "lab100,lab25,public_unmasked,public_extended"),",",fixed=TRUE)[[1]]
chosen <- strsplit(Sys.getenv("HIC_NUCLEAR_SAMPLES",""),",",fixed=TRUE)[[1]]
summary <- evidence <- list()

# Historical multiplication is expected to agree exactly in each
# chromosome block and every predictor supplied to 19. Different low
# bits in the remaining O/E values must meet the original 1e-9 bound.
for(study in studies) {
  grid <- readRDS(file.path(tables,paste0(study,"_grid.rds")))
  samples <- grid$sources$sample
  if(length(chosen)) samples <- intersect(samples,chosen)
  stopifnot(length(samples)>0L)
  for(id in samples) {
    tag <- paste(study,id,sep="/")
    old <- file.path(root,tag)
    fresh <- file.path(native,tag)
    signed <- jsonlite::fromJSON(paste0(old,".json"))
    reference <- jsonlite::fromJSON(paste0(fresh,".json"))
    paths <- list(c(old,".rds",signed$bins_sha),c(old,"_blocks.rds",signed$blocks_sha),
                  c(fresh,".parquet",reference$bins_sha),c(fresh,".npz",reference$blocks_sha))
    for(x in paths) stopifnot(digest::digest(file=paste0(x[1],x[2]),algo="sha256")==x[3])
    previous <- readRDS(paste0(old,".rds"))
    measured <- as.data.table(read_parquet(paste0(fresh,".parquet")))
    used <- c("chrom","start","end","brd4_tx_loss","etv1_tx_gain","etv1_tx_loss",
        grep("_(observed|conditional|expected)_(gene|enh)$|_observed_all$|_cis_",names(previous),value=TRUE))
    strict <- names(previous)[!grepl("_oe_",names(previous))]
    stopifnot(length(used)==28L,all(used %in% strict))
    observed <- check_columns(previous,measured,tag,tolerance=1e-9,exact=strict)
    observed[,in_19:=field %in% used]
    blocks <- readRDS(paste0(old,"_blocks.rds"))
    comparison <- read_npz(paste0(fresh,".npz"))
    stopifnot(identical(blocks$chrom,comparison$chrom),identical(blocks$names,comparison$names))
    for(k in c("raw","balanced","size")) {
      stopifnot(identical(dim(blocks[[k]]),dim(comparison[[k]])))
      counts <- check_columns(data.frame(value=c(blocks[[k]])),
          data.frame(value=c(comparison[[k]])),paste(tag,k,"blocks"))
      counts[,in_19:=FALSE]
      observed <- rbind(observed,counts)
    }
    evidence[[tag]] <- observed
    summary[[tag]] <- observed[,.(study=study,sample=id,positions=nrow(previous),
        used=sum(n[in_19]),different_used=sum(different[in_19]),
        other=sum(different[!in_19]),largest=max(max_abs),failures=sum(failures),
        current_bins=signed$bins_sha,reference_bins=reference$bins_sha,
        current_blocks=signed$blocks_sha,reference_blocks=reference$blocks_sha)]
    print(summary[[tag]][,1:8])
  }
}
records <- rbindlist(summary)
suffix <- paste(c(studies[1],if(length(chosen)) chosen[1]),collapse="_")
write_precise(records,paste0("verification/contacts/rebuilt/37_order_",suffix,".tsv"))
write_comparisons(evidence,paste0("rebuilt/37_order_fields_",suffix,".tsv"))
stopifnot(!any(records$different_used))
print(records[,.(libraries=.N,used=sum(used),other=sum(other),largest=max(largest)),by=study])
