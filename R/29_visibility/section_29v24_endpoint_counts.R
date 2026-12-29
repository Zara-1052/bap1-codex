# 29_visibility/section_29v24_endpoint_counts.R
# Does changing the reference rescue apparently low H3K27me3 at the same active genes?
# Unit    one site or calibration window and one adult H3K27me3 library, original or mapped twice
# Inputs  29r11 counts, 29r18 calls, 29re08 confirmed genes and 29v03–05 paired spot records
# Outputs 29_visibility/tables/ endpoint_mask_counts.tsv.gz, endpoint_labels.tsv.gz and endpoint_profiles.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v24_endpoint_counts.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_draws.R")
primary <- "29_raw/tables/precision"
genes <- fread("29_residue/tables/residue_genes_initial_locations.tsv")
calls <- fread(file.path(primary,"raw_adult_site_map30.tsv.gz"))
active <- fread(file.path(primary,"raw_adult_active_map30.tsv.gz"))
baseline <- fread(file.path(primary,"raw_adult_reference_map30.tsv.gz"))
library <- fread(file.path(primary,"raw_adult_samples.tsv"))
meta <- fread(file.path(out,"mask_h3k27_libraries.tsv"))[stage=="adult"]
previous <- fread(file.path(out,"mask_subset_counts.tsv.gz"))[panel=="summit"]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
coordinates <- c("landmark","chrom","start","end")

# 29v24.1  Attach the three-mark labels by exact summit and coordinate ----
# A positive change and a low endpoint can coexist. Carry the
# original count-model calls and identify the 44 selected genes
# without using their measured endpoint.
d <- calls[primary==TRUE]
identified <- d[match(genes$landmark,landmark)]
stopifnot(nrow(d)==4752L,!anyDuplicated(genes$landmark),
          identical(identified[,..coordinates],genes[,..coordinates]))
d[,gene_panel:=landmark %in% genes$landmark]
d[,three_mark:=landmark %in% genes[confirmed=="higher",landmark]]
print(d[,.(n=.N,gain=sum(gain),below=sum(below)),by=.(gene_panel,three_mark)])
labels <- d[,.(landmark,chrom,start,end,new_site,gene_panel,three_mark,gain,loss,above,below,gain_below)]
write_precise(labels,file.path(out,"endpoint_labels.tsv.gz"))

# 29v24.2  Add the historical reference windows to the query ----
# Leave out every held chromosome from calibration. Retain
# near-active reference windows here so 29v25 can also test
# removing them without remapping either measurement.
sites <- active[match(d$landmark,landmark)]
ref <- baseline[held==FALSE]
query <- rbind(sites[,..coordinates],ref[,..coordinates])
stopifnot(identical(sites[,..coordinates],d[,..coordinates]),!anyDuplicated(query$landmark),
          all(query$end-query$start==4001L),nrow(ref)==11393L,sum(!ref$near_active)==11303L)
ids <- meta$run_accession
stopifnot(identical(ids,library$key),identical(meta$condition,library$condition),
          identical(meta$condition,rep(c("ctrl","mut"),4L)),all(meta$rep==rep(1:4,each=2L)))
raw <- rbind(sites[,..ids],ref[,..ids])
profiles <- fread(file.path(out,"mapping_receipts.tsv"))[match(ids,run)]
stopifnot(all(profiles$selected==2000000L))
write_precise(profiles,file.path(out,"endpoint_profiles.tsv"))

# 29v24.3  Recount each reference from the actual paired placements ----
# Use a proper autosomal fragment and both mate qualities at
# least 30. Each midpoint can enter all eligible overlaps.
profile_counts <- function(i) {
  spots <- read_paired_spots(ids[i])
  measured <- list()
  for (ref in mask_labels) {
    index <- midpoint_hits(spots,ref,query)
    stopifnot(length(index$ids)==profiles[[paste0(ref,"_high")]][i])
    n <- index$after-index$before
    for (j in which(!duplicated(query$chrom))) {
      direct <- sum(index$ids>=index$start[j] & index$ids<index$end[j])
      if (n[j]!=direct) stop(ids[i]," ",ref," ",query$landmark[j])
    }
    measured[[ref]] <- n
  }
  cat(ids[i],"both references checked\n")
  measured
}
results <- parallel::mclapply(seq_along(ids),profile_counts,mc.cores=workers,mc.preschedule=FALSE)
if (any(vapply(results,inherits,TRUE,"try-error"))) stop("Inspect paired count log")
prior <- previous[match(d$landmark,key)]
stopifnot(all(prior$start==d$start & prior$end==d$end),identical(prior$chrom,d$chrom))
table <- copy(query)
for (label in c("original",mask_labels)) for (i in seq_along(ids)) {
  value <- if (label=="original") raw[[i]] else results[[i]][[label]]
  if (label!="original") stopifnot(all(value[seq_len(nrow(d))]==prior[[paste(ids[i],label,sep="_")]]))
  column <- paste(label,ids[i],sep="_")
  table[,(column):=value]
}
write_precise(table,file.path(out,"endpoint_mask_counts.tsv.gz"))
cat("Saved",nrow(table),"windows and",3L*length(ids),"count columns in",out,"\n")
