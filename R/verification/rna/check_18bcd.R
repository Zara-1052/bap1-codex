# From research/R in mariner_env run   Rscript verification/rna/check_18bcd.R
source("verification/rna/check_table.R")
source("shared/formats.R")
out <- "18_local_rna/tables"
ref <- "../investigations/local_rna/results"
v <- "verification/rna"
sites <- read.delim(file.path(out,"sites.tsv"))
counts <- read.delim(file.path(out,"counts.tsv.gz"))
checks <- list()
add <- function(name,key = NULL) {
  checks[[name]] <<- compare_sheet(file.path(out,name),file.path(ref,name),name,key = key)
}
add("sites.tsv")
membership <- readRDS(file.path(out,"membership.rds"))
checks$membership <- compare_sheet(membership,read_parquet("../investigations/acquisition/results/ring_early_only.parquet"),"ring_panel")
archived <- read_check(file.path(ref,"annotation_inputs.tsv"))
p <- normalizePath("../investigations/acquisition/results/ring_early_only.parquet")
inputs <- rbind(read.delim(file.path(out,"annotation_inputs.tsv")),
                data.frame(version = "membership",path = p,bytes = file.size(p),
                           sha256 = digest::digest(file = p,algo = "sha256")))
checks$input <- compare_sheet(inputs,archived,"input")
for (tag in c("M25","M10")) {
  add(paste0("local_annotation_",tag,".tsv.gz"))
  add(paste0("known_junctions_",tag,".tsv.gz"))
  add(paste0("context_",tag,".tsv"))
}
add("counts.tsv.gz")
add("junctions.tsv.gz",c("site_id","sample","strand","left","right"))
bam <- read.delim(file.path(out,"bam_inputs.tsv"))
actual <- jsonlite::read_json(file.path(ref,"bam_inputs.json"))
audit <- do.call(rbind,lapply(actual,function(x) {
  fields <- x[c("sample","accession","bam","bam_bytes","index_bytes","mapped_records","unmapped_records","n_junction_rows")]
  missing <- setdiff(c("flagged_dup","inconsistent_mates"),names(x$qc))
  as.data.frame(c(fields,x$qc,setNames(as.list(rep(0L,length(missing))),missing)))
}))
checks$qc <- compare_sheet(bam,audit,"bam_qc")
a <- readRDS(file.path(out,"profiles.rds"))
b <- read_npz(file.path(ref,"profiles.npz"))
stopifnot(identical(dim(a$base),dim(b$base)),identical(dimnames(a$base)[[1]],b$site_id),
          identical(dimnames(a$base)[[2]],b$sample),all(a$bins == b$bins))
checks$profile <- data.frame(table = "base_array",field = "base",rows = length(a$base),checked = length(a$base),
    missing_disagreement = 0L,outside = sum(a$base != b$base),decision = 0L,max_abs = max(abs(a$base-b$base)),
    largest_key = NA,example_key = NA,current = NA,reference = NA,pass = all(a$base == b$base))
write_checks(do.call(rbind,checks),file.path(v,"18bcd.tsv"))

# Recreate the random direct checks. NumPy supplies PCG64 draws and the
# original unstable tie order of argsort, including ties at the endpoint.
np <- reticulate::import("numpy",convert = FALSE)
sample_rows <- function(n,k) array_from_file(np$random$default_rng(2218L)$choice(n,size = k,replace = FALSE))+1L
core <- tapply(counts$plus_core+counts$minus_core,counts$site_id,sum)
ties <- order(-core,names(core),method = "radix")
direct <- sites$site_id %in% c(sites$site_id[sample_rows(nrow(sites),50L)],names(core)[ties[1:20]])
chosen <- sites[direct, ]
stopifnot(identical(chosen$site_id,head(read.delim(file.path(ref,"summit_direct_check.tsv"))$site_id,nrow(chosen))))
readr::write_tsv(chosen,file.path(v,"18d_direct.tsv"),num_threads = 1)
panel <- read.delim(file.path(out,"tile_sites.tsv"))
for (sample in c("RNAseqLateCtrl1","RNAseqLateMut1")) {
  x <- readRDS(file.path("18_local_rna/tiles",paste0(sample,".rds")))
  top <- function(m) {
    totals <- np$array(as.list(rowSums(m)),dtype = "int64")
    tail(array_from_file(np$argsort(totals)),25L)+1L
  }
  idx <- sort(unique(c(sample_rows(nrow(panel),150L),top(x$n),top(x$j))))
  selected <- panel[idx, ]
  stopifnot(all(selected$id == read.delim(file.path(ref,paste0("tile_check_",sample,".tsv")))$id))
  readr::write_tsv(selected,file.path(v,paste0("18d_direct_",sample,".tsv")),num_threads = 1)
}
