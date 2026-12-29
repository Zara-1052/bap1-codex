# 60_composition/section_60b_cytosine_contexts.R
# Which public cytosines are autosomal CG or CAC observations?
# Unit    A strand-specific ALLC row, retaining its original file order
# Inputs  60a manifest and available raw gzip tables on EC2
# Outputs 60_composition/parsed/<accession>.rds and <accession>_audit.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60b_cytosine_contexts.R

source("60_composition/atlas.R")
out <- "60_composition/parsed"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
manifest <- read.delim("60_composition/tables/reference_manifest.tsv")
manifest$path <- file.path(raw_allc,paste0(manifest$acc,".tsv.gz"))
available <- manifest[file.exists(manifest$path), ]
# Optional comma-separated accessions isolate a subset of independent files.
selected <- Sys.getenv("ATLAS_CELLS","")
if (nzchar(selected)) available <- available[available$acc %in% strsplit(selected,",",fixed = TRUE)[[1]], ]
cat(nrow(available),"raw files in this pass,",sum(!file.exists(manifest$path)),"absent from original scratch\n")

# 60b.1  Decode 32 MiB batches using the original seven-column schema
# Arrow handles gzip and typed columns. The batch boundaries also identify
# the original verification sample, which restarted every 103 rows per block.
pa <- reticulate::import("pyarrow",convert = FALSE)
csv <- reticulate::import("pyarrow.csv",convert = FALSE)
pa$set_cpu_count(1L)
pa$set_io_thread_count(1L)
types <- reticulate::dict(name = pa$string(),start = pa$int64(),strand = pa$string(),
                           word = pa$string(),m = pa$int32(),n = pa$int32(),unused = pa$string())
open_allc <- function(path) {
  fields <- as.list(c("name","start","strand","word","m","n","unused"))
  stream <- csv$open_csv(path,read_options = csv$ReadOptions(column_names = fields,block_size = 33554432L),
                        parse_options = csv$ParseOptions(delimiter = "\t"),
                        convert_options = csv$ConvertOptions(column_types = types))
  reticulate::as_iterator(stream)
}

# Repeated text values are decoded once per batch. Keep chromosome,
# strand and sequence context separate until the eligibility test.
dictionary <- function(column) {
  d <- column$dictionary_encode()
  labels <- unlist(reticulate::py_to_r(d$dictionary$to_pylist()),use.names = FALSE)
  list(labels = labels,index = array_from_file(d$indices$to_numpy())+1L)
}
parse_contexts <- function(batch,number) {
  chromosome <- dictionary(batch$column(0L))
  strand <- dictionary(batch$column(2L))
  word <- dictionary(batch$column(3L))
  if (!all(startsWith(chromosome$labels,"chr"))) stop("Expected UCSC names in block ",number)
  numeric_name <- grepl("^chr[0-9]+$",chromosome$labels)
  chr <- rep(NA_integer_,length(numeric_name))
  chr[numeric_name] <- as.integer(sub("^chr","",chromosome$labels[numeric_name]))
  autosomal <- chr %in% 1:19
  eligible <- autosomal[chromosome$index]
  cg <- startsWith(word$labels,"CG")
  cac <- word$labels == "CAC"
  keep <- which(eligible & (cg | cac)[word$index])
  ch <- chr[chromosome$index[keep]]
  direction <- strand$labels[strand$index[keep]]
  if (!all(direction %in% c("+","-"))) stop("Unexpected strand in block ",number)
  # Code 0 and 1 denote plus CG and CAC. Code 2 and 3 denote minus CG and CAC.
  ctx <- as.integer(cac[word$index[keep]])+2L*as.integer(direction == "-")
  pos <- as.integer(array_from_file(batch$column(1L)$to_numpy())[keep])-1L
  met <- array_from_file(batch$column(4L)$to_numpy())[keep]
  cov <- array_from_file(batch$column(5L)$to_numpy())[keep]
  sites <- data.frame(pos,ch,ctx,met,cov)
  bad <- which(pos < 0L | met < 0L | met > cov | cov < 1L | cov > 65535L)
  if (length(bad)) {print(sites[bad[1], ]);stop("Invalid counts in block ",number)}
  list(sites = sites,rows = length(eligible),autosomal = sum(eligible),retained = nrow(sites))
}

# 60b.2  Parse each local ALLC file, keeping both strands distinct
# Most downloaded ALLC tables had already been released. No artificial
# cytosines fill those gaps. The remaining cells use the earlier compact
# product in 60d. Supply ATLAS_ALLC to use additional original files.
parse_nucleus <- function(row) {
  reader <- open_allc(row$path)
  observed <- batches <- list()
  repeat {
    b <- reticulate::iter_next(reader,completed = NULL)
    if (is.null(b)) break
    j <- length(observed)+1L
    data <- parse_contexts(b,j)
    observed[[j]] <- data$sites
    batches[[j]] <- data.frame(block = j,rows = data$rows,autosomal = data$autosomal,retained = data$retained)
  }
  sizes <- do.call(rbind,batches)
  sites <- data.table::rbindlist(observed)
  data.table::setDF(sites)
  cg <- sites$ctx %in% c(0L,2L)
  stopifnot(any(cg),any(!cg),sum(sizes$retained) == nrow(sites))
  totals <- data.frame(acc = row$acc,cell = row$cell,category = row$category,half = row$half,
    source_bytes = file.size(row$path),source_sha = hash_file(row$path),
    rows = sum(sizes$rows),autosomal = sum(sizes$autosomal),
    cg = sum(cg),mcg = sum(sites$met[cg]),cov_cg = sum(sites$cov[cg]),
    cac = sum(!cg),mcac = sum(sites$met[!cg]),cov_cac = sum(sites$cov[!cg]))
  saveRDS(list(sites = sites,batches = sizes),file.path(out,paste0(row$acc,".rds")),compress = FALSE)
  write.table(totals,file.path(out,paste0(row$acc,"_audit.tsv")),sep = "\t",quote = FALSE,row.names = FALSE)
  cat(row$acc,row$category,totals$rows,"input rows,",totals$cg,"CG and",totals$cac,"CAC retained\n")
}
for (i in seq_len(nrow(available))) parse_nucleus(available[i, ])
cat("Saved",nrow(available),"parsed ALLC products in",out,"\n")
