# 60_composition/section_60e_pool_nuclei.R
# Which public reads support each laboratory dyad in each preparation half?
# Unit    Modified and total CG observations at one dyad per class and half
# Inputs  60a,d assignments and lab coordinates, 60b raw parses or retained per-cell Parquet
# Outputs 60_composition/counts/<class>_<half>.rds and per-cell count and provenance tables
# From research/R in mariner_env run   Rscript 60_composition/section_60e_pool_nuclei.R

suppressPackageStartupMessages(library(Rsamtools))
source("60_composition/atlas.R")
out <- "60_composition/counts"
tables <- "60_composition/tables"
dir.create(out,showWarnings = FALSE,recursive = TRUE)
data.table::setDTthreads(1L)
pa <- reticulate::import("pyarrow",convert = FALSE)
invisible(pa$set_cpu_count(1L))
invisible(pa$set_io_thread_count(1L))
assignment <- read.delim(file.path(tables,"reference_assignments.tsv"))
grid <- readRDS(file.path(tables,"atlas_grid.rds"))
n <- sum(!is.na(grid$slot))
main <- assignment[assignment$scenario == "main", ]
# Optional category and half selections isolate independent groups for
# inspection. The default processes all reference preparations.
which_types <- strsplit(Sys.getenv("ATLAS_TYPES",paste(cell_types,collapse = ",")),",",fixed = TRUE)[[1]]
halves <- as.integer(strsplit(Sys.getenv("ATLAS_HALVES","0,1"),",",fixed = TRUE)[[1]])
stopifnot(all(which_types %in% cell_types),all(halves %in% 0:1))
size <- read.delim(paste0(genome,".fai"),header = FALSE)
chr1 <- scanFa(FaFile(genome),param = GRanges("chr1",IRanges(1L,size[[2]][match("chr1",size[[1]])])))[[1]]

# 60e.1  Distinguish retained cells from the direct ALLC re-parses
# Validate the sequence on every 301st filtered chromosome-1 row. The
# original input manifests supply transfer bytes, counts before filtering
# and original SHA values when a source gzip is no longer present.
cell_provenance <- function(row,d) {
  archived <- jsonlite::read_json(file.path(retained_allc,paste0(row$acc,".json")))
  path <- file.path(retained_allc,paste0(row$acc,".parquet"))
  digest <- hash_file(path)
  stopifnot(archived$cell == row$cell,archived$acc == row$acc,digest == archived$product_sha)
  parsed <- file.exists(cell_path(row$acc))
  if (parsed) {
    before <- read.delim(file.path("60_composition/parsed",paste0(row$acc,"_audit.tsv")))
    stopifnot(before$source_sha == archived$source_sha)
  } else before <- archived
  valid <- d$ch %in% 1:19 & d$ctx %in% 0:3 & d$cov > 0L & d$met >= 0L & d$met <= d$cov
  if (!all(valid)) {print(d[which(!valid)[1], ]);stop("Invalid filtered record ",row$acc)}
  cg <- d$ctx %in% c(0L,2L)
  positions <- which(d$ch == 1L)
  test <- positions[seq.int(1L,length(positions),by = 301L)]
  match_rate <- mean(reference_match(d$pos[test],d$ctx[test],chr1))
  rate_cg <- sum(d$met[cg])/sum(d$cov[cg])
  rate_cac <- sum(d$met[!cg])/sum(d$cov[!cg])
  if (match_rate < .997 || abs(rate_cg-row$mCGFrac) >= .03) stop("Check coordinates or CG rate ",row$acc)
  data.frame(cell = row$cell,acc = row$acc,category = row$category,half = row$half,
    source_bytes = before$source_bytes,source_sha = before$source_sha,product_sha = digest,
    ref_concordance = match_rate,observed_cg = rate_cg,metadata_cg = row$mCGFrac,observed_cac = rate_cac,
    rows = before$rows,autosomal = before$autosomal,cg = sum(cg),mcg = sum(d$met[cg]),cov_cg = sum(d$cov[cg]),
    cac = sum(!cg),mcac = sum(d$met[!cg]),cov_cac = sum(d$cov[!cg]),
    source = if (parsed) "ALLC" else "retained_Parquet",checked_chr1 = length(test))
}

# 60e.2  Shift minus-strand CG cytosines one base left onto the plus C
# Match to the whole reference before checking lab support. Count both
# strands when present. CAC observations do not enter the CG totals.
dyad_reads <- function(d,acc) {
  use <- d$ctx %in% c(0L,2L)
  coordinate <- grid$step*d$ch[use]+d$pos[use]-as.integer(d$ctx[use] == 2L)
  row <- findInterval(coordinate,grid$reference)
  bad <- which(row == 0L | grid$reference[pmax(1L,row)] != coordinate)
  if (length(bad)) {print(d[which(use)[bad[1]], ]);stop("Unknown genome dyad ",acc)}
  slot <- grid$slot[row]
  matched <- which(!is.na(slot))
  source <- which(use)[matched]
  list(n_all = length(row),slot = slot[matched],met = d$met[source],cov = d$cov[source],
       reverse = d$ctx[source] == 2L)
}

# 60e.3  Update the two columns of one large dyad table in place
# Separate the strands to avoid overwriting a repeated dyad. If the
# input repeats a position even within a strand, explicitly sum that group.
accumulate <- function(total,reads) {
  for (strand in c(FALSE,TRUE)) {
    k <- which(reads$reverse == strand)
    index <- reads$slot[k]
    m <- reads$met[k]
    n <- reads$cov[k]
    if (anyDuplicated(index)) {
      summed <- rowsum(cbind(m,n),index,reorder = FALSE)
      index <- as.integer(rownames(summed))
      m <- summed[,1]
      n <- summed[,2]
    }
    data.table::set(total,i = index,j = "met",value = as.integer(total$met[index]+m))
    data.table::set(total,i = index,j = "cov",value = as.integer(total$cov[index]+n))
  }
  invisible(total)
}

# 60e.4  Pool by reference class and by source-sample half
# Each Granule nucleus adds the same reads to its dissection and group
# sensitivity. The 12-class total uses the primary label alone.
pool_cells <- function(category,half) {
  cells <- main[main$category == category & main$half == half, ]
  targets <- if (category == "Granule") c(category,granule_regions,granule_groups) else category
  totals <- setNames(lapply(targets,function(name) data.table::data.table(met = integer(n),cov = integer(n))),targets)
  qc <- statistics <- list()
  for (i in seq_len(nrow(cells))) {
    row <- cells[i, ]
    d <- read_cell(row$acc)
    qc[[i]] <- cell_provenance(row,d)
    r <- dyad_reads(d,row$acc)
    memberships <- assignment$category[assignment$acc == row$acc]
    stopifnot(all(memberships %in% targets),length(memberships) == if (category == "Granule") 3L else 1L)
    for (label in memberships) accumulate(totals[[label]],r)
    statistics[[i]] <- data.frame(acc = row$acc,category = memberships,half,n_all = r$n_all,
        n_common = length(r$slot),m = sum(r$met),n = sum(r$cov),both_strands = sum(diff(r$slot) == 0L))
    cat(row$acc,category,half,i,"of",nrow(cells),length(r$slot),"supported observations\n")
  }
  statistics <- do.call(rbind,statistics)
  for (label in targets) {
    x <- totals[[label]]
    summary <- statistics[statistics$category == label, ]
    stopifnot(sum(x$met) == sum(summary$m),sum(x$cov) == sum(summary$n),max(x$cov) < 65536L,all(x$cov >= x$met))
    path <- file.path(out,paste0(label,"_",half))
    counts <- as.matrix(x)
    saveRDS(counts,paste0(path,".rds"))
    readr::write_tsv(summary,paste0(path,".tsv"),num_threads = 1)
  }
  readr::write_tsv(do.call(rbind,qc),file.path(out,paste0(category,"_",half,"_sources.tsv")),num_threads = 1)
  cat(category,half,"saved",length(targets),"dyad count matrices to",out,"\n")
}
for (category in which_types) for (half in halves) pool_cells(category,half)
