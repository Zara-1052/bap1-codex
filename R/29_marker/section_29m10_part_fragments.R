# 29_marker/section_29m10_part_fragments.R
# Does a localized peak correspond to higher fragment density near starts?
# Unit    One adult paired fragment, assigned to a single disjoint segment
#         when its lower midpoint lies in a reported H3K27me1 region.
# Inputs  29m09 pieces, 29c09 and 29c12 libraries and counts, retained pairs.
# Outputs 29_marker/tables/marker_parts_*_counts.tsv.gz and *_checks.tsv.
#         The separate H2AK119ub extension goes in 29_marker/extension.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m10_part_fragments.R

library(data.table)
setDTthreads(1L)
source("29_coding/fragment_counts.R")
out <- "29_marker/tables"
coding <- "29_coding/tables"
registry <- fread(file.path(coding,"libraries.tsv"))
sizes <- fread("04_reference/tables/sequence.tsv")
length_mm10 <- setNames(sizes$length,sizes$chrom)
sites <- fread(file.path(out,"marker_parts_sites.tsv.gz"),na.strings="NA")
segments <- fread(file.path(out,"marker_parts.tsv.gz"))
assays <- strsplit(Sys.getenv("BAP1_MARKER_ASSAYS","ac,adult,me1,k4"),",",fixed=TRUE)[[1L]]
stopifnot(all(assays %in% c("ac","adult","me1","k4","ub")))
parts <- c("promoter","terminal","interior")

# 29m10.1  Keep zero-width parts in the denominator table ----
# All three possible parts receive an entry for every union. Each
# segment matches exactly one row by parent and annotation.
index <- data.table(id=rep(sites$id,each=3L),area=rep(parts,nrow(sites)))
address <- index[segments,on=c("id","area"),which=TRUE]
stopifnot(!anyNA(address),!anyDuplicated(index,by=c("id","area")))
combined <- function(v) {
  result <- integer(nrow(index))
  result[unique(address)] <- as.integer(rowsum(v,address,reorder=FALSE))
  result
}
index[,bp:=combined(segments$bp)]
print(index[id==sites[M25_gene=="Reck",id]])
stopifnot(all(colSums(matrix(index$bp,nrow=3L))==sites$gene_bp))

# 29m10.2  Count one library with and without endpoint duplicates ----
# In 29c11, eligible_templates tests both mates via their smaller
# MAPQ and marks the last pair at each identical left coordinate and
# span. The two middle bases of an even fragment can fall in different
# parts. Use left + floor((span - 1)/2) as in the full-region count.
part_counts <- function(lib) {
  if (fingerprint(lib$path)!=lib$sha256) stop("Changed fragment input for ",lib$key)
  pairs <- as.data.table(read_parquet(lib$path,c("ch","left","span","mapq")))
  stopifnot(nrow(pairs)==lib$expected,!is.unsorted(pairs$ch),all(pairs$ch %in% 1:19))
  cut <- findInterval(0:19,pairs$ch)
  counts <- matrix(0L,nrow(segments),2L,dimnames=list(NULL,block_modes))
  depths <- setNames(integer(2L),block_modes)
  tests <- 0L
  for (i in seq_along(autos)) {
    chr <- autos[i]
    x <- pairs[seq.int(cut[i]+1L,cut[i+1L])]
    coords <- eligible_templates(x)
    stopifnot(all(coords$mid>=0L & coords$mid<length_mm10[chr]))
    rows <- which(segments$chrom==chr)
    query <- segments[rows]
    for (method in block_modes) {
      keep <- coords$flags[[method]]
      pts <- sort(coords$mid[keep],method="radix")
      depths[method] <- depths[method]+length(pts)
      measured <- at_midpoints(pts,query)
      counts[rows,method] <- measured
      # First, central and last segment checked by direct inequalities.
      test <- c(1L,nrow(query)%/%2L+1L,nrow(query))
      tests <- tests+check_rows(x,keep,query,measured,test)
    }
  }
  list(totals=depths,checks=tests,by_part=apply(counts,2L,combined))
}

# 29m10.3  Require each locus to recover its earlier whole-region count ----
# K4 has one additional control. Count that library here. The matched
# promoter comparison will identify and omit it explicitly in 29m11.
for (tag in assays) {
  input <- if (tag=="ub") file.path(coding,"extension") else coding
  output <- if (tag=="ub") "29_marker/extension" else out
  dir.create(output,showWarnings=FALSE,recursive=TRUE)
  samples <- fread(file.path(input,paste0("coding_",tag,"_libraries.tsv")))
  entries <- registry[assay==tag]
  stopifnot(identical(entries$key,samples$key),identical(entries$sha256,samples$sha256),
            all(entries$source=="retained"))
  whole <- fread(file.path(input,paste0("coding_",tag,"_counts.tsv.gz")))[scope=="ref_raw"]
  results <- list(map30=copy(index),unique=copy(index))
  audit <- list()
  for (j in seq_len(nrow(samples))) {
    lib <- samples[j]
    observed <- part_counts(lib)
    for (method in block_modes) {
      stopifnot(observed$totals[method]==lib[[method]])
      y <- observed$by_part[,method]
      original <- whole[mode==method][match(sites$id,id)]
      total <- colSums(matrix(y,nrow=3L))
      if (!identical(original$id,sites$id) || !all(total==original[[lib$key]])) {
        print(head(data.table(id=sites$id,total,whole=original[[lib$key]])[total!=whole]))
        stop("Failed recovery for ",lib$key," ",method)
      }
      stopifnot(!any(y>0L & index$bp==0L))
      results[[method]][,(lib$key):=y]
    }
    audit[[j]] <- data.table(mark=tag,sha256=lib$sha256,rows=nrow(segments),
      region_checks=observed$checks,totals=nrow(sites),map30=observed$totals["map30"],
      unique=observed$totals["unique"])
    audit[[j]][,key:=lib$key]
    cat(tag,lib$key,observed$totals,"eligible fragments before and after deduplication\n")
    gc()
  }
  counts <- rbindlist(results,idcol="mode")
  write_precise(counts,file.path(output,paste0("marker_parts_",tag,"_counts.tsv.gz")))
  write_precise(rbindlist(audit),file.path(output,paste0("marker_parts_",tag,"_checks.tsv")))
  cat("Saved",tag,"counts for",nrow(samples),"libraries in",output,"\n")
}
