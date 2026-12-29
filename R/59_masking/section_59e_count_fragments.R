# 59_masking/section_59e_count_fragments.R
# Does exposing additional sequence change fragment counts at the original loci?
# Unit: a paired fragment in a retained public alignment.
# Inputs: 59d mapping roster, 59b summit labels, 45a tiles and 04a sequence lengths.
# Outputs: 59_masking/counts/*_lab.rds and *_full.rds, tables/{library_depth,
# midpoint_recounts,duplicate_endpoints}.tsv and landmark_sites.rds
# Working directory: research/R
# Rscript 59_masking/section_59e_count_fragments.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/fragment_positions.R")
source("shared/precision.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
dir.create(file.path(mask_root,"counts"),showWarnings=FALSE)
roster <- pair_roster()
tiles <- readRDS("45_acquisition/tables/windows.rds")[c("chrom","start")]
sites <- marker_loci()
auto <- paste0("chr",1:19)
genome <- read.delim("04_reference/tables/sequence.tsv")
sizes <- genome$length[match(auto,genome$chrom)]
stopifnot(!anyNA(sizes),!anyDuplicated(tiles),all(tiles$start%%500L==0L))
saveRDS(sites,file.path(mask_tables,"landmark_sites.rds"))
# For recovery, a subset of mapping products can be requested by
# accession suffix and index, e.g. 56_lab 56_full. No reads are fetched.
ids <- paired_tag(roster$number,roster$index)
selected <- strsplit(Sys.getenv("BAP1_MASK_RUNS",paste(ids,collapse=" "))," ")[[1]]
stopifnot(all(selected %in% ids),!anyDuplicated(selected))

# 1. A fragment contributes at left + floor((span-1)/2). Filter
# on minimum mate MAPQ 30 before collapsing equal endpoints.
# Count midpoint bins first, then the two distinct interval types.
measure_run <- function(k) {
  specimen <- roster[k, ]
  tag <- ids[k]
  cat(tag,specimen$label,specimen$path,"\n")
  if (file_sha(specimen$path)!=specimen$source) stop("Changed input ",tag)
  x <- read_parquet(specimen$path,c("ch","left","span","mapq"))
  stopifnot(!is.unsorted(x$ch),nrow(x)==specimen$autosomes,
            min(x$ch)==1L,max(x$ch)==19L,sum(x$mapq>=30L)==specimen$mapq30)
  cut <- c(0L,findInterval(1:19,x$ch))
  tile <- array(0L,c(nrow(tiles),3L,5L),dimnames=list(NULL,mask_bands,mask_rules))
  landmark <- array(0L,c(nrow(sites),6L,2L),dimnames=list(NULL,mask_assays,c("center","flank")))
  totals <- setNames(numeric(6L),mask_assays)
  checks <- endpoints <- list()
  for (j in 1:19) {
    chr <- auto[j]
    a <- which(tiles$chrom==chr)
    b <- which(sites$chrom==chr)
    region <- (cut[j]+1L):cut[j+1L]
    f <- x[region, ]
    if (j==1L && k==1L) print(head(transform(f[1:6, ],midpoint=left+(span-1L)%/%2L)))
    values <- count_reference(f,tiles$start[a],sites$center[b],sizes[j],check=j %in% c(1L,19L))
    tile[a, , ] <- values$frame
    landmark[b, , ] <- values$markers
    totals <- totals+values$depth
    if (!is.null(values$checks)) checks[[chr]] <- data.frame(sample=tag,chrom=chr,values$checks)
    endpoints[[chr]] <- data.frame(sample=tag,chrom=chr,retained=values$depth[["unique"]],
                                     first_last_different=values$duplicate_rows)
  }

  # 2. Read counts for every filter have their own denominator.
  # The three length categories partition retained unique pairs.
  stopifnot(totals["proper"]==specimen$autosomes,totals["q30"]==specimen$mapq30,
         totals["unique"]==sum(totals[c("short","nucleosomal","long")]),min(tile)>=0L)
  counts <- list(sample=tag,totals=totals,frame=tile,landmarks=landmark,
                 checks=bind_rows(checks),duplicates=bind_rows(endpoints))
  saveRDS(counts,assay_file(specimen$number,specimen$index))
  cat(tag,"unique fragments",totals["unique"],"\n")
  list(depth=data.frame(specimen,as.list(totals)),checks=counts$checks,duplicates=counts$duplicates)
}

# 3. A library used in several comparisons is counted once per
# mapping. An unpaired full-reference H3K27ac result stays outside.
parts <- parallel::mclapply(match(selected,ids),measure_run,mc.cores=workers,mc.preschedule=FALSE)
bad <- !vapply(parts,is.list,TRUE)
if (any(bad)) stop(selected[which(bad)[1]]," ",parts[which(bad)[1]])
if (setequal(selected,ids)) {
  depth <- bind_rows(lapply(parts,"[[","depth"))
  print(depth %>% group_by(assay,index) %>% summarise(across(all_of(mask_assays),sum),.groups="drop"))
  write_precise(depth,file.path(mask_tables,"library_depth.tsv"))
  write_precise(bind_rows(lapply(parts,"[[","checks")),file.path(mask_tables,"midpoint_recounts.tsv"))
  write_precise(bind_rows(lapply(parts,"[[","duplicates")),file.path(mask_tables,"duplicate_endpoints.tsv"))
}
cat(length(parts),"mapping products saved under",mask_root,"\n")
