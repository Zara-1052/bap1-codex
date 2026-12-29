# 67_snp_blocks/section_67f_panel_counts.R
# Which ALT, REF and other bases support the strain hypotheses genome-wide?
# Unit    One tested base in one alignment within one library, then a panel site.
# Inputs  67d ordered site tables, 67b BAMs and the 67e decoder.
# Outputs 67_snp_blocks/counts/{library}.rds, tables/full_filters.tsv and count_diagnostics.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67f_panel_counts.R

source("shared/precision.R")
source("67_snp_blocks/read_sites.R")
out <- "67_snp_blocks/tables"
sites <- "67_snp_blocks/sites"
destination <- "67_snp_blocks/counts"
chromosomes <- paste0("chr",c(1:19,"X"))
files <- file.path(sites,paste0(chromosomes,".rds"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
if (!all(file.exists(files))) stop("Missing chromosome panel from 67d. Use 67e only for the surviving coordinates.")
dir.create(destination,showWarnings=FALSE)

# 1. This order matches the historical site vector, including sites
# flagged as suspect or masked. Only later analyses remove those sites.
panel <- do.call(rbind,lapply(files,readRDS))
grid <- panel$ci*2^28+panel$pos0
stopifnot(all(diff(grid)>0),all(panel$ref!=panel$alt))
alphabet <- c("A","C","G","T")
ref <- match(panel$ref,alphabet)
alt <- match(panel$alt,alphabet)
stopifnot(!anyNA(ref),!anyNA(alt))
print(head(panel))
load_bam_decoder()

# 2. The survey used read 1 and read 2 at different bases. The mate
# overlap approximation, input-order duplicate handling, CIGAR decoding
# and quality calculation are shown in read_sites.R beside 67e.
measure_library <- function(row) {
  result <- count_library_bases(row,grid,chromosomes)
  i <- result$index
  fields <- result$bases
  first <- fields[cbind(seq_along(i),ref[i])]
  second <- fields[cbind(seq_along(i),alt[i])]
  other <- rowSums(fields)-first-second
  stopifnot(all(other>=0L),sum(first+second+other)==result$stats["bases_tested"])
  counts <- data.frame(index=i,ref=first,alt=second,oth=as.integer(other))
  saveRDS(counts,file.path(destination,paste0(row$lib,".rds")))
  keep <- !panel$labN[i] & !panel$refsus[i]
  data.frame(lib=row$lib,t(result$stats),measured=length(i),usable=sum(keep),
             ref=sum(first[keep]),alt=sum(second[keep]),oth=sum(other[keep]))
}

# 3. Process larger libraries first as in the source, then restore the
# biological order. A missing library must not silently drop an animal.
schedule <- order(libraries$bam_bytes,decreasing=TRUE)
results <- parallel::mclapply(schedule,function(i) measure_library(libraries[i,]),
                              mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) stop(libraries$lib[schedule[bad[1]]]," ",results[[bad[1]]])
qc <- do.call(rbind,results[match(seq_len(nrow(libraries)),schedule)])
qc$other_rate <- with(qc,oth/(ref+alt+oth))
print(head(qc))
write_precise(qc,file.path(out,"full_filters.tsv"))
write_precise(qc[c("lib","measured","usable","ref","alt","oth","other_rate")],
              file.path(out,"count_diagnostics.tsv"))
cat(nrow(qc),"libraries saved to",destination,"\n")
