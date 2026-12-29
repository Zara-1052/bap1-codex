# 67_snp_blocks/section_67e_retained_positions.R
# Do raw BAMs reproduce the read filters and bases at the retained B6N positions near Bap1?
# Unit    One alignment followed by one base at one of the supplied chr14 coordinates.
# Inputs  67b BAMs, retained site coordinates from stats.py and full UCSC mm10.
# Outputs 67_snp_blocks/tables/{retained_positions,retained_bases,alignment_filters}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67e_retained_positions.R

source("shared/precision.R")
source("67_snp_blocks/read_sites.R")
out <- Sys.getenv("SNP_POSITION_OUTPUT","67_snp_blocks/tables")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
focus <- Sys.getenv("SNP_LIBRARIES")
if (nzchar(focus)) {
  libraries <- libraries[libraries$lib %in% strsplit(focus,",",fixed=TRUE)[[1L]],]
  stopifnot(nrow(libraries)>0L,out!="67_snp_blocks/tables")
}
release <- "../reviews/opus_audit/snp_blocks/results/b6n_sites_near_bap1.tsv"
full <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10_full/mm10.fa")
chromosomes <- paste0("chr",c(1:19,"X"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. Use only the surviving one-based positions. Site selection itself
# is conditional on the old panel. In particular an eighth position
# without any reads cannot be located from this file alone.
positions <- sort(unique(data.table::fread(release,select="pos",nThread=1L)$pos))
range <- GenomicRanges::GRanges("chr14",IRanges::IRanges(positions,width=1L))
ref <- as.character(Rsamtools::scanFa(full,range))
panel <- data.frame(chrom="chr14",pos1=positions,ref_base=ref,row.names=NULL)
grid <- (match(panel$chrom,chromosomes)-1)*2^28+panel$pos1-1L
stopifnot(all(diff(grid)>0),all(panel$ref_base %in% c("A","C","G","T")))
print(panel)
write_precise(panel,file.path(out,"retained_positions.tsv"))

# 2. Count A, C, G and T without supplying the earlier allele calls.
# Every alignment contributes to eligibility diagnostics, even when
# its chromosome is outside the retained interval. Record the earliest
# and latest data separately from the full panel in section 67f.
load_bam_decoder()
folder <- file.path(out,"retained_libraries")
dir.create(folder,showWarnings=FALSE)
per_library <- function(row) {
  counted <- count_library_bases(row,grid,chromosomes)
  bases <- matrix(0L,nrow=nrow(panel),ncol=5L,dimnames=list(NULL,colnames(counted$bases)))
  bases[counted$index,] <- counted$bases
  ref <- bases[cbind(seq_len(nrow(panel)),match(panel$ref_base,colnames(bases)))]
  site <- data.frame(lib=row$lib,genotype=row$genotype,panel,bases,ref=ref,
                     non_reference=rowSums(bases[,1:4])-ref)
  measurement <- list(bases=site,stats=data.frame(lib=row$lib,t(counted$stats)))
  saveRDS(measurement,file.path(folder,paste0(row$lib,".rds")))
  measurement
}
# Inspect any one alignment via open_alignment() and next_records()
# before following its retained rows into base_matches().
order <- order(libraries$bam_bytes,decreasing=TRUE)
results <- parallel::mclapply(order,function(i) per_library(libraries[i,]),mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(libraries$lib[order[bad[1]]]," ",results[[bad[1]]])
results <- results[match(seq_len(nrow(libraries)),order)]
all_bases <- do.call(rbind,lapply(results,"[[","bases"))
audit <- do.call(rbind,lapply(results,"[[","stats"))
print(aggregate(cbind(ref,non_reference,other)~genotype+pos1,all_bases,sum))
write_precise(all_bases,file.path(out,"retained_bases.tsv"))
write_precise(audit,file.path(out,"alignment_filters.tsv"))
cat(sum(audit$records),"records measured in",nrow(audit),"libraries. Saved to",out,"\n")
