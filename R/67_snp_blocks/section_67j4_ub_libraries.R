# 67_snp_blocks/section_67j4_ub_libraries.R
# Do H2AK119ub peak gains track genotype or the linked haplotype in the chromatin libraries?
# Unit    A unique MAPQ 30 fragment midpoint in each region and library.
# Inputs  07b peak boundaries, 67b public samples, paired fragment Parquets and 67p2 independent k6 calls.
# Outputs 67_snp_blocks/tables/{ub_core_peaks,ub_peak_boundary_effects,ub_core_multiplicity}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67j4_ub_libraries.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("shared/precision.R")
source("67_snp_blocks/fragment_queries.R")
out <- "67_snp_blocks/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
source <- Sys.getenv("SNP_K6_SOURCE","67_snp_blocks/regional/k6/window_calls.tsv.gz")
calls <- read.delim(source)
libraries <- subset(read.delim(file.path(out,"libraries.tsv")),assay=="H2AK119ub")
peaks <- peak_catalog()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. Use the original full-peak spans and the independently verified
# one-base correction. The flank is distinct from the core. Reference
# regions omit the wider chr8 30–72 Mb interval.
sets <- function(start) {
  mid <- (start+peaks$end)/2/1e6
  chr8 <- peaks$chrom=="chr8"
  outside <- !chr8 | mid<30 | mid>=72
  gain <- peaks$class=="up"
  cbind(up_core49_69=gain & chr8 & mid>=49 & mid<69,
        up_flank32_44=gain & chr8 & mid>=32 & mid<44,
        up_ref_outside=gain & outside,inv_ref_outside=peaks$class=="invariant" & outside)
}
before <- sets(peaks$start)
after <- sets(peaks$zero_based_start)
print(colSums(before))
print(colSums(before!=after))
write_precise(data.frame(peaks[c("row_id","chrom","start","zero_based_start","end","class")],
                         before,changed=rowSums(before!=after)>0L),
              file.path(out,"ub_peak_sets.tsv.gz"))

# 2. The unique count denominator is library-wide over autosomes.
# The numerator adds peak-level counts. Keep the number of unfiltered
# and repeated high-quality fragments on each chromosome.
one_library <- function(row) {
  path <- file.path(work,"retained/fragments",paste0(row$run_accession,".parquet"))
  old <- fresh <- integer(nrow(peaks))
  totals <- list()
  for (chr in 1:19) {
    records <- fragment_chromosome(path,chr)
    usable <- records[mapq>=30L]
    distinct <- unique(usable,by=c("left","span"))
    mid <- sort(distinct$left+distinct$span%/%2L,method="radix")
    i <- which(peaks$chrom==paste0("chr",chr))
    old[i] <- midpoint_counts(mid,peaks$start[i],peaks$end[i])
    fresh[i] <- midpoint_counts(mid,peaks$zero_based_start[i],peaks$end[i])
    totals[[chr]] <- data.frame(lib=row$lib,chrom=paste0("chr",chr),input=nrow(records),
           pass=nrow(usable),distinct=nrow(distinct),added=sum(fresh[i]-old[i]))
  }
  diagnostic <- do.call(rbind,totals)
  total <- sum(diagnostic$distinct)
  assignment <- calls[calls$lib==row$lib & calls$chrom=="chr8",]
  alleles <- function(from,to) {
    d <- assignment[assignment$mb>=from & assignment$mb<=to,]
    paste0(d$mb,":",substr(d$call,1L,1L),collapse=",")
  }
  rates <- function(counts,mask) {
    x <- colSums(mask*counts)/total*1e6
    output <- data.frame(lib=row$lib,genotype=row$genotype,srr=row$run_accession,unique_q30_autosomal=total)
    for (name in names(x)) output[[paste0(name,"_fpm")]] <- x[name]
    output$core_calls_56_68 <- alleles(56,68)
    output$flank_calls_33_41 <- alleles(33,41)
    for (name in names(x)[1:3]) output[[paste0(name,"_over_inv")]] <- x[name]/x["inv_ref_outside"]
    output
  }
  cat(row$lib,total,"distinct high-quality templates,",sum(fresh-old),"added memberships\n")
  list(earlier=rates(old,before),corrected=rates(fresh,after),diagnostic=diagnostic,
       details=data.frame(lib=row$lib,row_id=peaks$row_id,initial=old,corrected=fresh))
}
measured <- parallel::mclapply(seq_len(nrow(libraries)),function(i) one_library(libraries[i,]),
                             mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(measured,is.list,TRUE))
if (length(bad)) stop(libraries$lib[bad[1]]," ",measured[[bad[1]]])
join <- function(field) do.call(rbind,lapply(measured,"[[",field))
old <- join("earlier")
corrected <- join("corrected")
write_precise(old,file.path(out,"ub_core_peaks.tsv"))
write_precise(corrected,file.path(out,"ub_core_peaks_corrected.tsv"))
write_precise(join("diagnostic"),file.path(out,"ub_core_multiplicity.tsv"))
write_precise(join("details"),file.path(out,"ub_peak_memberships.tsv.gz"))

# 3. Compare means per genotype before and after the coordinate repair.
# The one Cre-positive control and the other controls are shown separately.
metrics <- grep("(_fpm|_over_inv)$",names(old),value=TRUE)
groups <- ifelse(old$lib=="H2AK119ubLateCtrl3","carrier control",old$genotype)
effects <- do.call(rbind,lapply(metrics,function(key) {
  estimates <- function(x) c(tapply(x,groups,mean),
    mutant_minus_all_controls=mean(x[old$genotype=="mut"])-mean(x[old$genotype=="ctrl"]))
  observed <- estimates(old[[key]])
  repeated <- estimates(corrected[[key]])
  data.frame(metric=key,group=names(observed),original=observed,corrected=repeated,
             difference=repeated-observed,row.names=NULL)
}))
print(subset(effects,metric=="up_core49_69_over_inv"))
write_precise(effects,file.path(out,"ub_peak_boundary_effects.tsv"))
cat("Saved both fragment assignments and all library values in",out,"\n")
