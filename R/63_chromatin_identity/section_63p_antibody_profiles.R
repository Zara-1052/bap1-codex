# 63_chromatin_identity/section_63p_antibody_profiles.R
# Do the early H2A.Zac and H2A.Zub profiles support their antibody names?
# Unit    One BAM's fragment midpoints in 5 kb chr19 or 10 kb chr11 bins.
# Inputs  63a BAM paths, first-generation copies and GENCODE vM25 annotation on mm10.
# Outputs 63_chromatin_identity/profiles/ with TSS windows, bin counts and both classifications.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63p_antibody_profiles.R

suppressPackageStartupMessages(library(Rsamtools))
source("shared/precision.R")
source("63_chromatin_identity/bap1_fragments.R")
source("63_chromatin_identity/promoter_profiles.R")
out <- "63_chromatin_identity/profiles"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim("63_chromatin_identity/tables/libraries.tsv")
bams <- subset(libraries,source=="bam" & startsWith(mark,"H2AZ"))
root <- file.path(Sys.getenv("LAB_ROOT","/data/rs_256"),"workdir/aligned.aug10")
gtf <- Sys.getenv("BAP1_GTF25","/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
suspect <- c("H2AZac_early_mut3","H2AZub_early_mut2")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
early <- subset(bams,stage=="P12_early")
first <- sort(Sys.glob(file.path(root,"H2AZ_*_early_sorted/sorted_H2AZ*_early_aligned_reads.bam")),
              method="radix")

# 1. A promoter share at Bap1 raised a hypothesis about two antibodies.
# Assess it on two other chromosomes. The first check uses gene starts
# and the independent one uses transcript starts.
tss <- identity_starts(gtf)
promoters <- list(chr19=promoter_windows(tss$chr19,"chr19"),chr11=promoter_windows(tss$chr11,"chr11"))
print(lengths(tss))
cat("Fraction of chr19 territory near gene starts",sum(width(promoters$chr19))/61431566,"\n")
saveRDS(list(starts=tss,promoters=promoters),file.path(out,"promoters.rds"))
print(head(promoters$chr19))

# 2. Count physical midpoints before normalizing. Preserve both BAM
# generations separately. Only the primary copies enter the centroids.
jobs <- rbind(data.frame(bams[c("library","path")],chrom="chr19",source="primary"),
              data.frame(early[c("library","path")],chrom="chr11",source="primary"),
              data.frame(library=basename(first),path=first,chrom="chr19",source="first_copy"))
profiles <- parallel::mclapply(seq_len(nrow(jobs)),function(i) {
  job <- jobs[i,]
  lane <- job$chrom=="chr19" && job$library %in% early$library
  chrom_profile(job$path,job$library,job$chrom,promoters[[job$chrom]],check_lane=lane)
},mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(profiles,is.list,TRUE))
if (length(failed)) stop(jobs$library[failed[1]]," ",profiles[[failed[1]]])
counts <- do.call(rbind,lapply(profiles,"[[","stats"))
counts$path <- jobs$path
counts$source <- jobs$source
lanes <- do.call(rbind,lapply(profiles,"[[","lane"))
write_precise(counts,file.path(out,"promoter_counts.tsv"))
write_precise(lanes,file.path(out,"early_lanes.tsv"))
for (chr in c("chr19","chr11")) {
  use <- jobs$chrom==chr & jobs$source=="primary"
  bins <- do.call(cbind,lapply(profiles[use],"[[","counts"))
  colnames(bins) <- jobs$library[use]
  stopifnot(all(colSums(bins)==counts$n[use]))
  saveRDS(bins,file.path(out,paste0(chr,"_bins.rds")))
}

# 3. For chr19 compare the ranks of per-library fractional coverage,
# withholding both suspects from the references. Leave the target out
# of its own centroid even for otherwise unremarkable preparations.
marks <- setNames(early$mark,early$library)
bins19 <- readRDS(file.path(out,"chr19_bins.rds"))[,early$library]
fraction <- sweep(bins19,2,colSums(bins19),"/")
rank_match <- class_centers(fraction,marks,"spearman",suspect)
write_precise(rank_match,file.path(out,"identity_corr.tsv"))
print(subset(rank_match,best!=label_mark))

# 4. Test the same hypothesis on a longer chromosome with a different
# metric. Here the mean includes all other libraries with that label.
bins11 <- readRDS(file.path(out,"chr11_bins.rds"))
log_cpm <- log2(sweep(bins11,2,colSums(bins11),"/")*1e6+1)
linear_match <- class_centers(log_cpm,marks,"pearson")
linear_match$n_chr11 <- colSums(bins11)
linear_match$tss_frac_1kb <- counts$fraction[counts$chrom=="chr11"]
write_precise(linear_match,file.path(out,"transcript_profiles.tsv"))
print(subset(linear_match,best!=label_mark))
cat("Saved",nrow(counts),"chromosome measurements and both profile comparisons in",out,"\n")
