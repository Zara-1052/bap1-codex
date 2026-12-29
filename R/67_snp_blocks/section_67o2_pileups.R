# 67_snp_blocks/section_67o2_pileups.R
# Which raw bases enter the independent count before the chosen-allele and depth filters?
# Unit    One 1-based SNP and library with positive A+C+G+T depth after samtools mpileup.
# Inputs  67o BEDs and ordered panel labels, 67b BAMs, 67e2 counting helper.
# Outputs 67_snp_blocks/pileup/{candidates,full}/counts/<panel>/*.rds and alignment_counts.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67o2_pileups.R

source("shared/precision.R")
source("67_snp_blocks/pileup.R")
source("67_snp_blocks/pileup_sites.R")
screen <- Sys.getenv("SNP_PILEUP_PANEL","candidates")
stopifnot(screen %in% c("candidates","full"))
input <- file.path("67_snp_blocks","pileup",screen)
out <- file.path(input,"counts")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
dir.create(out,showWarnings=FALSE)
if (screen=="full") {
  panels <- c("regional_first","regional_positions","k6_autosomal","shared11","private1")
} else {
  # All full-depth libraries can test the same flags against the
  # possible chr8 sites. A paired subset also measures the effect of
  # dropping lab-N bases, reusing exactly the same alignments.
  libraries <- subset(libraries,depth=="full")
  panels <- "all_candidates"
}
for (panel in panels) dir.create(file.path(out,panel),showWarnings=FALSE)

# 1. For the regional tests samtools receives each chromosome
# interval separately. The other panels scan a single genome-wide BED.
# BAQ is off. Overlap and proper-pair handling retain samtools defaults.
# Previously unflagged PCR copies can now count multiple times.
regions <- list(regional_first=c("chr8:28000001-75000000","chr14:28000001-35000000"),
                regional_positions=c("chr8:28000001-75000000","chr14:28000001-35000000"),
                all_candidates="chr8:44000001-69000000")
print(pile_arguments)
print(regions)

# 2. The genome-wide k6 ATAC and later all-library steps use
# identical positions and flags. Count each library from scratch once.
# The private and shared11 genome scans concerned the subsamples only.
measure <- function(i) {
  row <- libraries[i,]
  file <- coordinate_path(row,tempdir())
  use <- panels
  if (row$sorted) use <- setdiff(use,c("shared11","private1"))
  summary <- list()
  for (panel in use) {
    path <- file.path(input,paste0(panel,".bed"))
    positions <- readRDS(file.path(input,paste0(panel,".rds")))
    intervals <- regions[[panel]]
    reads <- if (length(intervals)) lapply(intervals,function(r) pile_bases(file,path,r)) else
      list(pile_bases(file,path))
    parsed <- sum(vapply(reads,"[[",numeric(1),"parsed"))
    raw <- do.call(rbind,lapply(reads,"[[","counts"))
    calls <- assign_alleles(raw,positions,row$lib)
    calls[c("A","C","G","T")] <- raw[c("A","C","G","T")]
    saveRDS(calls,file.path(out,panel,paste0(row$lib,".rds")))
    summary[[panel]] <- data.frame(lib=row$lib,panel,parsed,positions=nrow(calls),
      ref=sum(calls$nref),alt=sum(calls$nalt),other=sum(calls$noth),usable=sum(calls$n>0L))
    cat(row$lib,panel,parsed,"parsed positions and",sum(calls$n),"REF or ALT observations\n")
  }
  do.call(rbind,summary)
}

# 3. Sort each subsample once in temporary storage, then keep only
# the scientific counts and receipts in the project. Select workers
# with both the samtools sort memory and R matrices in mind.
tables <- parallel::mclapply(seq_len(nrow(libraries)),measure,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(tables,is.data.frame,TRUE))
if (length(bad)) stop(libraries$lib[bad[1]]," ",tables[[bad[1]]])
receipts <- do.call(rbind,tables)
print(table(receipts$panel))
write_precise(receipts,file.path(out,"alignment_counts.tsv"))
cat("Saved per-library site observations in",out,"\n")
