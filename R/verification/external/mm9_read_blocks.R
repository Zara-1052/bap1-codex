# Rscript verification/external/mm9_read_blocks.R
# Audit of the initial FASTA reader. substring defaults to a final
# position of 1,000,000 so the previous base was lost for long blocks.
# Compare affected positions in both regenerated measurement branches.
source("shared/formats.R")
source("shared/older_dyads.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- "verification/external/iterations/mm9_block"
old <- Sys.getenv("BAP1_FIRST_MAPS",folder)
rows <- list()
for (chr in c("chr3","chr11")) {
  previous <- readRDS(file.path(old,paste0(chr,".rds")))
  updated <- read_dyad_map(chr)
  missing <- setdiff(updated$mm9,previous$mm9)
  stopifnot(length(missing)==1L,!length(setdiff(previous$mm9,updated$mm9)),
            identical(previous$reciprocal,updated$reciprocal),identical(previous$mm10,updated$mm10))
  i <- updated$index[match(missing,updated$mm9)]
  # Reproduce the impact from the changed reference lookup. At a new
  # reference CG, no neighboring C can contribute within the same dyad.
  remap <- function(x) x$mm10[x$index]
  stopifnot(identical(remap(previous),remap(updated)[updated$mm9!=missing]))
  gu <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  tab <- read.delim("45_acquisition/tables/TAB_files.tsv")
  for (name in colnames(gu$milli)) {
    value <- gu$milli[i,name]
    rows[[length(rows)+1L]] <- data.frame(chr,mm9=missing,mm10=updated$mm10[i],name,
        measurement="Gu_thousandths",before=NA_real_,after=value)
  }
  for (gsm in tab$gsm) {
    counts <- readRDS(file.path("45_acquisition/tab",gsm,paste0(chr,".rds")))
    rows[[length(rows)+1L]] <- data.frame(chr,mm9=missing,mm10=updated$mm10[i],name=gsm,
          measurement=c("He_modified","He_depth"),before=0,after=as.numeric(counts[i, ]))
  }
}
differences <- do.call(rbind,rows)
first <- read.delim(file.path(folder,"before.tsv"),na.strings="NA")
stopifnot(all(first$chr==differences$chr),all(first$mm10==differences$mm10),all(first$name==differences$name),
          all(first$measurement==differences$measurement),identical(as.numeric(first$before),as.numeric(differences$before)))
print(differences)
write_precise(differences,"verification/external/mm9_boundary_effect.tsv")
