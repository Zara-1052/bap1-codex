# 68_pairs/section_68nd05_calling_backgrounds.R
# Can a strand difference be seen even in DNA with little modification?
# Unit: a dyad, grouped by oriented 8-mer and an independent lab DNA background.
# Inputs: 68ns01 laboratory data and public strand measurements.
# Outputs: backgrounds/chr*.rds, tables/quality_support.tsv and quality_cells.rds.
# Working directory: research/R
# Rscript 68_pairs/section_68nd05_calling_backgrounds.R

source("68_pairs/call_background.R")
folder <- "68_pairs/backgrounds"
dir.create(folder,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
pools <- dna_pools()
stopifnot(all(pools$stage[9:12]=="adult"),all(pools$condition[9:12]=="control"))
print(pools[9:12,])

# 1. Use the laboratory controls only to define groups. The reported
# strand qualities and rates come from the external mice. These
# comparisons weight CpGs equally, even inside CpG-rich windows.
collect_counts <- function(chr) {
  y <- background_counts(chr)
  saveRDS(y,file.path(folder,paste0(chr,".rds")))
  data.frame(chrom=chr,highH=sum(y$cells[,,"highH","n"]),lowH=sum(y$cells[,,"lowH","n"]),
     lowT=sum(y$lowT[,"n"]),dyads=sum(y$all_sites[,"n"]))
}
rows <- parallel::mclapply(autosomes,collect_counts,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(rows,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",rows[[bad[1]]])
coverage <- dplyr::bind_rows(rows)
print(colSums(coverage[-1]))
write_precise(coverage,file.path(pair_tables,"quality_support.tsv"))

# 2. Pool chromosome counts before estimating common support. A
# word absent from one background cannot contribute to a matched mean.
sums <- NULL
for (chr in autosomes) {
  values <- readRDS(file.path(folder,paste0(chr,".rds")))
  sums <- if (is.null(sums)) values else Map("+",sums,values)
}
sums$words <- read_preferences()$words
word <- match("TCTCGTGT",sums$words)
print(sums$cells[word,,,"n"])
saveRDS(sums,file.path(pair_tables,"quality_cells.rds"))
cat("Saved chromosome and pooled counts in",folder,"and",pair_tables,"\n")
