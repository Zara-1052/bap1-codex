# 18_local_rna/section_18a_fixed_windows.R
# Which 500 bp DNA windows can be inspected in the adult RNA alignments?
# Unit    The union of DNA discovery windows, before any local RNA measurement
# Inputs  Chapter 45 acquisition windows, or its documented retained release
# Outputs 18_local_rna/tables/tile_sites.tsv and windows.rds
# From research/R in mariner_env run   Rscript 18_local_rna/section_18a_fixed_windows.R

source("shared/formats.R")
out <- "18_local_rna/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
# The earlier supplied-input pass is in verification/rna/iterations.
# Use the reconstructed 45 measurements for the connected calculation.
window_source <- "45_acquisition/tables/windows.rds"
chromosomes <- read.delim("/data2/codex/work/reference_data/mm10.fa.fai", header = FALSE)
lengths <- setNames(chromosomes[[2]],chromosomes[[1]])
windows <- as.data.frame(readRDS(window_source))

# 18a.1  Keep the source row order as a zero-based alignment key
# The fragment count uses the central 500 bp. Profiles use 16 surrounding
# 250 bp bins. Require every 4 kb neighborhood to fit on the chromosome.
bad <- which(!windows$chrom %in% paste0("chr",1:19) | windows$start %% 500 != 0 |
             windows$center != windows$start + 250 | windows$end != windows$start + 500 |
             windows$start < 2000 | windows$center + 2000 > lengths[windows$chrom])
if (length(bad)) {print(windows[bad[1], ]);stop("Invalid window geometry")}
stopifnot(!anyDuplicated(windows[c("chrom","start")]))
sites <- data.frame(id = seq_len(nrow(windows)) - 1L,chrom = windows$chrom,start = windows$start)
print(table(sites$chrom))
write.table(sites,file.path(out,"tile_sites.tsv"),row.names = FALSE,quote = FALSE,sep = "\t")
saveRDS(windows,file.path(out,"windows.rds"))
cat("Input",window_source,"\nSaved",nrow(sites),"windows and their original row keys to",out,"\n")
