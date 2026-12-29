# 67_snp_blocks/section_67g_segment.R
# Which 1 Mb windows support one or two non-B6 copies, and which donor profiles fit them?
# Unit    One library, chromosome and recorded megabase window.
# Inputs  67a strain order, 67b libraries, full 67d sites and 67f base counts.
# Outputs 67_snp_blocks/from_sites/{windows.tsv.gz,blocks.tsv,window_values.rds,block_values.rds}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67g_segment.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/ancestry_models.R")
out <- "67_snp_blocks/from_sites"
panel <- read.delim("67_snp_blocks/mgp_files.tsv")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
chromosomes <- paste0("chr",c(1:19,"X"))
paths <- file.path("67_snp_blocks/sites",paste0(chromosomes,".rds"))
files <- file.path("67_snp_blocks/counts",paste0(libraries$lib,".rds"))
if (!all(file.exists(c(paths,files)))) stop("The full panel requires 67d and 67f. See 67g2 for the retained-window calculation.")
dir.create(out,showWarnings=FALSE)
sites <- do.call(rbind,lapply(paths,readRDS))
data.table::setDTthreads(1L)
classical <- setdiff(panel$strain,c("C57BL_6NJ","C57BL_10J"))
bits <- setNames(bitwShiftL(1L,seq_len(nrow(panel))-1L),panel$strain)
other <- bits[!names(bits) %in% classical]
penalty <- 40
minimum <- 6L

# 1. Follow one sampled adult control. Collapse all sites with the
# same pattern of donor ALT calls within a 1 Mb window. Cap each
# site's contribution at ten reads, scaling both counts together.
example <- readRDS(files[1])
grouped <- window_patterns(sites,example,other)
print(head(grouped))
example_fit <- fit_ancestry(grouped,bits[classical],penalty,minimum)
print(head(subset(example_fit,ci==7 & mb>=43 & mb<=52),10))

# 2. Fit all strain hypotheses and update the background rate twice.
# A three-state path rewards persistence even across unobserved gaps.
# A later measurement mask in 67h prevents borrowing unmeasured calls.
scores <- list()
for (i in seq_len(nrow(libraries))) {
  observed <- readRDS(files[i])
  groups <- window_patterns(sites,observed,other,cap=10)
  fit <- fit_ancestry(groups,bits[classical],penalty,minimum)
  scores[[i]] <- data.frame(lib=libraries$lib[i],chrom=chromosomes[fit$ci+1L],
                            fit[setdiff(names(fit),"ci")],row.names=NULL)
  cat(libraries$lib[i],nrow(fit),"windows,",sum(fit$dose>0),"non-B6 states, error",fit$eps[1],"\n")
}
windows <- do.call(rbind,scores)
stopifnot(!anyDuplicated(windows[c("lib","chrom","mb")]))

# 3. The best donor can change within an unbroken dosage state.
# Combine donor evidence by read count, preserving both the number
# of observed windows and the whole span of the run.
blocks <- genomic_blocks(windows,libraries$lib)
print(table(blocks$state,bridges_gap=blocks$end_mb-blocks$start_mb>blocks$n_windows))
saveRDS(windows,file.path(out,"window_values.rds"))
saveRDS(blocks,file.path(out,"block_values.rds"))
write_precise(windows,file.path(out,"windows.tsv.gz"),digits=4)
write_precise(blocks,file.path(out,"blocks.tsv"),digits=4)
cat("Saved full and historical four-digit versions in",out,"\n")
