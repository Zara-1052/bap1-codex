# 56_mixtures/section_56mx07_which_windows.R
# How much coverage remains after requiring the same chromatin groups across measurements?
# Unit: a window in one arm under a specific profile, restriction and screen.
# Inputs: 56mx05 windows, 56mx06 class profiles and coverage.
# Outputs: 56_mixtures/tables/mature_{sizes,skipped,chrom}.tsv.gz and amount_sets.rds.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx07_which_windows.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/group_amounts.R")
tiles <- tile_input()
windows <- tiles$windows
grids <- read.delim(file.path(mixture_folder,"window_support.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Start with the seven classes at exactly the same positions.
# Windows shared between the two chromatin responses are omitted.
# Record actual retained windows, observed dyads and weight per arm.
first <- read_mature_grid("all","shared7")
choices <- measurement_choices("all","shared7")
primary <- filter(choices,profile=="shared7",unit=="windows",restriction=="all",design=="separate")
example <- select_amounts(windows,first,primary)
print(example$sizes)
key <- "11 H3K4me3_RING1B"
print(head(example$positions[[key]]))
print(head(example$sums[[key]][,c("weight","evo9","evo13","Granule","Purkinje")]))

# 2. Repeat with overlap allowed, different CpG support and alternative
# chromatin criteria. If an arm falls below fifty windows on any screen,
# record every membership but do not estimate the pooled contrast.
measure_grid <- function(i) {
  half <- grids$half[i]
  profile <- grids$profile[i]
  grid <- read_mature_grid(half,profile)
  specs <- measurement_choices(half,profile)
  cat(half,profile,nrow(specs),"designs\n")
  lapply(seq_len(nrow(specs)),function(j) select_amounts(windows,grid,specs[j,]))
}
parts <- parallel::mclapply(seq_len(nrow(grids)),measure_grid,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
sets <- do.call(c,parts)
sizes <- bind_rows(lapply(sets,"[[","sizes"))
skipped <- bind_rows(lapply(sets,"[[","excluded"))
chrom <- bind_rows(lapply(sets,"[[","table"))
stopifnot(!anyDuplicated(sizes[c(mature_design,"split","arm")]),
          !anyDuplicated(chrom[c(mature_design,"split","arm","chrom")]))
print(skipped)
write_precise(sizes,file.path(mixture_folder,"mature_sizes.tsv.gz"))
write_precise(skipped,file.path(mixture_folder,"mature_skipped.tsv.gz"))
write_precise(chrom,file.path(mixture_folder,"mature_chrom.tsv.gz"))
saveRDS(sets,file.path(mixture_folder,"amount_sets.rds"))
cat(nrow(sizes),"arm selections,",nrow(chrom),"chromosome summaries in",mixture_folder,"\n")
