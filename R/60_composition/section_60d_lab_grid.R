# 60_composition/section_60d_lab_grid.R
# Which mm10 dyads can receive a public observation in every laboratory comparison?
# Unit    Plus-strand cytosine position at one autosomal CpG
# Inputs  01b reference sites and thousandths grids for 16 laboratory pools, 60a sampled nuclei
# Outputs 60_composition/tables/atlas_grid.rds, atlas_grid.tsv and reference_assignments.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60d_lab_grid.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/atlas.R")
source("shared/measurements.R")
out <- "60_composition/tables"
manifest <- read.delim(file.path(out,"reference_manifest.tsv"))
step <- 2^28
chromosomes <- read.delim(paste0(genome,".fai"),header = FALSE)
stopifnot(all(chromosomes[[2]][match(autosomes,chromosomes[[1]])] < step))

# 60d.1  Verify the common grid directly on the original lab scale
# Flatten (chromosome, position) into a sortable integer represented exactly
# as a double. Keep all coordinates for detecting invalid public dyads.
coordinates <- support <- summary <- list()
for (i in seq_along(autosomes)) {
  chr <- autosomes[i]
  d <- read_sites(chr)
  observed <- complete.cases(d$milli[,,"mc"]) & complete.cases(d$milli[,,"hmc"])
  stopifnot(identical(observed,d$common),all(diff(d$pos) > 0L),ncol(d$milli) == 16L)
  coordinates[[i]] <- i*step+d$pos
  support[[i]] <- observed
  summary[[i]] <- data.frame(chrom = chr,all_sites = length(observed),retained = sum(observed))
  cat(chr,sum(observed),"laboratory-supported dyads\n")
}
reference <- unlist(coordinates,use.names = FALSE)
keep <- unlist(support,use.names = FALSE)
stopifnot(all(diff(reference) > 0),max(reference) < 2^53)
slot <- rep(NA_integer_,length(keep))
slot[keep] <- seq_len(sum(keep))
counts <- bind_rows(summary)
counts$last <- cumsum(counts$retained)
counts$first <- counts$last-counts$retained+1L
saveRDS(list(reference = reference,slot = slot,step = step),file.path(out,"atlas_grid.rds"),compress = FALSE)
readr::write_tsv(counts,file.path(out,"atlas_grid.tsv"),num_threads = 1)

# 60d.2  Distinguish the original 12 classes from two Granule subdivisions
# Each granule nucleus appears once per scenario. Its region and cluster
# prefix are sensitivity labels, without an assumed cellular interpretation.
granule <- filter(manifest,category == "Granule")
stopifnot(all(grepl("^c16_c0_c[012]_c[012]_r[0-4]$",granule$CellGroup)))
anatomy <- mutate(granule,category = paste0("Granule_",CEMBARegion))
structure <- mutate(granule,category = paste0("Granule_group",sub("^c16_c0_c([012])_.*","\\1",CellGroup)))
assignments <- bind_rows(main = manifest,region = anatomy,group = structure,.id = "scenario") %>%
               select(scenario,acc,cell,Sample,CEMBARegion,CellGroup,category,half,within_type,mCGFrac)
stopifnot(!anyDuplicated(assignments[c("scenario","acc")]),setequal(assignments$category,categories),
          all(table(assignments$category,assignments$half) > 0),
          all(vapply(split(manifest$half,manifest$Sample),function(x) length(unique(x)) == 1,logical(1))))
print(with(assignments,table(category,half)))
readr::write_tsv(assignments,file.path(out,"reference_assignments.tsv"),num_threads = 1)
cat("Saved",length(keep),"CpGs,",sum(keep),"with complete support, to",out,"\n")
