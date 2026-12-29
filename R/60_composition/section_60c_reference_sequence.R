# 60_composition/section_60c_reference_sequence.R
# Do the retained cytosine positions agree with both strands of the mm10 reference?
# Unit    Every 103rd CG or CAC in one strand, autosome and original input batch
# Inputs  60b parser products for the first nucleus per class, indexed FASTA on EC2
# Outputs 60_composition/tables/parser_audit.tsv, parser_positions.tsv.gz and raw_cell_totals.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60c_reference_sequence.R

suppressPackageStartupMessages({library(Rsamtools);library(dplyr)})
source("60_composition/atlas.R")
out <- "60_composition/tables"
manifest <- read.delim(file.path(out,"reference_manifest.tsv"))
cells <- filter(manifest,within_type == 0L)
stopifnot(nrow(cells) == length(cell_types),setequal(cells$category,cell_types))
genome_file <- FaFile(genome)

# 60c.1  Restart sampling in every original 32 MiB input batch
# The first position for each strand and context is checked, then every
# 103rd retained observation. Keep total rows and reads for each group.
measurements <- selected <- tally <- list()
for (i in seq_len(nrow(cells))) {
  row <- cells[i, ]
  parsed <- readRDS(cell_path(row$acc))
  d <- parsed$sites
  block <- rep(parsed$batches$block,parsed$batches$retained)
  id <- d$ch+19L*(d$ctx+4L*(block-1L))
  take <- unlist(lapply(split(seq_len(nrow(d)),id),function(rows) rows[seq.int(1L,length(rows),by = 103L)]))
  selected[[i]] <- data.frame(acc = row$acc,category = row$category,chrom = autosomes[d$ch[take]],
              pos = d$pos[take],ctx = d$ctx[take],block = block[take],input_order = take,row.names = NULL)
  key <- d$ch+19L*d$ctx
  sums <- rowsum(d$cov,key)
  tally[[i]] <- data.frame(acc = row$acc,category = row$category,chrom = rep(autosomes,4L),
     ctx = rep(0:3,each = 19L),rows = tabulate(key,76L),reads = as.numeric(sums[as.character(1:76),1]))
  measurements[[i]] <- read.delim(file.path("60_composition/parsed",paste0(row$acc,"_audit.tsv")))
  cat(row$category,nrow(d),"retained cytosines,",length(take),"sequence probes\n")
}
probes <- bind_rows(selected)

# 60c.2  The reverse-strand cytosine of CAC corresponds to genomic GTG
# on the plus strand. Check exact sequence without merging dyad partners.
sizes <- read.delim(paste0(genome,".fai"),header = FALSE)
lengths <- setNames(sizes[[2]],sizes[[1]])
probes$matched <- FALSE
for (chr in autosomes) {
  reference <- scanFa(genome_file,param = GRanges(chr,IRanges(1L,lengths[chr])))[[1]]
  i <- which(probes$chrom == chr)
  probes$matched[i] <- reference_match(probes$pos[i],probes$ctx[i],reference)
}
if (!all(probes$matched)) {print(head(filter(probes,!matched)));stop("Unexpected sequence context")}
audit <- probes %>% group_by(acc,category,chrom,ctx) %>%
   summarise(checked = n(),matched = sum(matched),.groups = "drop") %>%
   right_join(bind_rows(tally),by = c("acc","category","chrom","ctx"),relationship = "one-to-one")
stopifnot(all(audit$matched == audit$checked),all(audit$checked > 0))
print(audit %>% group_by(ctx) %>% summarise(across(c(rows,checked,matched,reads),sum),.groups = "drop"))
readr::write_tsv(audit,file.path(out,"parser_audit.tsv"),num_threads = 1)
readr::write_tsv(probes,file.path(out,"parser_positions.tsv.gz"),num_threads = 1)
readr::write_tsv(bind_rows(measurements),file.path(out,"raw_cell_totals.tsv"),num_threads = 1)
cat("Saved",nrow(probes),"strand-specific reference comparisons to",out,"\n")
