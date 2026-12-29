# 56_direction/section_56o_within_nuclei.R
# Does the favored strand differ within individual nuclei or only after pooling cells?
# Unit: a CpG measured in one nucleus, or a position in one pooled reference class.
# Inputs: 56e individual and pooled strand records, 56h site masks and 53d sequence scores.
# Outputs: 56_direction/tables/atlas_support.tsv, same_nucleus.tsv.gz, atlas_strand_chrom.tsv.gz,
# paired_nuclei.rds and atlas_sources.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56o_within_nuclei.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/nuclear_pairs.R")
roster <- read.delim(file.path(direction_tables,"atlas_counts.tsv"))
panel <- paired_panel()
rules <- sequence_groups(panel)[channel_rules]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(sum(roster$category=="Granule")==96L,nrow(roster)==391L,!anyDuplicated(roster$acc))

# 1. Begin with one granule nucleus. Within-nucleus pairs only require
# at least one read on each side. Neither a shared fragment nor a
# single allele is identifiable from these two frequencies.
one <- subset(roster,category=="Granule")[1,]
print(one[1:9])
sample_pairs <- nuclear_pair(one)
print(head(data.frame(chrom=panel$chrom[sample_pairs$site],pos=panel$pos[sample_pairs$site],sample_pairs)))
print(head(nuclear_sums(sample_pairs,rules,panel,FALSE)))

# 2. Compare the two pooled halves with data paired within each
# nucleus. Preserve the site index for every individual observation.
# Granule cells also have a one-read-per-side check, regional subsets,
# preparation subsets and independent halves of the aggregate.
by_class <- function(category) {
  cells <- roster[roster$category==category,]
  first <- read_half(category,0L)
  second <- read_half(category,1L)
  total <- pooled_pair(first+second)
  observed <- setNames(lapply(seq_len(nrow(cells)),function(i) nuclear_pair(cells[i,])),cells$acc)
  same <- bind_rows(observed,.id="acc")
  stopifnot(nrow(same)==sum(cells$pairs),all(same$site %in% total$site))
  active <- if (category=="Granule") rules else rules[c("both","opposed")]
  support <- data.frame(category,source_groups=n_distinct(cells$sample),cells=nrow(cells),
              pairs=nrow(same),dyads=n_distinct(same$site),shared_dyads=nrow(total))
  print(support)
  summarize <- function(pairs,mode,source) {
    data.frame(nuclear_sums(pairs,active,panel),mode,source,category)
  }
  stats <- list(summarize(total,"aggregate","all"),summarize(same,"same_nucleus","all"))
  individual <- origins <- NULL
  if (category=="Granule") {
    single <- subset(same,plus_n==1 & minus_n==1)
    stats[[3]] <- summarize(single,"one_per_side","all")
    stats[[4]] <- summarize(pooled_pair(first),"aggregate","half0")
    stats[[5]] <- summarize(pooled_pair(second),"aggregate","half1")
    for (field in c("sample","region")) for (label in unique(cells[[field]])) {
      accessions <- cells$acc[cells[[field]]==label]
      selected <- same[same$acc %in% accessions,]
      stats[[length(stats)+1L]] <- summarize(selected,"same_nucleus",label)
    }
    individual <- bind_rows(lapply(seq_len(nrow(cells)),function(i) {
      r <- cells[i,]
      estimates <- nuclear_sums(observed[[i]],active,panel,FALSE)
      data.frame(estimates,cell=r$cell,acc=r$acc,origin=r$sample,area=r$region,half=r$half,cluster=r$cluster)
    }))
    origins <- cells[c("acc","sample","region","half","cluster")]
  }
  list(sums=bind_rows(stats),counts=support,individual=individual,pairs=observed,origins=origins)
}
categories <- unique(roster$category)
comparisons <- parallel::mclapply(categories,by_class,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(comparisons,is.list,TRUE))
if (length(bad)) stop(categories[bad[1]]," ",comparisons[[bad[1]]])
names(comparisons) <- categories
sums <- bind_rows(lapply(comparisons,"[[","sums"))
support <- bind_rows(lapply(comparisons,"[[","counts"))
print(support)
write_precise(support,file.path(direction_tables,"atlas_support.tsv"))
write_precise(comparisons$Granule$individual,file.path(direction_tables,"same_nucleus.tsv.gz"))
write_precise(comparisons$Granule$origins,file.path(direction_tables,"atlas_sources.tsv"))
write_precise(sums,file.path(direction_tables,"atlas_strand_chrom.tsv.gz"))
saveRDS(lapply(comparisons,"[[","pairs"),file.path(direction_tables,"paired_nuclei.rds"))
cat(nrow(sums),"chromosome rows saved in",direction_tables,"\n")
