# 68_nanopore/section_68h_chromosome_14.R
# Which CpGs can contribute both orientations on chromosome 14?
# Unit: a dyad on the mm10 axis before restriction to study windows.
# Inputs: 68b reciprocal map and 68d four library count arrays.
# Outputs: tables/example_coverage.tsv and tables/chr14_members.rds.
# Working directory: research/R
# Rscript 68_nanopore/section_68h_chromosome_14.R

source("68_nanopore/nano_inputs.R")
chromosome <- "chr14"
threshold <- 5L
map <- read_nano_map(chromosome)
counts <- nano_counts(chromosome)
stopifnot(length(map$pos10)==dim(counts)[1])

# 1. Add 5hmC, 5mC and unmodified calls inside each strand of
# each library. Do not add failures, deletions or other noncalls.
depth <- counts[,,,"H"] + counts[,,,"M"] + counts[,,,"C"]
stopifnot(!anyNA(depth),all(depth>=0L))
lowest <- do.call(pmin,lapply(seq_len(dim(depth)[2]),function(j)
    pmin(depth[,j,"plus"],depth[,j,"minus"])))
print(table(visible=map$visible,depth=lowest>=threshold))

# 2. Require both conditions at once. A reversal of orientation
# between assemblies remains eligible. It is not a loss of coverage.
members <- data.frame(chrom=chromosome,pos10=map$pos10,pos39=map$pos39,
    orientation=map$strand,visible=map$visible,minimum=lowest)
members$use <- members$visible & members$minimum>=threshold
selected <- members$use & members$orientation<0
example <- which(selected)[1]
if (any(selected)) {
    print(members[example,])
    print(depth[example,,])
} else cat("No covered reversed dyad in",chromosome,"\n")
print(head(members[members$visible & members$minimum==threshold-1L,]))

# 3. This is the population in the numerical example in reproduce.md.
# The 68ns01 study then asks for overlap with selected windows.
result <- data.frame(chromosome,threshold,positions=nrow(members),
    visible=sum(members$visible),usable=sum(members$use),reversed=sum(selected))
print(result)
saveRDS(members,file.path(nano_tables,"chr14_members.rds"))
write_precise(result,file.path(nano_tables,"example_coverage.tsv"))
cat("Saved the dyads and counts in",nano_tables,"\n")
