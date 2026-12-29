# 48_inside_genes/section_48b_regional_DNA.R
# Is a DNA effect near a summit also present in distant parts of the same gene?
# Unit: a landmark by region, with total, 5mCG and 5hmCG for each of 16 pools.
# Inputs: 01b/c common counts, 04a visibility and 48a BED intervals.
# Outputs: 48_inside_genes/tables/{four_dna.rds,four_counts.tsv}
# Working directory: research/R
# Rscript 48_inside_genes/section_48b_regional_DNA.R

suppressPackageStartupMessages(library(dplyr))
source("48_inside_genes/summit_counts.R")
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
coordinates <- data.table::fread(file.path(tables,"four_coordinates.tsv.gz"),data.table=FALSE)
pools <- dna_pools()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
print(data.frame(offset=0:15,pools[c("sample_id","stage","sex","batch")]))

# 1. Each common CpG with a positive classified denominator in all
# pools has one vote. Keep the high-depth, reference-visible and pooled
# read alternatives distinct. A dyad belongs to the region of its C.
measure_regions <- function(chr) {
  raw <- common_dyads(chr,pools)
  z <- coordinates[coordinates$chrom==chr, ]
  eligible <- rep(TRUE,length(raw$pos))
  panel <- split(z,z$part)
  result <- list()
  for (scope in names(panel)) {
    result[[scope]] <- regional_dna(panel[[scope]],raw,eligible,scope)
    if (scope=="window") {
      rules <- list(depth5=rowSums(raw$depth<5L)==0,reads=eligible,
                    visible=visible_dyads(read_visibility(chr),raw$pos))
      for (name in names(rules)) result[[name]] <- regional_dna(panel[[scope]],raw,rules[[name]],name)
    }
  }
  cat(chr,length(raw$pos),"dyads across",length(result),"definitions\n")
  bind_rows(result)
}
autosomes <- paste0("chr",1:19)
by_chr <- parallel::mclapply(autosomes,measure_regions,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chr,is.data.frame,TRUE))
if (length(bad)) {print(autosomes[bad]);stop(by_chr[[bad[1]]])}
values <- bind_rows(by_chr)
stopifnot(!anyDuplicated(values[c("scope","landmark")]))

# 2. Check the whole window against its disjoint core and shoulders
# for each sample, including landmarks at which the core is unobserved.
whole <- filter(values,scope=="window")
same_landmarks <- function(name) {
  q <- values[values$scope==name, ]
  q[match(whole$landmark,q$landmark), ]
}
core <- same_landmarks("core")
outer <- same_landmarks("shoulder")
amount <- function(q) {
  v <- as.matrix(q[pool_columns])*q$n
  v[q$n==0, ] <- 0
  v
}
stopifnot(all(whole$n==core$n+outer$n),all(whole$nref==core$nref+outer$nref),
          max(abs(amount(whole)-amount(core)-amount(outer)))<1e-7,
          !any(whole$cre | whole$artifact | whole$gap))
summary <- values %>% group_by(scope) %>% summarise(landmarks=n(),observations=sum(n),
     minimum=min(n),zero=sum(n==0),artifact=sum(artifact),gap=sum(gap),cre=sum(cre),.groups="drop")
print(summary)
print(filter(values,landmark=="ub_127") %>% select(scope,n,nref,coverage_mean,T8,M8,H8))
data.table::fwrite(summary,file.path(tables,"four_counts.tsv"),sep="\t")
saveRDS(values,file.path(tables,"four_dna.rds"))
cat(nrow(values),"landmark by region rows saved in",tables,"\n")
