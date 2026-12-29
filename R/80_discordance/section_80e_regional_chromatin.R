# 80_discordance/section_80e_regional_chromatin.R
# How do the 25 kb chromatin changes compare when dates carry equal weight?
# Unit: one fixed 25 kb bin in an individual library or assay and date.
# Inputs: 80c assay roster and 80d midpoint profiles. For an isolated
# comparison, BAP1_DISCORD_INPUT=retained reads historical count grids.
# Outputs: 80_discordance/tables/{grid_counts,regional_chromatin}.rds,
# collection_roles.tsv and first_date.tsv
# Working directory: research/R
# Rscript 80_discordance/section_80e_regional_chromatin.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/chromatin_profiles.R")
source("80_discordance/regional_fields.R")
source("shared/precision.R")
source("shared/geo_records.R")
out <- region_directory()
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input <- Sys.getenv("BAP1_DISCORD_INPUT","rebuilt")
original <- "../investigations/discordance/results"
marks <- read.delim(file.path(discord_tables,"marks.tsv"))
qc <- read.delim(file.path(if (input=="retained") original else discord_tables,"marks_qc.tsv"))
sizes <- mm10_lengths()
data.table::setDTthreads(1L)
# Use the original vectorized log2 primitive for a separate test of
# near ties in ranks and nonlinear splits. The default uses base R.
log_method <- Sys.getenv("BAP1_REGIONAL_LOG","R")
log_cpm <- function(relative) {
  if (log_method=="R") return(log2(relative))
  stopifnot(log_method=="source")
  np <- reticulate::import("numpy",convert=FALSE)
  array_from_file(np$log2(np$asfortranarray(relative)))
}
cat("log2 implementation:",log_method,"\n")
stopifnot(identical(marks$name,qc$name),input %in% c("rebuilt","retained"))

# 1. Use the full grid including partial chromosome ends until the
# common regional panel is joined. A track has no raw midpoint count.
meta <- marks %>% mutate(lib=qc$readable,arm=paste(stage,mark,sep="_")) %>%
   filter(kind=="count")
bins <- bind_rows(lapply(autosomes,function(chr) data.frame(chrom=chr,start=seq(0L,sizes[chr]-1L,25000L))))
if (input=="rebuilt") {
  grid <- bins
  for (id in meta$name) {
    path <- file.path("80_discordance/marks",paste0(id,".rds"))
    j <- match(id,qc$name)
    stopifnot(file_sha(path)==qc$sha256[j])
    counts <- readRDS(path)$grid
    stopifnot(identical(names(counts),autosomes),sum(unlist(counts))==qc$unique[j])
    grid[[id]] <- unlist(counts,use.names=FALSE)
  }
} else {
  cat("Using supplied fixed-bin counts and readable totals\n")
  grid <- read_parquet(file.path(original,"grid_counts.parquet"))
}
stopifnot(identical(names(grid),c("chrom","start",meta$name)),
          all(grid$chrom==bins$chrom),all(grid$start==bins$start),all(meta$lib>0))
saveRDS(grid,file.path(out,"grid_counts.rds"))

# 2. Inspect one collection. The regional change is the difference
# between *mean log counts per million*. A half-count is added
# before division by the number of readable fragments in that library.
meta <- meta %>% group_by(arm) %>% mutate(date_id=match(collection,sort(unique(collection)))-1L) %>% ungroup()
roster <- as.data.frame(filter(meta,main))
write_precise(roster[c("arm","date_id","collection","gt","name","lib")],file.path(out,"collection_roles.tsv"))
example <- filter(roster,arm=="adult_ub",date_id==0L)
i <- which(bins$chrom=="chr1" & bins$start==3000000L)
example$count <- as.numeric(grid[i,example$name])
example$log_CPM <- log_cpm((example$count+.5)*1e6/example$lib)
print(example[c("name","collection","gt","count","lib","log_CPM")])
write_precise(example[c("name","collection","gt","count","lib","log_CPM")],file.path(out,"first_date.tsv"))

# 3. Every collection supplies its own genotype difference. The
# primary comparison omits two ATAC preparations. Keep raw log
# levels distinct from the earlier rank-based signals in 34.
response <- bins
for (arm in sort(unique(roster$arm),method="radix")) {
  selected <- roster[roster$arm==arm, ]
  dates <- sort(unique(selected$collection))
  t <- log_cpm(sweep((as.matrix(grid[selected$name])+.5)*1e6,2,selected$lib,"/"))
  ctrl <- mut <- list()
  for (j in seq_along(dates)) {
    members <- selected$collection==dates[j]
    sample_average <- function(genotype) {
      ids <- which(members & selected$gt==genotype)
      stopifnot(length(ids)>0L)
      Reduce(`+`,lapply(ids,function(k) t[,k]))/length(ids)
    }
    ctrl[[j]] <- sample_average("ctrl")
    mut[[j]] <- sample_average("mut")
    response[[paste0(arm,"_date",j-1L)]] <- mut[[j]]-ctrl[[j]]
  }
  reference <- Reduce(`+`,ctrl)/length(ctrl)
  mutant <- Reduce(`+`,mut)/length(mut)
  response[[paste0(arm,"_raw")]] <- mutant-reference
  response[[paste0(arm,"_level")]] <- (mutant+reference)/2
  response[[paste0(arm,"_rawctrl")]] <- reference
  cat(arm,nrow(selected),"libraries,",length(dates),"collections\n")
}
saveRDS(response,file.path(out,"regional_chromatin.rds"))
cat(nrow(response),"25 kb grid entries saved in",out,"\n")
