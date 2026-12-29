# 61_state_mixture/section_61ag_reassign_cells.R
# How much attenuation can follow simply from having fewer effective nuclei?
# Unit    Each nucleus keeps its library, depth decile and TSS enrichment third.
# Inputs  61ac cell weights, 61ad sparse counts and depths.
# Outputs 61_state_mixture/tables/reassigned_{cells.tsv.gz,indices.rds,profiles.rds}.
# From research/R in mariner_env run   Rscript 61_state_mixture/section_61ag_reassign_cells.R

suppressPackageStartupMessages(library(Matrix))
source("shared/formats.R")
source("shared/precision.R")
source("14_perturbations/gene_comparisons.R")
source("61_state_mixture/states.R")
source("61_state_mixture/cell_profiles.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
profiles <- normal_cell_profiles(out,elements)
anchor <- elements$clear & elements$away
sparse <- readRDS(file.path(out,"differentiating.rds"))
counts <- read.delim(file.path(out,"anchor_counts.tsv"))
seed <- 831904L
repeats <- 99L
rules <- c("time","time_depth")
data.table::setDTthreads(1L)
pd <- reticulate::import("pandas",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)

# 1. Match the original 12-digit cell record before defining strata. We
# keep the two types of weights together when assigning them to a new cell.
cells <- reticulate::py_to_r(pd$read_csv(file.path(out,"cell_contributions_model.tsv.gz"),
                                        sep="\t",low_memory=FALSE))
stopifnot(all(cells$column==counts$column))
cells$anchor_count <- counts$anchor_count
d <- subset(cells,state %in% c("P04diff","P07diff","P14diff"))
stopifnot(identical(colnames(sparse),d$Cell),all(Matrix::colSums(sparse)==d$anchor_count),
          nrow(sparse)==sum(anchor))
d$depth_decile <- d$tss_third <- integer(nrow(d))
rng <- np$random$default_rng(seed)
assignments <- matrix(seq_len(nrow(d)),nrow(d),repeats+1L)
colnames(assignments) <- as.character(0:repeats)
groups <- sort(unique(d$key_id),method="radix")
for (key in groups) {
  i <- which(d$key_id==key)
  d$depth_decile[i] <- quantile_band(d$nFrags[i],10L)-1L
  d$tss_third[i] <- quantile_band(d$TSSEnrichment[i],3L)-1L
  strata <- split(i,3L*d$depth_decile[i]+d$tss_third[i])
  # Trial zero uses actual weights. Trials 1–99 permute within each
  # stratum, in ascending library, trial, depth and enrichment order.
  for (trial in seq_len(repeats)) for (members in strata) {
    draw <- rng$permutation(np$asarray(array(members-1L),dtype="int64"))
    assignments[members,trial+1L] <- as.integer(array_from_file(draw))+1L
  }
  for (members in strata) {
    check <- assignments[members,,drop=FALSE]
    stopifnot(all(vapply(seq_len(ncol(check)),function(j) identical(sort(check[,j]),members),TRUE)))
  }
  cat(key,length(i),"nuclei in",length(strata),"strata\n")
}
saveRDS(assignments-1L,file.path(out,"reassigned_indices.rds"))
write_precise(d[c("Cell","key_id","state","column","depth_decile","tss_third")],
              file.path(out,"reassignment_strata.tsv.gz"))

# 2. Preserve the count normalization of each recipient cell. A trial
# changes only which cell receives which weight, leaving the stratum mass fixed.
reference <- quality <- list()
for (key in groups) {
  i <- which(d$key_id==key)
  sex <- unique(d$Sex[i])
  state <- unique(d$state[i])
  stopifnot(length(sex)==1L,length(state)==1L)
  for (rule in rules) {
    w <- d[[paste0("w_",rule)]]
    weights <- matrix(w[assignments[i,]],nrow=length(i))
    stopifnot(max(abs(colSums(weights)-1))<1e-10)
    profile <- as.matrix(sparse[,i,drop=FALSE]%*%(weights/d$anchor_count[i]))*nrow(sparse)
    old <- profiles[[sex]][anchor,paste0(state,"Q",rule)]
    stopifnot(max(abs(profile[,1]-old))<1e-9,max(abs(colMeans(profile)-1))<1e-9)
    id <- paste(sex,state,rule,sep="/")
    reference[[id]] <- profile
    weighted <- function(field) as.vector(crossprod(d[[field]][i],weights))
    quality[[id]] <- data.frame(key_id=key,sex=sex,state=state,rule=rule,trial=0:repeats,
      time=weighted("Pseudotime_GC"),depth=weighted("nFrags"),tss=weighted("TSSEnrichment"),
      anchor=weighted("anchor_count"),ess=1/colSums(weights^2))
  }
}
write_precise(do.call(rbind,quality),file.path(out,"reassigned_cells.tsv.gz"))
saveRDS(reference,file.path(out,"reassigned_profiles.rds"),compress=FALSE)
cat(length(reference),"sets of",repeats+1L,"matched and reassigned profiles saved to",out,"\n")
