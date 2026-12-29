# 19_long_genes/section_19m3_depth_and_pairs.R
# Could pairing choices or unequal RNA observations account for the difference?
# Unit    An omitted RNA or DNA pair, then one random count draw per gene
# Inputs  19m RNA libraries and within-assay response columns
# Outputs 19_long_genes/tables/component_{omissions,thinning,thinning_draws}.tsv
# From research/R in mariner_env run   Rscript 19_long_genes/section_19m3_depth_and_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/assays.R")
source("19_long_genes/component_statistics.R")
source("shared/formats.R")
out <- "19_long_genes/tables"
data <- readRDS(file.path(out,"component_genes_unrounded.rds"))
inputs <- readRDS(file.path(out,"component_inputs.rds"))
use <- data$panel == "other" & data$measured_all
raw <- lapply(inputs$raw,function(x) x[use, ,drop = FALSE])
values <- lapply(inputs$response[c(rna_sources,targets)],function(x) x[use, ,drop = FALSE])
size <- inputs$size
seed <- 532421L

# 19m3.1  Reassign mutant labels only within repeated biological strata
# The same permutation applies to every RNA measurement. An RNA omission
# removes that pair from all four RNA measurements. A DNA omission removes
# the corresponding share and total pair together.
pairings <- list(base = 1:7,swap_23 = c(1,3,2,4,5,6,7),swap_67 = c(1:5,7,6),swap_both = c(1,3,2,4,5,7,6))
results <- list()
for (pairing in names(pairings)) {
  assigned <- values
  index <- pairings[[pairing]]
  for (field in c("age_days","sex","birth_date","collection_date")) {
    stopifnot(all(inputs$metadata[[field]][1:7] == inputs$metadata[[field]][index+7]))
  }
  for (key in rna_sources) {
    counts <- raw[[key]]
    x <- if (key == "salmon") log2(counts+.5) else if (key == "intron") {
      log2(sweep(counts+.5,2,size,"/"))
    } else log2(sweep(counts,2,size,"/")+.5)
    assigned[[key]] <- x[,7+index]-x[,1:7]
    stopifnot(max(abs(rowMeans(assigned[[key]])-rowMeans(values[[key]]))) < 1e-12)
  }
  remove <- if (pairing == "base") c("none","intron","share") else "none"
  for (label in remove) {
    units <- if (label == "none") 0L else seq_len(ncol(assigned[[label]]))
    for (unit in units) {
      d <- assigned
      affected <- switch(label,none = character(),intron = rna_sources,share = c("share","total"))
      for (key in affected) d[[key]] <- d[[key]][,-unit,drop = FALSE]
      summary <- component_association(d,matrix(numeric(),sum(use),0L)) %>%
        filter(outcome == "share",method %in% c("rank","pearson","scaled_covariance","pair_partial")) %>%
        transmute(pairing,removed = label,unit,kind = method,measure,value)
      results[[length(results)+1L]] <- summary
    }
  }
}
write_long(bind_rows(results),file.path(out,"component_omissions.tsv"))

# 19m3.2  Within a gene thin the deeper observation type to the shallower one
# Draw successively from the remaining library categories, without replacement.
# The final library receives the remaining target. Both assays have the same
# gene total after sampling. They need not have the same count in each library.
np <- reticulate::import("numpy",convert = FALSE)
rng <- np$random$default_rng(seed)
integer_array <- function(x) np$asarray(x,dtype = "int64")
thin_genes <- function(counts,goal) {
  remaining <- rowSums(counts)
  needed <- goal
  sampled <- matrix(0L,nrow(counts),ncol(counts),dimnames = dimnames(counts))
  for (i in seq_len(ncol(counts)-1L)) {
    successes <- counts[,i]
    failures <- remaining-successes
    taken <- rng$hypergeometric(integer_array(successes),integer_array(failures),integer_array(needed))
    sampled[,i] <- as.integer(reticulate::py_to_r(taken))
    needed <- needed-sampled[,i]
    remaining <- failures
  }
  sampled[,ncol(counts)] <- as.integer(needed)
  stopifnot(all(rowSums(sampled) == goal),all(sampled >= 0L & sampled <= counts))
  sampled
}
target <- pmin(rowSums(raw$intron),rowSums(raw$junction))
cat(sum(rowSums(raw$intron) > rowSums(raw$junction)),"of",length(target),"genes have more intronic observations\n")
response <- rowMeans(values$share)
detail <- draws <- list()
for (i in 0:99) {
  estimates <- list()
  for (key in c("intron","junction")) {
    thinned <- thin_genes(raw[[key]],target)
    # A constant offset from library-size adjustment cancels in the
    # across-gene correlation. Use the same half-count offset on both arms.
    log_counts <- reticulate::py_to_r(np$log2(thinned+.5))
    estimates[[key]] <- library_mean(log_counts[,8:14]-log_counts[,1:7])
    draws[[length(draws)+1L]] <- data.frame(draw = i,measure = key,target = sum(target),
      sha256 = digest::digest(writeBin(as.integer(thinned),raw(),size = 4L,endian = "little"),
                               algo = "sha256",serialize = FALSE))
  }
  for (kind in c("rank","pearson")) {
    method <- if (kind == "rank") "spearman" else "pearson"
    a <- cor(estimates$intron,response,method = method)
    b <- cor(estimates$junction,response,method = method)
    detail[[length(detail)+1L]] <- data.frame(draw = i,kind,intron = a,junction = b,gap = a-b)
  }
}
print(bind_rows(detail) %>% group_by(kind) %>% summarise(min = min(gap),median = median(gap),max = max(gap)))
write_long(bind_rows(detail),file.path(out,"component_thinning.tsv"))
write_long(bind_rows(draws),file.path(out,"component_thinning_draws.tsv"))
