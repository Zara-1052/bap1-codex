# 16_external_rna/section_16w2_split_controls.R
# What happens if the lab baseline is measured in independent controls?
# Unit    One balanced split of adult biological libraries within each assay
# Inputs  16v common genes, 16w draw records, 19e assays, 19g split definitions
# Outputs 16_external_rna/tables/continuous_chromatin_split_*
# From research/R in mariner_env run   Rscript 16_external_rna/section_16w2_split_controls.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/continuous_design.R")
source("16_external_rna/block_sampling.R")
source("19_long_genes/control_rotation.R")
out <- "16_external_rna/tables"
parent <- read_long("19_long_genes/tables/lab100_genes.tsv.gz")
assays <- readRDS("19_long_genes/tables/lab100_profiles.rds")
metrics <- sort(union(baselines,outcomes),method = "radix")
adult <- setNames(assays[paste0("adult_",metrics)],metrics)
groups <- lapply(adult,rotation_numbers)
seed <- 256019L
rotations <- 24L

# 16w2.1  The original library splits followed the chromosome resamples
# Replay and check each prior draw before assigning a sample. The earlier
# pooled and later raw analyses each started a new random sequence.
start_stream <- function(suffix) {
  stream <- pcg64(seed)
  history <- read_long(file.path(out,paste0("continuous_chromatin_chromosome_draws",suffix,".tsv")))
  for (i in seq_len(nrow(history))) {
    n <- history$n_blocks[i]
    values <- as.integer(reticulate::py_to_r(stream$integers(0L,n,size = n*history$replicates[i])))
    checksum <- digest::digest(writeBin(values,raw(),size = 2L,endian = "little"),algo = "sha256",serialize = FALSE)
    stopifnot(checksum == history$draws_sha256[i])
  }
  stream
}

# 16w2.2  Use the same physical split within Hi-C and within DNA
# In every assay at least two samples of each genotype must remain. The
# controls used for the baseline never enter the held-out response.
split_assays <- function(index,stream) {
  partitions <- start <- change <- records <- list()
  for (metric in metrics) {
    family <- modality(metric)
    a <- adult[[metric]]
    if (is.null(partitions[[family]])) {
      n <- sum(!a$mutant)
      chosen <- stream$choice(n,size = as.integer(max(1L,n %/% 2L)),replace = FALSE)
      partitions[[family]] <- as.integer(reticulate::py_to_r(chosen))+1L
    }
    train <- groups[[metric]] %in% partitions[[family]]
    baseline <- train & !a$mutant
    control <- !train & !a$mutant
    mutant <- !train & a$mutant
    stopifnot(any(baseline),sum(control) >= 2L,sum(control) == sum(mutant),all(a$valid[index]))
    start[[metric]] <- rowMeans(a$x[index,baseline,drop = FALSE])
    change[[metric]] <- rowMeans(a$x[index,mutant])-rowMeans(a$x[index,control])
    role <- ifelse(train,ifelse(a$mutant,"omit","baseline"),ifelse(a$mutant,"case","control"))
    records[[metric]] <- data.frame(outcome = metric,sample = a$labels,genotype = as.integer(a$mutant),role)
  }
  list(baseline = as.matrix(as.data.frame(start[baselines])),response = as.matrix(as.data.frame(change[outcomes])),
       records = bind_rows(records))
}

# 16w2.3  Compare independent state terms, additional laboratory control
# levels and the held-out RNA response. The latter model omits the exon
# outcome because that same quantity enters its adjustment.
for (raw in c(FALSE,TRUE)) {
  suffix <- if (raw) "_raw" else ""
  stream <- start_stream(suffix)
  frame <- read_long(file.path(out,paste0("continuous_chromatin_common",suffix,".tsv.gz")))
  index <- match(frame$gid,parent$gid)
  stopifnot(!anyNA(index))
  features <- c("exons","FANS_body",if (raw) c("pooled_exons","pooled_FANS_body"))
  populations <- list(all = rep(TRUE,nrow(frame)),outside_selected = !frame$selected)
  results <- assignments <- list()
  for (rotation in 0:(rotations-1L)) {
    split <- split_assays(index,stream)
    assignments[[rotation+1L]] <- data.frame(rotation,split$records)
    for (population in names(populations)) {
      take <- populations[[population]]
      d <- frame[take, ]
      responses <- split$response[take, ]
      base <- as.matrix(d[context])
      expanded <- cbind(base,split$baseline[take, ])
      designs <- list(independent_context = base,with_independent_control_baseline = expanded,
                      plus_heldout_RNA = cbind(expanded,response_RNA = responses[,"exons"]))
      for (feature in features) {
        values <- cbind(extract_effects(d,feature),responses)
        for (adjustment in names(designs)) {
          residual <- remove_context(values,designs[[adjustment]])
          fields <- if (adjustment == "plus_heldout_RNA") setdiff(outcomes,"exons") else outcomes
          correlations <- with_differences(cor(residual[,fields],residual[,panels]))
          results[[length(results)+1L]] <- data.frame(rotation,population,feature,adjustment,
              outcome = rep(fields,each = ncol(correlations)),external = colnames(correlations),
              n = nrow(d),pearson = as.vector(t(correlations)))
        }
      }
    }
    cat(suffix,rotation,"completed\n")
  }
  estimates <- bind_rows(results)
  summary <- estimates %>% group_by(population,feature,adjustment,outcome,external,n) %>%
    summarise(median = median(pearson),smallest = min(pearson),largest = max(pearson),
              mean = mean(pearson),.groups = "drop")
  save <- function(d,name,large = TRUE) {
    path <- file.path(out,paste0("continuous_chromatin_split_",name,suffix,if (large) ".tsv.gz" else ".tsv"))
    readr::write_tsv(d,path,num_threads = 1)
    cat(path,nrow(d),"rows\n")
  }
  save(estimates,"rotations")
  save(summary,"summary",FALSE)
  save(bind_rows(assignments),"samples")
}
