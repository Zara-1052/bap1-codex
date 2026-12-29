# 17_introns/section_17m_baseline_splits.R
# Do the first Bap1 and Etv1 comparisons share total RNA change or position change?
# Unit    A common gene, or one held-out set of biological libraries
# Inputs  17b counts, 17i provisional genes, 16d/16k public data, 15c normal reference
# Outputs 16_external_rna/stages/fans_provisional/provisional_exact_intronic_*
# From research/R in mariner_env run   Rscript 17_introns/section_17m_baseline_splits.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
source("17_introns/public_windows.R")
out <- "16_external_rna/stages/fans_provisional"
panel <- "etv1_provisional"
common <- read.delim(file.path(out,"raw_fans_bap1_gradient_common.tsv.gz"),quote = "",na.strings = c("","NA"))
authors <- unique(read.delim("14_perturbations/tables/published_gene_sets_verified.tsv")$gid)
ref <- data.table::fread("15_cell_identity/tables/sepp_gene_reference.tsv.gz",data.table = FALSE,nThread = 1)
abundance <- c("P7_all_GC_mean_gc_cpm","P14_all_GC_mean_gc_cpm","adult_GC_defined_mean_gc_cpm")
terms <- c("bap1_total","etv1_total","bap1_ratio","etv1_ratio")
area_stream <- pcg64(67291L)
sample_stream <- pcg64(98763L)
fits <- public_matrix("exon",panel)
genes <- common %>% inner_join(transmute(fits,gid,etv_exon = logFC,etv_exon_start = control_CPM),
     by = "gid",relationship = "one-to-one") %>%
  inner_join(select(ref,gid,all_of(c(normal_terms,specificity_terms,abundance))),by = "gid",relationship = "one-to-one") %>%
  filter(if_all(all_of(c(normal_terms,specificity_terms,abundance,"log2FoldChange","etv_exon")),is.finite))
genes[paste0("log_",abundance)] <- log2(genes[abundance]+1)
cat(nrow(genes),"common genes,",sum(!genes$gid %in% authors),"outside all selected panels\n")

# 17m.1  Rebuild each total and end ratio from the same decile definitions
# Add half a fragment before dividing by the appropriate experiment's size.
# The lab exon baseline uses Salmon despite the TE-based intronic scaling.
lab <- rna_libraries("adult_salmon")
adult <- lab$metadata %>% transmute(sample = public_name,rep = pair,control = condition == "ctrl")
lab_size <- read.delim("10_rna/tables/adult_te_size_factors.tsv")
s <- lab_size$size_factor[match(adult$sample,lab_size$sample)]
raw <- read.delim("17_introns/tables/intron_pairs_sense.tsv.gz")
x <- as.matrix(raw[adult$sample])
rownames(x) <- raw$GeneID
gids <- unique(raw$gid)
lab_windows <- list(total = sum_tenths(raw,x,gids,0:9)$counts,
  first = sum_tenths(raw,x,gids,0:2)$counts,last = sum_tenths(raw,x,gids,7:9)$counts)
lab_exon <- log2(lab$counts+1)
colnames(lab_exon) <- adult$sample[match(colnames(lab_exon),lab$metadata$sample)]
external <- read.delim(file.path(out,"public_contrast_membership.tsv")) %>%
  transmute(sample = run_accession,rep,control = condition == "control")
normalization <- read.delim("16_external_rna/models/body/etv1_provisional_normalization.tsv")
stopifnot(identical(normalization$run_accession,external$sample))
effective_size <- normalization$filtered_assigned_fragments*normalization$norm_factor
effective_size <- effective_size/exp(mean(log(effective_size)))
public <- external_windows("sense")
public_windows <- list(total = public$total,first = public$windows$main$first$counts,
                       last = public$windows$main$last$counts)
public_exon <- public_matrix("exon",panel,"logCPM")
library_matrices <- function(windows,m,depth,exons,fields) {
  measurements <- lapply(windows,function(x) window_log_counts(x[genes$gid,m$sample],.5,depth))
  measurements$ratio <- measurements$last-measurements$first
  for (name in names(measurements)) {
    value <- measurements[[name]]
    calculated <- rowMeans(value[,!m$control])-rowMeans(value[,m$control])
    stopifnot(max(abs(calculated-genes[[paste0(fields,name)]])) < 1e-7)
  }
  measurements$exon <- exons[genes$gid,m$sample]
  measurements
}
measurements <- list(bap1 = library_matrices(lab_windows,adult,s,lab_exon,"intronic_"),
  etv1 = library_matrices(public_windows,external,effective_size,public_exon,paste0(panel,"_intronic_")))
metadata <- list(bap1 = adult,etv1 = external)

# 17m.2  Total and ratio use separate paired block tests
# The third comparison uses one draw for the two correlations it subtracts.
compare_outcomes <- function(d,model,design) {
  values <- if (is.null(design)) d else adjust_changes(d,terms,design)
  a <- values$bap1_total
  b <- values$etv1_total
  c <- values$bap1_ratio
  e <- values$etv1_ratio
  point <- c(cor(a,b),cor(c,e),cor(a,b)-cor(c,e))
  binds <- function() block_draws(values$gid,values$block,area_stream)
  total <- binds()
  ratio <- binds()
  joint <- binds()
  samples <- list(correlation_draws(a,b,total)$r,correlation_draws(c,e,ratio)$r,
                  correlation_draws(a,b,joint)$r-correlation_draws(c,e,joint)$r)
  bounds <- t(vapply(samples,interval95,numeric(2)))
  header <- data.frame(model,measure = c("total","ratio","total_minus_ratio"),n = nrow(values))
  list(estimates = data.frame(header,pearson = point,lo = bounds[,1],hi = bounds[,2]),
       draws = data.frame(header,bind_rows(total$record,ratio$record,joint$record)))
}

# 17m.3  Relearn control baselines on disjoint samples
# Treat printed replicate numbers as blocks for this sensitivity. Within
# each study omit the corresponding perturbation from the held-out contrast.
primary <- rotations <- assignments <- records <- list()
for (population in c("all","outside_selected")) {
  d <- if (population == "all") genes else filter(genes,!gid %in% authors)
  base <- cbind(const = 1,log_length = log2(d$length),log_bp_first = log2(d$bp_first),
                log_bp_last = log2(d$bp_last),as.matrix(d[c(normal_terms,paste0("log_",abundance),specificity_terms)]))
  main <- transmute(d,gid,block,bap1_total = intronic_total,etv1_total = etv1_provisional_intronic_total,
                    bap1_ratio = intronic_ratio,etv1_ratio = etv1_provisional_intronic_ratio)
  designs <- list(unadjusted = NULL,normal_specificity = base,
                  plus_both_exon_responses = cbind(base,d$log2FoldChange,d$etv_exon))
  for (name in names(designs)) {
    result <- compare_outcomes(main,name,designs[[name]])
    primary[[length(primary)+1L]] <- data.frame(population,result$estimates)
    records[[length(records)+1L]] <- data.frame(population,result$draws)
  }
  for (iteration in 0:23) {
    change <- d[c("gid","block")]
    baseline <- base
    for (study in names(metadata)) {
      meta <- metadata[[study]]
      blocks <- sort(unique(meta$rep))
      stopifnot(length(blocks) == nrow(meta)/2)
      index <- sample_stream$choice(length(blocks),size = as.integer(length(blocks) %/% 2L),replace = FALSE)
      training <- meta$rep %in% blocks[as.integer(reticulate::py_to_r(index))+1L]
      train <- training & meta$control
      control <- !training & meta$control
      treated <- !training & !meta$control
      stopifnot(sum(control) == sum(treated))
      for (metric in c("total","ratio","exon")) {
        x <- measurements[[study]][[metric]][d$gid, ]
        change[[paste(study,metric,sep = "_")]] <- rowMeans(x[,treated])-rowMeans(x[,control])
        baseline <- cbind(baseline,rowMeans(x[,train]))
      }
      role <- ifelse(training,ifelse(meta$control,"baseline","omit"),ifelse(meta$control,"control","perturbed"))
      assignments[[length(assignments)+1L]] <- data.frame(population,iteration,study,sample = meta$sample,role)
    }
    designs <- list(normal_specificity = base,independent_baselines = baseline,
                    plus_heldout_exon_responses = cbind(baseline,change$bap1_exon,change$etv1_exon))
    for (name in names(designs)) {
      values <- adjust_changes(change,terms,designs[[name]])
      total <- cor(values$bap1_total,values$etv1_total)
      ratio <- cor(values$bap1_ratio,values$etv1_ratio)
      rotations[[length(rotations)+1L]] <- data.frame(population,iteration,model = name,
        measure = c("total","ratio","total_minus_ratio"),n = nrow(d),pearson = c(total,ratio,total-ratio))
    }
  }
}
summary <- bind_rows(rotations) %>% group_by(population,model,measure,n) %>%
  summarise(median = median(pearson),smallest = min(pearson),largest = max(pearson),.groups = "drop")
print(summary)
save <- function(data,name) {
  path <- file.path(out,paste0("provisional_exact_intronic_",name))
  readr::write_tsv(data,path,num_threads = 1)
  cat(path,nrow(data),"rows\n")
}
save(bind_rows(primary),"adjusted.tsv")
save(bind_rows(rotations),"rotations.tsv")
save(summary,"split_summary.tsv")
save(bind_rows(assignments),"split_samples.tsv.gz")
save(bind_rows(records),"draws.tsv")
