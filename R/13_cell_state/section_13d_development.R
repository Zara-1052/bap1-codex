# 13_cell_state/section_13d_development.R
# Does mutant adult RNA oppose control maturation after separating controls?
# Unit    Gene, contrasted across two disjoint groups of adult libraries
# Inputs  11a-c,e recovered workbooks and mappings, 10d joint normalized counts
# Outputs 13_cell_state/tables/rna_developmental_alignment_* and draw records
# From research/R in mariner_env run   Rscript 13_cell_state/section_13d_development.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
rna <- "10_rna/tables"
historical <- "11_workbooks/tables"
out <- "13_cell_state/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
seed <- 1167L
n_boot <- 1000L
block_bp <- 5000000
np <- reticulate::import("numpy",convert = FALSE)
read_sheet <- function(name,root = historical) {
  read.delim(file.path(root,paste0(name,".tsv")),quote = "",check.names = FALSE)
}
write_results <- function(x,quantity,version) {
  path <- file.path(out,paste0("rna_developmental_alignment_",quantity,version,".tsv"))
  readr::write_tsv(x,path,num_threads = 1,na = "")
  cat(path,nrow(x),"rows\n")
}

# 13d.1  Anchor adult controls to their matching metadata stratum
# Each numbered adult control has a mutant at the same age and sex with
# matching dates. A gene's early comparison uses only the early controls.
matches <- read_sheet("adult_workbook_te_library_matches") %>%
  mutate(pair = as.integer(sub(".*([1-7])$","\\1",public_name))) %>% arrange(pair)
controls <- filter(matches,condition == "ctrl")
mutants <- filter(matches,condition == "mut")
for (field in c("pair","age_days","sex","birth_date","collection_date")) {
  stopifnot(identical(controls[[field]],mutants[[field]]))
}
stopifnot(identical(controls$pair,1:7))
adult <- read_sheet("adult_inferred_integer_counts")
biology <- read_sheet("public_rnaseq_biology",rna)
joint <- read_sheet("salmon_joint_unadjusted_normalized_counts",rna)
gene_map <- read_sheet("gencode_vM10_genes_bed_coordinates",rna) %>%
  filter(grepl("^chr[0-9]+$",chrom))
keep <- intersect(joint$gene_id,gene_map$gene_id)
public <- joint[match(keep,joint$gene_id), ]
genes <- gene_map[match(keep,gene_map$gene_id), ] %>% rename(source_gene_label = gene_id)
young_ctrl <- filter(biology,stage == "p12",condition == "ctrl")$accession
salmon <- list(control = as.matrix(public[controls$accession]),
               mutant = as.matrix(public[mutants$accession]),
               early = as.matrix(public[young_ctrl]), annotation = genes)

# Workbook rows use the combined fit's scaling across stages. Keep the early
# releases and the two label crosswalks separate. Exclude both labels if an
# M10 gene has more than one label anywhere in the original collection.
historical_matrices <- function(release,crosswalk) {
  early <- read_sheet(paste0(release,"_inferred_integer_counts"))
  scales <- read_sheet(paste0(release,"_recovered_joint_library_factors"))
  sf <- setNames(scales$normalized_size_factor,scales$sample)
  adult_sf <- setNames(scales$normalized_size_factor,sub("^adult_", "",scales$sample))
  labels <- intersect(intersect(adult$gene_symbol,early$gene_symbol),crosswalk$original_workbook_label)
  a <- adult[match(labels,adult$gene_symbol), ]
  e <- early[match(labels,early$gene_symbol), ]
  adult_ids <- c(controls$workbook_sample,mutants$workbook_sample)
  early_ids <- grep("ctrl",names(e),value = TRUE)
  stopifnot(length(early_ids) == 5L,all(adult_ids %in% names(adult_sf)))
  adult_counts <- sweep(as.matrix(a[adult_ids]),2,adult_sf[adult_ids],"/")
  early_counts <- sweep(as.matrix(e[early_ids]),2,sf[early_ids],"/")
  annotation <- crosswalk[match(labels,crosswalk$original_workbook_label), ] %>%
    rename(source_gene_label = original_workbook_label)
  list(control = adult_counts[,1:7],mutant = adult_counts[,8:14],early = early_counts,annotation = annotation)
}

# 13d.2  Make the shared-control bias visible for one split
# A high adult control count raises the age contrast and lowers the genotype
# contrast simultaneously. Giving separate controls to those contrasts
# removes that shared observation from the subtraction.
measure <- function(source,threshold) {
  a <- source$control
  m <- source$mutant
  e <- source$early
  include <- rowMeans(a) >= threshold & rowMeans(e) >= threshold &
    rowSums(!is.finite(cbind(a,m,e))) == 0L
  list(control = log2(a[include, ] + 1), mutant = log2(m[include, ] + 1),
       early = log2(e[include, ] + 1), annotation = source$annotation[include, ])
}
d <- measure(salmon,50)
dev_shared <- rowMeans(d$control) - rowMeans(d$early)
genotype_shared <- rowMeans(d$mutant) - rowMeans(d$control)
dev_distinct <- rowMeans(d$control[,1:3]) - rowMeans(d$early)
genotype_distinct <- rowMeans(d$mutant[,4:7] - d$control[,4:7])
print(c(shared = cor(dev_shared,genotype_shared),distinct = cor(dev_distinct,genotype_distinct)))
print(head(data.frame(gene = d$annotation$gene_symbol,dev_shared,genotype_shared,dev_distinct,genotype_distinct)))

# 13d.3  Quantify both directions of association
# The denominator for the first set of fractions is defined by normal
# development. The second set conditions on genotype magnitude instead.
alignment_metrics <- function(d,g) {
  up <- g[d >= .5]
  down <- -g[d <= -.5]
  gain <- d[g >= .5]
  loss <- -d[g <= -.5]
  small <- d[abs(g) < .1]
  data.frame(n_genes = length(d),spearman = cor(d,g,method = "spearman"),pearson = cor(d,g),
    linear_slope = cov(d,g) / var(d),
    development_up_n = length(up),development_up_opposite_fraction = mean(up < 0),
    development_up_opposite_0.25_fraction = mean(up <= -.25),
    development_up_median_signed_genotype_effect = median(up),
    development_down_n = length(down),development_down_opposite_fraction = mean(down < 0),
    development_down_opposite_0.25_fraction = mean(down <= -.25),
    development_down_median_signed_genotype_effect = median(down),
    genotype_up_n = length(gain),genotype_up_strong_opposite_development_fraction = mean(gain <= -.5),
    genotype_up_strong_concordant_development_fraction = mean(gain >= .5),
    genotype_down_n = length(loss),genotype_down_strong_opposite_development_fraction = mean(loss <= -.5),
    genotype_down_strong_concordant_development_fraction = mean(loss >= .5),
    genotype_small_n = length(small),genotype_small_development_up_fraction = mean(small >= .5),
    genotype_small_development_down_fraction = mean(small <= -.5))
}

# 13d.4  Resample genomic blocks jointly across every control split
# The original NumPy PCG64 stream supplies only independent uniform integer
# indices. Define block identities, weights and all statistics in R. Save
# the draws to allow exact replay without relying on a cross-language seed.
block_bootstrap <- function(D,G,annotation,source_name,version) {
  chrom <- if ("vM10_chrom" %in% names(annotation)) annotation$vM10_chrom else annotation$chrom
  begin <- if ("vM10_start" %in% names(annotation)) annotation$vM10_start else annotation$start
  key <- paste0(chrom,":",floor(begin/block_bp))
  # The workbook joins include missing coordinates upstream, so the
  # historical integer-valued block index printed with a trailing .0.
  # Keep those labels as well as the underlying integer assignments.
  if (source_name != "salmon_all") key <- paste0(key,".0")
  blocks <- unique(key)
  block_id <- match(key,blocks)
  n_blocks <- length(blocks)
  stream <- np$random$default_rng(seed)
  draws <- matrix(as.integer(reticulate::py_to_r(stream$integers(0L,as.integer(n_blocks),
                                           size = as.integer(n_boot*n_blocks))))+1L,nrow = n_blocks)
  saveRDS(list(gene = annotation$source_gene_label,blocks = blocks,block_id = block_id,draws = draws),
          file.path(out,paste0("development_blocks_",source_name,version,".rds")))
  w <- apply(draws,2,tabulate,nbins = n_blocks)
  n <- tabulate(block_id,nbins = n_blocks)
  total <- drop(crossprod(n,w))
  # One column per split. Compute the five weighted moments from block sums.
  expected <- function(x) {
    sums <- rowsum(x,block_id,reorder = FALSE)
    crossprod(w,sums)/total
  }
  mean_d <- expected(D)
  mean_g <- expected(G)
  covariance <- expected(D*G) - mean_d*mean_g
  var_d <- expected(D^2) - mean_d^2
  var_g <- expected(G^2) - mean_g^2
  data.frame(source = source_name,replicate = seq_len(n_boot)-1L,n_blocks,
             mean_crossfit_pearson = rowMeans(covariance / sqrt(var_d * var_g)),
             mean_crossfit_slope = rowMeans(covariance / var_d))
}

# 13d.5  Enumerate all 35 choices and both historical ID definitions
# Each threshold is defined on the whole control cohort at both ages,
# holding eligibility fixed across partitions. Only the threshold 50 set
# enters the block bootstrap and the gene-by-gene direction recurrence.
splits <- combn(1:7,3,simplify = FALSE)
for (version in c("_updated_symbols","")) {
  labels <- read_sheet(paste0("workbook_gene_label_annotation",version))
  if (version == "") labels <- filter(labels,vM10_n_matches == 1L) else labels <- filter(labels,!is.na(vM10_gene_id))
  labels <- labels %>% filter(!duplicated(vM10_gene_id),!duplicated(vM10_gene_id,fromLast = TRUE),
                              grepl("^chr[0-9]+$",vM10_chrom))
  cohorts <- list(p12_tads = historical_matrices("p12_tads",labels),
                  p12_early_modality = historical_matrices("p12_early_modality",labels),
                  salmon_all = salmon)
  metrics <- details <- bootstrap <- list()
  for (source_name in names(cohorts)) for (minimum in c(10,50,100)) {
    values <- measure(cohorts[[source_name]],minimum)
    full_d <- rowMeans(values$control) - rowMeans(values$early)
    full_g <- rowMeans(values$mutant) - rowMeans(values$control)
    D <- G <- matrix(NA_real_,nrow = length(full_d),ncol = length(splits))
    split_names <- character(length(splits))
    for (i in seq_along(splits)) {
      age_group <- splits[[i]]
      genotype_group <- setdiff(1:7,age_group)
      D[,i] <- rowMeans(values$control[,age_group]) - rowMeans(values$early)
      G[,i] <- rowMeans(values$mutant[,genotype_group] - values$control[,genotype_group])
      split_names[i] <- paste0("dev_ctrl_",paste(age_group,collapse = ","))
    }
    comparisons <- bind_rows(alignment_metrics(full_d,full_g),
                             bind_rows(lapply(seq_along(splits),function(i) alignment_metrics(D[,i],G[,i]))))
    metrics[[length(metrics)+1L]] <- data.frame(source = source_name,min_control_mean = minimum,
      split = c("shared_all_controls",split_names),comparisons)
    if (minimum != 50) next
    print(c(source = source_name,n = length(full_d),naive = comparisons$pearson[1],
            median_distinct = median(comparisons$pearson[-1])))
    bootstrap[[source_name]] <- block_bootstrap(D,G,values$annotation,source_name,version)
    details[[source_name]] <- data.frame(values$annotation,
      adult_vs_early_ctrl_log2_geomean = full_d,adult_mut_vs_ctrl_log2_geomean = full_g,
      source = source_name,crossfit_frac_genotype_up_development_down = rowMeans(G >= .5 & D <= -.5),
      crossfit_frac_genotype_down_development_up = rowMeans(G <= -.5 & D >= .5),
      crossfit_frac_genotype_up_development_up = rowMeans(G >= .5 & D >= .5),
      crossfit_frac_genotype_down_development_down = rowMeans(G <= -.5 & D <= -.5))
  }
  write_results(bind_rows(metrics),"crossfit",version)
  write_results(bind_rows(details),"gene_effects",version)
  write_results(bind_rows(bootstrap),"block_bootstrap",version)
}
