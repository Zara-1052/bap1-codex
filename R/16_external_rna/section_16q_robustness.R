# 16_external_rna/section_16q_robustness.R
# Do apparent similarities depend on the original published genes or developmental signal?
# Unit    One gene in an explicit sensitivity population, then its contribution to a library score
# Inputs  16o joint genes, 14b verified membership, 16b overlap flags,
#         16h normal CD1 day 8 vs 4 pooled ratio, and 16p library inputs
# Outputs 16_external_rna/stages/*/raw_*_robust_* and TRAP_KD/core_pooled_normal_*
# From research/R in mariner_env run   Rscript 16_external_rna/section_16q_robustness.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
source("16_external_rna/external_scores.R")
out <- "16_external_rna/stages"
seed <- 54537L
tests <- data.frame(stage = c(rep("fans_confirmed",3),"TRAP_KD","TRAP_KD"),
  measure = c("exon","body","introns","exon","exon"),pooled = c(FALSE,FALSE,FALSE,FALSE,TRUE))
selected <- unique(read.delim("14_perturbations/tables/published_gene_sets_verified.tsv")$gid)
normal_trap <- data.table::fread("16_external_rna/tables/coverage_trap_normal_d8_vs_d4.tsv.gz",
                                data.table = FALSE,nThread = 1) %>%
  transmute(gid = gene_id_unversioned,normalTRAP_baseline = ctrl_exon_union,
            normalTRAP_exon = lfc_exon_union_pc1_median_centered)
laboratory <- lapply(setNames(rna_ages,rna_ages),rna_libraries)

# 16q.1  Separate gene selection from adjustment for state
# The common Bap1 and knockdown measurements remain unchanged. Remove
# every gene selected in any verified panel, then restrict further to
# unambiguous loci. Refit covariates within each selected population.
joint <- function(phase,measure,pooled) {
  file <- file.path(out,phase,paste0("full_",measure,"_joint_gene_effects.tsv.gz"))
  data <- data.table::fread(file,data.table = FALSE,nThread = 1,na.strings = c("","NA")) %>%
    left_join(overlap_flags(),by = "gid",relationship = "many-to-one") %>%
    mutate(in_published_panel = gid %in% selected)
  if (pooled) {
    data <- data %>% inner_join(normal_trap,by = "gid",relationship = "many-to-one") %>%
      filter(normalTRAP_baseline >= 1,is.finite(normalTRAP_exon))
  }
  data
}
example <- joint("TRAP_KD","exon",FALSE)
print(count(example,stage,in_published_panel,overlap_other_gene))

# 16q.2  Use common resamples for all panels and differences
# Each draw resamples whole genomic blocks, with replacement, in their
# order of first appearance. Winsorization truncates tails independently
# at the 1st and 99th percentiles, after covariate adjustment.
panel_intervals <- function(values,panels,stream) {
  draws <- block_draws(values$gid,values$block,stream)
  point <- vapply(panels,function(panel) cor(values$bap1,values[[panel]]),numeric(1))
  sampled <- vapply(panels,function(panel) {
    correlation_draws(values$bap1,values[[panel]],draws)$r
  },numeric(1000L))
  summarize <- function(label,r,samples) {
    ci <- interval95(samples)
    data.frame(panel = label,pearson = unname(r),lo = ci[1],hi = ci[2])
  }
  single <- lapply(panels,function(panel) summarize(panel,point[panel],sampled[,panel]))
  pairs <- lapply(combn(panels,2,simplify = FALSE),function(pair) {
    a <- pair[1]
    b <- pair[2]
    summarize(paste(a,b,sep = "_minus_"),point[a]-point[b],sampled[,a]-sampled[,b])
  })
  list(estimates = bind_rows(single,pairs),record = draws$record)
}
winsorize <- function(x) {
  cutoffs <- quantile(x,c(.01,.99),type = 7)
  pmin(pmax(x,cutoffs[1]),cutoffs[2])
}

# 16q.3  Does one panel improve out-of-chromosome prediction?
# Keep the control-baseline design common to the two normal-state models.
# The second model also includes the pooled normal TRAP response. This
# estimate cannot identify uncertainty among individual normal libraries.
test_context <- function(frame,design,panels,pooled) {
  models <- list(context = design)
  for (panel in panels) models[[paste0("context_plus_",panel)]] <- cbind(design,as.matrix(frame[panel]))
  bind_rows(lapply(names(models),function(model) {
    heldout <- predict_chromosomes(models[[model]],frame$bap1,frame$chrom)
    if (pooled) data.frame(fit = model,n = nrow(frame),heldout_r2 = heldout$r2)
    else data.frame(model,n = nrow(frame),heldout_r2 = heldout$r2,heldout_pearson = heldout$pearson)
  }))
}

# 16q.4  Recompute the two directions of library scoring after restriction
evaluate_population <- function(frame,panels,age,population,pooled,stream,external) {
  baselines <- paste0(panels,"_baseline")
  if (pooled) baselines <- c(baselines,"normalTRAP_baseline")
  base <- baseline_design(frame,baselines)
  ordinary <- cbind(base,as.matrix(frame[c(normal_terms,specificity_terms)]))
  designs <- list(normal_specificity = ordinary)
  if (pooled) designs$plus_pooled_normal_TRAP <- cbind(ordinary,normalTRAP_exon = frame$normalTRAP_exon)
  output <- list()
  for (model in names(designs)) {
    design <- designs[[model]]
    residual <- adjust_changes(frame,c("bap1",panels),design)
    header <- data.frame(stage = age,population)
    if (pooled) header$model <- model
    comparison <- panel_intervals(residual,panels,stream)
    result <- list(correlations = data.frame(header,n = nrow(frame),comparison$estimates),
                   draws = data.frame(header,comparison$record))
    if (!pooled && population == "all") {
      clipped <- residual
      for (key in c("bap1",panels)) clipped[[key]] <- winsorize(residual[[key]])
      tails <- panel_intervals(clipped,panels,stream)
      result$correlations <- bind_rows(result$correlations,data.frame(stage = age,population = "all_winsorized",
                                             n = nrow(frame),tails$estimates))
      result$draws <- bind_rows(result$draws,data.frame(stage = age,population = "all_winsorized",tails$record))
    }
    if (population %in% c("all","outside_selected")) {
      result$prediction <- data.frame(header,test_context(frame,design,panels,pooled))
      scores <- reciprocal_scores(residual,age,panels,external,laboratory[[age]])
      for (field in names(scores)) {
        rows <- scores[[field]]
        rows$population <- population
        if (pooled) rows$model <- model
        result[[field]] <- rows
      }
    }
    output[[model]] <- result
  }
  output
}

# 16q.5  The earlier FANS test and the three-perturbation exon test differ
# in their eligible genes. Write each set of sensitivities to its own stage.
for (i in seq_len(nrow(tests))) {
  phase <- tests$stage[i]
  measure <- tests$measure[i]
  pooled <- tests$pooled[i]
  data <- joint(phase,measure,pooled)
  panels <- intersect(rna_panels,names(data))
  public <- public_libraries(measure,panels,phase)
  stream <- pcg64(seed)
  results <- list()
  for (age in rna_ages) {
    all <- filter(data,stage == age)
    outside <- filter(all,!in_published_panel)
    populations <- list(all = all,outside_selected = outside)
    if (!pooled) populations$outside_selected_nonoverlap <- filter(outside,!overlap_other_gene)
    populations$long_genes <- filter(all,length >= 100000)
    for (population in names(populations)) {
      additional <- evaluate_population(populations[[population]],panels,age,population,pooled,stream,public)
      results <- c(results,unname(additional))
    }
    cat(format(Sys.time(),tz = "UTC"),phase,measure,"pooled adjustment",pooled,age,nrow(outside),"outside panels\n")
  }
  prefix <- if (pooled) "core_pooled_normal_" else paste0("raw_",measure,"_robust_")
  for (field in c("correlations","prediction","draws","bap1_library","external_library","external_direct","individual")) {
    rows <- bind_rows(lapply(results,"[[",field))
    if (field %in% c("bap1_library","external_library","external_direct","individual")) {
      ordering <- c("population",if (pooled) "model","stage")
      # Keep the source sequence of adjusted models in each population.
      rows <- rows[do.call(order,lapply(rows[ordering],function(x) match(x,unique(x)))), ]
    }
    path <- file.path(out,phase,paste0(prefix,field,".tsv"))
    readr::write_tsv(rows,path,na = "",num_threads = 1)
    cat(path,nrow(rows),"rows\n")
  }
}
