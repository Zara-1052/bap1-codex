# 16_external_rna/section_16o_common_population.R
# Which external responses align with Bap1 on the same genes?
# Unit    A coding gene with all external counts and independent state covariates
# Inputs  14f Bap1 measurements, 15c state reference, 16j labels, 16k effects
# Outputs 16_external_rna/stages/*/full_*_joint_gene_effects.tsv.gz, partial
#         correlations, regression coefficients, held-out predictions and splits
# From research/R in mariner_env run   Rscript 16_external_rna/section_16o_common_population.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/stages"
seed <- 56481L
responses <- filter(bap1_genes(),baseline >= 10)
normal <- normal_genes()
primary <- c("etv1","top1_2b","brd4")
tests <- data.frame(stage = c(rep("fans_confirmed",3),"TRAP_KD"),
                    measure = c("exon","body","introns","exon"))

# 16o.1  Compare a common population before interpreting relative strengths
# Requiring expression in the Brd4 TRAP controls can change the genes in an
# Etv1 versus Top1/Top2b comparison. Keep the earlier FANS-only panel too.
common_population <- function(measure,panels) {
  data <- responses
  for (panel in panels) {
    fit <- public_matrix(measure,panel)
    selected <- select(fit,gid,logFC,control_CPM,FDR)
    names(selected)[-1] <- c(panel,paste0(panel,"_baseline"),paste0(panel,"_q"))
    data <- left_join(data,selected,by = "gid",relationship = "many-to-one")
  }
  linked <- left_join(data,normal,by = "gid",relationship = "many-to-one")
  starting <- linked[paste0(panels,"_baseline")]
  measured <- rowSums(starting >= 1,na.rm = TRUE) == length(panels)
  known <- complete.cases(linked[c(panels,normal_terms,specificity_terms)])
  audit <- data.frame(linked[c("stage","gid")],starting,measured,known,included = measured & known)
  retained <- linked[audit$included, ] %>% arrange(match(stage,rna_ages))
  list(genes = retained,eligibility = audit)
}
example <- common_population("exon",primary)
print(count(example$eligibility,stage,measured,known))
adult <- filter(example$genes,stage == "adult")
print(filter(adult,symbol %in% c("Etv1","Brd4","Top1","Top2b","Bap1")) %>%
        select(gid,symbol,bap1,all_of(primary),all_of(normal_terms)))

# 16o.2  Separate starting abundance and normal-state covariation
# A comparison uses the same adjustment for the Bap1 response and all
# external effects. The interval resamples 5 Mb blocks, holding the fitted
# adjustments fixed. Each draw enters both correlations.
compare_panels <- function(frame,panels,stream) {
  base <- baseline_design(frame,paste0(panels,"_baseline"))
  adjusted <- cbind(base,as.matrix(frame[c(normal_terms,specificity_terms)]))
  if ("normalTRAP" %in% names(frame)) {
    base <- cbind(base,normalTRAP_baseline = log2(frame$normalTRAP_baseline+1))
    adjusted <- cbind(base,as.matrix(frame[c(normal_terms,"normalTRAP",specificity_terms)]))
  }
  designs <- list(base = base,normal_specificity = adjusted)
  pairs <- combn(panels,2,simplify = FALSE)
  differences <- records <- list()
  for (model in names(designs)) {
    values <- adjust_changes(frame,c("bap1",panels),designs[[model]])
    for (pair in pairs) {
      a <- values[[pair[1]]]
      b <- values[[pair[2]]]
      r1 <- cor(values$bap1,a)
      r2 <- cor(values$bap1,b)
      interval <- correlation_difference(values,values$bap1,a,b,stream)
      header <- data.frame(model,pair = paste(pair,collapse = "_minus_"))
      differences[[length(differences)+1L]] <- data.frame(header,n = nrow(values),pearson_first = r1,
        pearson_second = r2,difference = r1-r2,ci_low = interval$interval[1],ci_high = interval$interval[2])
      records[[length(records)+1L]] <- data.frame(header,interval$record)
    }
  }
  # Retain joint coefficients and the residuals from the adjusted model
  # as separate quantities. Only the residuals define library scores.
  all_terms <- cbind(adjusted,as.matrix(frame[panels]))
  fit <- block_lm(frame$bap1,all_terms,frame$block)
  coefficients <- fit$terms[panels, ] %>% transmute(panel = term,n = nrow(frame),beta = estimate,
                                                     ci_low = low,ci_high = high)
  list(designs = designs,partial = bind_rows(differences),records = bind_rows(records),
       residual = values,coefficients = coefficients)
}

# 16o.3  Predict each gene with its entire chromosome held out
# R² uses the same Bap1 values and denominator across candidate models.
# The covariate bins are defined on the common population as in the source.
predict_panels <- function(frame,panels,designs) {
  base <- designs$base
  adjusted <- designs$normal_specificity
  models <- list(baseline = base,normal_specificity = adjusted)
  for (panel in panels) {
    x <- as.matrix(frame[panel])
    models[[paste0("base_plus_",panel)]] <- cbind(base,x)
    models[[paste0("adjusted_plus_",panel)]] <- cbind(adjusted,x)
  }
  models$adjusted_plus_all <- cbind(adjusted,as.matrix(frame[panels]))
  for (panel in panels) {
    others <- setdiff(panels,panel)
    models[[paste0("adjusted_without_",panel)]] <- cbind(adjusted,as.matrix(frame[others]))
  }
  values <- select(frame,gid,chrom,bap1)
  estimates <- list()
  for (model in names(models)) {
    result <- predict_chromosomes(models[[model]],frame$bap1,frame$chrom)
    values[[model]] <- result$prediction
    estimates[[model]] <- data.frame(model,n = nrow(frame),heldout_r2 = result$r2,
                                     heldout_pearson = result$pearson)
  }
  list(summary = bind_rows(estimates),values = values)
}

# 16o.4  Retain split-half assignments for the separate reliability test
# The source used the same generator after all paired block resampling.
# Export physical library IDs. Only the permutation is generated by NumPy.
assign_halves <- function(members,panels,stream) {
  assignments <- list()
  shuffle <- function(ids) ids[as.integer(reticulate::py_to_r(stream$permutation(length(ids))))+1L]
  for (panel in panels) {
    group <- filter(members,contrast == panel)
    control <- group$run_accession[group$condition == "control"]
    kd <- group$run_accession[group$condition == "perturbed"]
    for (strategy in c("natural_half","equal3_per_condition")) {
      if (min(length(control),length(kd)) < if (strategy == "natural_half") 4L else 6L) next
      split_group <- function(ids) {
        ids <- shuffle(ids)
        half <- if (strategy == "natural_half") floor(length(ids)/2) else 3L
        use <- if (strategy == "natural_half") length(ids) else 6L
        c(paste(ids[seq_len(half)],collapse = ";"),paste(ids[(half+1L):use],collapse = ";"))
      }
      for (iteration in 0:99) {
        ctrl <- split_group(control)
        treatment <- split_group(kd)
        assignments[[length(assignments)+1L]] <- data.frame(panel,strategy,iteration,
          ctrl_1 = ctrl[1],ctrl_2 = ctrl[2],kd_1 = treatment[1],kd_2 = treatment[2])
      }
    }
  }
  bind_rows(assignments)
}

# 16o.5  Whole bodies and filtered introns are FANS-only measurements
# A separate exon model includes Brd4. Only the all-length residuals go
# into library signatures. The long-only sensitivity has its own design.
for (i in seq_len(nrow(tests))) {
  phase <- tests$stage[i]
  measure <- tests$measure[i]
  panels <- if (phase == "TRAP_KD") primary else primary[1:2]
  cohort <- if (phase == "TRAP_KD") example else common_population(measure,panels)
  cat(phase,measure,"\n")
  print(count(cohort$genes,stage))
  stream <- pcg64(seed)
  partial <- records <- prediction <- values <- coefficients <- residual <- matrices <- list()
  for (age in rna_ages) for (span in c("all",">=100kb")) {
    genes <- filter(cohort$genes,stage == age,span == "all" | length >= 100000L)
    if (nrow(genes) < 20L) next
    model <- compare_panels(genes,panels,stream)
    heldout <- predict_panels(genes,panels,model$designs)
    header <- data.frame(stage = age,length_group = span)
    key <- paste(age,span)
    partial[[key]] <- data.frame(header,model$partial)
    records[[key]] <- data.frame(header,model$records)
    prediction[[key]] <- data.frame(header,heldout$summary)
    values[[key]] <- data.frame(header,heldout$values)
    matrices[[key]] <- c(list(gid = genes$gid),model$designs)
    if (span == "all") {
      coefficients[[age]] <- data.frame(stage = age,model$coefficients)
      residual[[age]] <- data.frame(model$residual,stage = age)
    }
    cat(age,span,nrow(genes),"genes\n")
  }
  meta <- read.delim(file.path(out,phase,"public_contrast_membership.tsv"))
  split <- assign_halves(meta,panels,stream)
  prefix <- file.path(out,phase,paste0("full_",measure,"_"))
  save <- function(x,label,large = FALSE) {
    path <- paste0(prefix,label,if (large) ".tsv.gz" else ".tsv")
    readr::write_tsv(x,path,na = "",num_threads = 1)
    cat(path,nrow(x),"rows\n")
  }
  save(cohort$genes,"joint_gene_effects",TRUE)
  save(cohort$eligibility,"joint_eligibility",TRUE)
  save(bind_rows(partial),"partial_correlations")
  save(bind_rows(records),"partial_draws")
  save(bind_rows(prediction),"heldout_prediction")
  save(bind_rows(values),"heldout_by_gene",TRUE)
  save(bind_rows(coefficients),"regression_coefficients")
  save(bind_rows(residual),"residual_weights",TRUE)
  save(split,"split_assignments")
  saveRDS(matrices,paste0(prefix,"designs.rds"))
}
