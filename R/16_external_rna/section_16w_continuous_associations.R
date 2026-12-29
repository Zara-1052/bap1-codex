# 16_external_rna/section_16w_continuous_associations.R
# What chromatin or DNA changes track the continuous external RNA response?
# Unit    A common gene in two age groups, or one Bap1 biological library
# Inputs  16v pooled and count-based common genes and 19e laboratory assays
# Outputs 16_external_rna/tables/continuous_chromatin_{correlations,weights,
#         library_signatures,library_signature_models,chromosome_draws}*
# From research/R in mariner_env run   Rscript 16_external_rna/section_16w_continuous_associations.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/continuous_design.R")
source("16_external_rna/block_sampling.R")
source("19_long_genes/assays.R")
out <- "16_external_rna/tables"
parent <- read_long("19_long_genes/tables/lab100_genes.tsv.gz")
assays <- readRDS("19_long_genes/tables/lab100_profiles.rds")
seed <- 256019L
replicates <- 2000L
ages <- c("early","adult")
for (age in ages) for (metric in outcomes) {
  key <- paste(age,metric,sep = "_")
  old <- parent[[paste0(key,"_diff")]]
  new <- assays[[key]]$change
  stopifnot(all(is.finite(old) == is.finite(new)),max(abs(old-new),na.rm = TRUE) < 1e-7)
}

# 16w.1  Score each Bap1 library from the external RNA residual
# Center within the measured genes. Give each signature absolute mass one.
# A difference uses the same genes, measured in the same physical sample.
# Early and adult cohorts are distinct for the age interaction.
score_libraries <- function(genes,effects) {
  index <- match(genes$gid,parent$gid)
  centered <- sweep(effects,2,colMeans(effects),"-")
  weights <- sweep(centered,2,colSums(abs(centered)),"/")
  stopifnot(max(abs(colSums(weights))) < 1e-8,all(abs(colSums(abs(weights))-1) < 1e-8))
  weights <- with_differences(weights)
  results <- rows <- interactions <- list()
  for (age in ages) for (metric in outcomes) {
    a <- assays[[paste(age,metric,sep = "_")]]
    stopifnot(all(a$valid[index]))
    scores <- crossprod(a$x[index, ,drop = FALSE],weights)
    for (name in colnames(weights)) {
      y <- scores[,name]
      estimated <- estimate_score(a,y)
      stopifnot(abs(sum(weights[,name]*a$change[index])-estimated$estimate) < 1e-8)
      header <- data.frame(age,outcome = metric,external = name,n = nrow(genes),units = a$units,stage = a$stage)
      results[[length(results)+1L]] <- data.frame(header,estimated)
      rows[[length(rows)+1L]] <- data.frame(header,sample = a$labels,genotype = as.integer(a$mutant),score = unname(y))
      interactions[[paste(metric,name)]][[age]] <- estimated
    }
  }
  for (metric in outcomes) for (name in colnames(weights)) {
    fitted <- interactions[[paste(metric,name)]]
    interaction <- difference_across_ages(fitted$early,fitted$adult)
    units <- assays[[paste0("adult_",metric)]]$units
    results[[length(results)+1L]] <- data.frame(age = "adult_minus_early",outcome = metric,external = name,
          n = nrow(genes),units,stage = "age_interaction",interaction)
  }
  list(models = bind_rows(results),libraries = bind_rows(rows))
}

# 16w.2  Compare both ages on the very same chromosome draws
# Run three adjustment models separately. When removing the Bap1 RNA
# effect itself, omit the exon measurement from the reported comparisons.
associate <- function(genes,effects,adjustment,stream) {
  draws <- block_draws(genes$gid,genes$chrom,stream,sorted = TRUE,n = replicates)
  use <- if (adjustment == "plus_Bap1_RNA") setdiff(outcomes,"exons") else outcomes
  rows <- previous <- list()
  for (age in ages) {
    changes <- as.matrix(genes[paste(age,outcomes,"diff",sep = "_")])
    colnames(changes) <- outcomes
    values <- cbind(effects,changes)
    if (adjustment != "unadjusted") {
      fields <- context
      if (adjustment == "plus_Bap1_RNA") fields <- c(fields,if (age == "adult") "adult_RNA" else "p12_RNA")
      values <- remove_context(values,genes[fields])
    }
    for (metric in use) {
      observed <- with_differences(cor(values[,metric],values[,panels]))
      sampled <- with_differences(vapply(panels,function(name) {
        correlation_draws(values[,metric],values[,name],draws)$r
      },numeric(replicates)))
      ci <- apply(sampled,2,function(x) interval95(x[is.finite(x)]))
      rows[[length(rows)+1L]] <- data.frame(adjustment,age,outcome = metric,external = colnames(observed),
        n = nrow(genes),pearson = as.numeric(observed),lo = ci[1, ],hi = ci[2, ],row.names = NULL)
      previous[[age]][[metric]] <- list(observed = observed,sampled = sampled)
    }
  }
  for (metric in use) {
    early <- previous$early[[metric]]
    adult <- previous$adult[[metric]]
    delta <- adult$observed-early$observed
    ci <- apply(adult$sampled-early$sampled,2,function(x) interval95(x[is.finite(x)]))
    rows[[length(rows)+1L]] <- data.frame(adjustment,age = "adult_minus_early",outcome = metric,
      external = colnames(delta),n = nrow(genes),pearson = as.numeric(delta),lo = ci[1, ],hi = ci[2, ],row.names = NULL)
  }
  list(estimates = bind_rows(rows),record = data.frame(adjustment,draws$record))
}

# 16w.3  Begin with pooled exons. Then change FANS alone to whole bodies
# and repeat on the more restrictive population with individual RNA fits.
# Excluding published genes changes both the residualization and the score.
for (raw in c(FALSE,TRUE)) {
  suffix <- if (raw) "_raw" else ""
  stream <- pcg64(seed)
  common <- read_long(file.path(out,paste0("continuous_chromatin_common",suffix,".tsv.gz")))
  populations <- list(all = common,outside_selected = filter(common,!selected))
  features <- c("exons","FANS_body",if (raw) c("pooled_exons","pooled_FANS_body"))
  weights <- models <- individual <- associations <- audit <- list()
  for (population in names(populations)) {
    genes <- populations[[population]]
    for (feature in features) {
      header <- data.frame(population,feature)
      effects <- extract_effects(genes,feature)
      adjusted <- remove_context(effects,genes[context])
      weights[[length(weights)+1L]] <- data.frame(adjusted,gid = genes$gid,header,row.names = NULL)
      fits <- score_libraries(genes,adjusted)
      models[[length(models)+1L]] <- data.frame(header,fits$models)
      individual[[length(individual)+1L]] <- data.frame(header,fits$libraries)
      for (model in c("unadjusted","independent_context","plus_Bap1_RNA")) {
        result <- associate(genes,effects,model,stream)
        associations[[length(associations)+1L]] <- data.frame(header,result$estimates)
        audit[[length(audit)+1L]] <- data.frame(header,result$record)
      }
      cat(suffix,population,feature,nrow(genes),"genes\n")
    }
  }
  save <- function(rows,name,large = FALSE) {
    path <- file.path(out,paste0("continuous_chromatin_",name,suffix,if (large) ".tsv.gz" else ".tsv"))
    data <- bind_rows(rows)
    readr::write_tsv(data,path,na = "",num_threads = 1)
    cat(path,nrow(data),"rows\n")
  }
  save(weights,"weights",TRUE)
  save(models,"library_signature_models")
  save(individual,"library_signatures",TRUE)
  save(associations,"correlations")
  save(audit,"chromosome_draws")
}
