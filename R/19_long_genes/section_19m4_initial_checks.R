# 19_long_genes/section_19m4_initial_checks.R
# Historical checks. Why did the comparison of intronic and spliced RNA stop twice?
# Unit    One gene and junction field, then an assay × support × chromosome omission
# Inputs  17f gene-level junction counts, 19m repeated measurements and 19m2 retained rows
# Outputs 19_long_genes/tables/{junction_subset_fields,initial_variance_checks,variance_support}.tsv
# From research/R in mariner_env run   Rscript 19_long_genes/section_19m4_initial_checks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("19_long_genes/component_statistics.R")
tables <- "19_long_genes/tables"
genes <- readRDS(file.path(tables,"component_genes_unrounded.rds"))
measurement <- readRDS(file.path(tables,"component_inputs.rds"))
junctions <- read.delim("17_introns/tables/junction_counts.tsv.gz")
included <- read.delim(file.path(tables,"component_eligibility.tsv.gz"))
fits <- read.delim(file.path(tables,"component_support.tsv"))

# 19m4.1  Compare counts without testing the group names
# Any splice junction present in every annotated isoform must also be
# present in the union. The original comparison included the text column
# containing "all" or "universal". That alphabetical test fails for every gene.
by_gene <- function(choice) {
  d <- junctions[junctions$rule==choice,]
  j <- match(genes$gene_id,d$gene_id)
  stopifnot(!anyDuplicated(d$gene_id),!anyNA(j))
  d[j,]
}
all_gaps <- by_gene("all")
common_gaps <- by_gene("universal")
stopifnot(identical(all_gaps$gene_id,common_gaps$gene_id))
fields <- setdiff(names(all_gaps),"gene_id")
subset_test <- bind_rows(lapply(fields,function(field) {
  a <- all_gaps[[field]]
  u <- common_gaps[[field]]
  test <- a>=u
  data.frame(field,n=length(a),numeric_field=is.numeric(a),failed=sum(!test),
       first_failure=if (all(test)) NA_character_ else genes$gene_id[which(!test)[1]])
}))
print(subset_test)
stopifnot(all(subset_test$failed[subset_test$numeric_field]==0L))
write_precise(subset_test,file.path(tables,"junction_subset_fields.tsv"))

# 19m4.2  Check two algebraic forms of the repeated signal
# The direct estimate is the mean covariance over distinct pairs of
# libraries. An independent expression subtracts within-gene noise
# from the variance of the gene means. Both terms must use G−1 when
# there are G genes. The earlier check averaged that noise over G.
# Only the checking expression changed in the subsequent analysis.
compare_variances <- function(response) {
  v <- cov(response)
  direct <- mean(v[upper.tri(v)])
  centered <- sweep(response,2,colMeans(response),"-")
  genes_n <- nrow(centered)
  pairs <- ncol(centered)
  between <- var(rowMeans(centered))
  noise <- sum(matrixStats::rowVars(centered))/pairs
  earlier <- between-noise/genes_n
  revised <- between-noise/(genes_n-1L)
  data.frame(genes_n,pairs,direct,between,noise,earlier,revised,
      absolute=abs(earlier-direct),relative=abs((earlier-direct)/earlier),
      failed=abs(earlier-direct)>1e-11+1e-7*abs(earlier),
      corrected_gap=abs(revised-direct))
}
outside <- genes$panel=="other" & genes$measured_all
first <- compare_variances(measurement$response$intron[outside,])
print(first)

# 19m4.3  Test the corrected identity on every fitted gene population
# Residualization must be refitted after excluding a chromosome. Keep
# the four original covariate choices and the assay replacements used
# for the unclipped-intron and all-isoform junction sensitivities.
adjustments <- list(none=character(),abundance=basic,normal=c(basic,external),
                    average_state=c(basic,external,extra))
assays <- c(rna_sources,"share","total")
inspect_model <- function(specification,read_cut,control) {
  members <- included[included$specification==specification & included$read_cut==read_cut &
                      included$control==control,]
  stopifnot(identical(members$gid,genes$gid))
  keys <- assays
  if (specification=="universal") keys[2] <- "universal"
  if (specification=="plain") keys[1] <- "plain"
  covariates <- as.matrix(genes[adjustments[[control]]])
  by_chromosome <- list()
  for (omitted in c("none",paste0("chr",1:19))) {
    keep <- members$keep & genes$chrom!=omitted
    design <- covariates[keep,,drop=FALSE]
    estimates <- lapply(keys,function(key) {
      response <- measurement$response[[key]][keep,,drop=FALSE]
      compare_variances(component_residuals(response,design))
    })
    by_chromosome[[omitted]] <- data.frame(specification,read_cut,control,omitted,
                                         assay=assays,measurement=keys,bind_rows(estimates))
  }
  bind_rows(by_chromosome)
}
models <- Map(inspect_model,fits$specification,fits$read_cut,fits$control)
diagnostic <- bind_rows(models)
stopifnot(all(diagnostic$corrected_gap<1e-11))
support <- diagnostic %>% group_by(specification,read_cut,control) %>%
  summarise(checks=n(),earlier_failures=sum(failed),max_earlier_gap=max(absolute),
            max_revised_gap=max(corrected_gap),.groups="drop")
print(support)
write_precise(diagnostic,file.path(tables,"initial_variance_checks.tsv"))
write_precise(support,file.path(tables,"variance_support.tsv"))
cat("Saved the two earlier checks and their replacements in",tables,"\n")
