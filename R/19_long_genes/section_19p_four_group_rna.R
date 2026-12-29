# 19_long_genes/section_19p_four_group_rna.R
# Do genes with discordant H3K27me1 and H3K36me2 changes show a stronger adult RNA contrast?
# Unit    A weighted score per biological library, conditional on a separate 760-gene panel
# Inputs  10a,d normalized counts, 29m1 gene assignments and four-group weights
# Outputs 19_long_genes/four_group/{four_rna_L1,four_rna_check,library_scores,gene_weights}.tsv and designs.rds
# From research/R in mariner_env run   Rscript 19_long_genes/section_19p_four_group_rna.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
out <- Sys.getenv("RNA_FOUR_OUTPUT","19_long_genes/four_group")
dir.create(out,recursive = TRUE,showWarnings = FALSE)
weight_file <- Sys.getenv("RNA_FOUR_WEIGHTS","../investigations/four_dna/results/genes_original_weights.parquet")
key_file <- Sys.getenv("RNA_FOUR_KEYS","29_polycomb/tables/methyl/methyl_keys_genes.tsv")
models <- Sys.getenv("RNA_MODEL_DIR","10_rna/tables")
meta <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
counts <- read.delim(file.path(models,"salmon_joint_unadjusted_normalized_counts.tsv"),check.names = FALSE)
keys <- read.delim(key_file)
weights <- if (endsWith(weight_file,".rds")) as.data.frame(readRDS(weight_file)) else read_parquet(weight_file)
arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
contrasts <- c(arms,"discordant","concordant")

# 19p.1  Join each landmark to its versioned M10 gene
# This panel was selected at H2AK119ub gains. It is separate from the
# length-restricted genes used earlier in the chapter. A gene can receive
# positive weight in more than one arm across the 288 library assignments.
chosen <- weights %>% filter(train == 1,policy == "all")
unmapped <- anti_join(chosen,keys,by = "landmark")
linked <- chosen %>% inner_join(select(keys,landmark,id10,gene),by = "landmark",relationship = "one-to-one")
missing <- anti_join(linked,counts,by = c("id10" = "gene_id"))
genes <- semi_join(linked,counts,by = c("id10" = "gene_id"))
cat(nrow(unmapped),"unmatched landmarks and",nrow(missing),"missing count rows\n")
if (nrow(missing)) print(head(missing))
stopifnot(!anyDuplicated(genes$id10),!anyDuplicated(counts$gene_id),all(genes$rotations == 288))
readr::write_tsv(genes,file.path(out,"gene_weights.tsv"),num_threads = 1)

# 19p.2  Hold adult pairs 3, 5, 6 and 7 out of the control baseline
# P50 males numbered 6 and 7 share an age, sex and date stratum.
# Keep the unmatched P11 female in her original stratum in the early fit.
meta <- meta[match(names(counts)[-1],meta$accession), ]
stopifnot(!anyNA(meta$accession),!anyDuplicated(meta$accession))
meta <- meta %>% mutate(number = as.integer(sub("^.*([0-9])$","\\1",public_name)),
  stratum = paste(age_days,sex,collection_date,sep = "_"),
  training_control = stage == "adult" & number %in% c(1,2,4) & condition == "ctrl",
  held = stage == "adult" & number %in% c(3,5,6,7))
stopifnot(!any(meta$held & meta$training_control))
print(meta[meta$training_control | meta$held,c("public_name","stratum","training_control","held")])

# 19p.3  Normalize within each arm, then score each library
# M denotes H3K27me1 and K denotes H3K36me2. High and low refer to
# the relative sizes of mutant changes. High can include smaller losses.
scores <- function(panel) {
  ordered <- counts[match(panel$id10,counts$gene_id),meta$accession]
  expression <- log2(as.matrix(ordered)+.5)
  w <- as.matrix(panel[arms])
  stopifnot(all(is.finite(expression)),all(w >= 0),all(colSums(w) > 0))
  w <- sweep(w,2L,colSums(w),"/")
  arm <- as.data.frame(crossprod(expression,w))
  data.frame(meta,arm,discordant = arm$lowM_highK-arm$highM_lowK,concordant = arm$highM_highK-arm$lowM_lowK)
}
library_scores <- scores(genes)
readr::write_tsv(library_scores,file.path(out,"library_scores.tsv"),num_threads = 1)
assignments <- list(adult_held_3567 = meta$held,adult_all_7 = meta$stage == "adult",
  adult_training_124 = meta$stage == "adult" & meta$number %in% c(1,2,4),P11_P12_all = meta$stage == "p12")

# 19p.4  Compare genotype within each observed age, sex and collection stratum
# Estimate the adjusted coefficient with a common intercept and k−1
# indicators. The confidence interval uses the residual degrees of freedom.
fits <- designs <- list()
for (name in names(assignments)) {
  d <- library_scores[assignments[[name]], ]
  d$mut <- as.integer(d$condition == "mut")
  design <- model.matrix(~mut+stratum,d)
  rownames(design) <- d$public_name
  designs[[name]] <- design
  fit <- lm.fit(design,as.matrix(d[contrasts]))
  stopifnot(fit$rank == ncol(design))
  df <- fit$df.residual
  residual_sd <- sqrt(colSums(fit$residuals^2)/df)
  se <- residual_sd*sqrt(solve(crossprod(design))["mut","mut"])
  estimate <- fit$coefficients["mut", ]
  half <- qt(.975,df)*se
  fits[[name]] <- data.frame(set = name,contrast = contrasts,estimate,lo = estimate-half,hi = estimate+half,
                             df,n = nrow(d),row.names = NULL)
}
effects <- bind_rows(fits)
print(filter(effects,contrast == "discordant"))
readr::write_tsv(effects,file.path(out,"four_rna_L1.tsv"),num_threads = 1)

# 19p.5  Recover the weights independently from 29m1
# Fit a second parameterization with one intercept per stratum. In adults,
# also take the plain mean difference between the four held-out pairs.
# Agreement is an arithmetic check on the same animals.
by_key <- filter(keys,in_760 == 1)
stopifnot(setequal(by_key$landmark,genes$landmark),all(by_key$id10 %in% counts$gene_id))
other <- genes[match(by_key$landmark,genes$landmark), ]
stopifnot(identical(by_key$id10,other$id10))
# The earlier verifier used a decimal reader that can differ by a few
# last bits. Measure both imports explicitly at the same landmark IDs.
pd <- reticulate::import("pandas",convert = FALSE)
original_keys <- reticulate::py_to_r(pd$read_table(key_file))
original_keys <- original_keys[match(by_key$landmark,original_keys$landmark), ]
stopifnot(identical(original_keys$id10,by_key$id10))
gaps <- data.frame(landmark = by_key$landmark,id10 = by_key$id10,by_key[arms]-other[arms])
original_gap <- original_keys[arms]-other[arms]
gaps[paste0("historical_",arms)] <- original_gap
cat("Maximum weight difference with R",max(abs(as.matrix(gaps[arms]))),
    "and historical decimal reader",max(abs(as.matrix(original_gap))),"\n")
readr::write_tsv(gaps,file.path(out,"weight_differences.tsv"),num_threads = 1)
second <- scores(original_keys)
refit <- function(mask) {
  d <- second[mask, ]
  labels <- sort(unique(d$stratum),method = "radix")
  z <- vapply(labels,function(level) as.numeric(d$stratum == level),numeric(nrow(d)))
  design <- cbind(mut = as.integer(d$condition == "mut"),z)
  rownames(design) <- d$public_name
  beta <- qr.solve(design,as.matrix(d[contrasts]))
  list(beta = beta[1, ],df = nrow(d)-qr(design)$rank,design = design)
}
adult <- refit(meta$held)
early <- refit(meta$stage == "p12")
matched <- function(tag) {
  rows <- match(paste0("RNAseqLate",tag,c(3,5,6,7)),second$public_name)
  as.matrix(second[rows,contrasts])
}
pair_mean <- colMeans(matched("Mut")-matched("Ctrl"))
comparison <- data.frame(contrast = contrasts,adult_held = adult$beta,adult_df = adult$df,
   adult_pair_mean = pair_mean,P11_P12 = early$beta,early_df = early$df,
   adult_minus_early = adult$beta-early$beta,row.names = NULL)
stopifnot(max(abs(comparison$adult_held-pair_mean)) < 1e-12)
print(comparison)
saveRDS(c(designs,list(held_check = adult$design,early_check = early$design)),file.path(out,"designs.rds"))
readr::write_tsv(comparison,file.path(out,"four_rna_check.tsv"),num_threads = 1)
cat("Saved",nrow(genes),"genes and",nrow(effects),"RNA contrasts to",out,"\n")
