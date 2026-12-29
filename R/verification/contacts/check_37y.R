# Rscript verification/contacts/check_37y.R
# The review recomputed four selected analyses from rounded outputs
# and full-precision archives. Compare unrounded R values across chapters,
# then compare the archive and freshly replayed review separately.
# 37e tolerances for balanced counts, 37g for Welch intervals and
# 34r3 for double-precision ridge. Use 5.01e-10 relative for %.10g,
# 5.01e-11 for %.11g. Keep the original 1e-8 ceiling for differences
# computed AFTER two rounded means are subtracted.
source("verification/contacts/compare.R")
source("shared/formats.R")
where <- "verification/contacts"
out <- "37_nuclear/tables/review"
review <- function(stem) fread(file.path(out,paste0(stem,".tsv")))
original <- function(study,file) fread(file.path("../investigations",study,"results",file))
archived_log <- readLines("../reviews/audit_contacts/verify_astra.log")
isolated_log <- readLines("logs/contacts/replay_37y_1.log")
hashes <- grep("^[0-9a-f]{64} /",archived_log,value=TRUE)
values <- grep("^(enhancer trans|213 pairs|long genes|held-out Q2)",archived_log,value=TRUE)
stopifnot(length(hashes)==22L,all(hashes %in% isolated_log),length(values)==37L,
          all(values %in% isolated_log),"PASS" %in% isolated_log)
keys <- c("chrom","start","end")
checks <- list()

# Each unordered chromosome pair contributes to one expected count.
fresh <- fread("37_nuclear/tables/lab100_sources.tsv")
prior <- original("nuclear","lab100_sources.tsv")
checks[["map"]] <- check_columns(fresh,prior,"lab 100 kb map identity","sample",names(fresh))
blocks <- review("blocks")
checks[["blocks"]] <- check_columns(blocks,fread(file.path(where,"37y_original_blocks.tsv")),
    "one orientation of balanced blocks",c("sample","u","v"),tolerance=1e-9,relative=1e-11)
contrast <- review("trans")
contrast[, log2:=estimate]
reference <- original("nuclear","lab100_effects.tsv.gz")[
    scale=="balanced" & metric=="preference" & contrast=="enh_to_enh"]
fields <- c("log2","lo","hi","se","df","percent","percent_lo","percent_hi")
checks[["trans"]] <- check_columns(contrast,reference,"enhancer preference","test",
    fields=fields,tolerance=2e-9,relative=1e-10)
per_map <- fread("37_nuclear/tables/lab100_contrasts.tsv.gz")[
    scale=="balanced" & omit=="none" & metric=="preference" & contrast=="enh_to_enh",
    .(sample,log2_preference=log2)]
checks[["sample"]] <- check_columns(review("trans_samples"),per_map,"one vs both triangles",
    "sample",tolerance=1e-11)

# The original values were printed after averaging matched windows.
keep <- function(x) x[assay %in% c("mc","hmc","pc") & match=="mid" & mode=="value"]
means <- review("matched_samples")
checks[["matched samples"]] <- check_columns(means,keep(original("architecture","matched_samples.tsv")),
    "213 matched regions per library",c("assay","column"),tolerance=1e-11,relative=5.01e-11)
matched <- review("matched")
matched[, contrast:=fcase(test=="control_dev","controlAge",test=="mutant_dev","mutAge",default=test)]
for (version in c("archive","connected")) {
    old <- if (version=="archive") original("architecture","matched_effects.tsv") else
        fread("36_architecture/tables/matched_effects.tsv")
    checks[[paste("matched",version)]] <- check_columns(matched,keep(old)[contrast!="mean_age"],paste("matched contrasts",version),
        c("assay","contrast"),c("estimate","lo","hi","df","se","n_pairs"),tolerance=1e-10,
        relative=if (version=="archive") 5.01e-11 else 0, exact="n_pairs")
}

# Compare adult score differences with adjusted coefficients from 19f
# and with the mean difference computed on the reviewer’s rounded inputs.
long <- review("long")
pick <- function(x) x[design=="external" & age=="adult" & metric %in% long$metric]
before <- pick(original("long_genes","lab100_libraries.tsv.gz"))
checks[["long samples"]] <- check_columns(review("long_samples"),before,
    "external panels per library",c("metric","sample"),tolerance=1e-11,relative=5.01e-10,
    exact="genotype")
means <- before[,.(estimate=mean((group1-group0)[genotype==1])-mean((group1-group0)[genotype==0])),by=metric]
checks[["long rounded"]] <- check_columns(long,means,"rounded contrasts","metric",tolerance=1e-8)
for (version in c("archive","connected")) {
    ref <- if (version=="archive") original("long_genes","lab100_contrasts.tsv.gz") else
        as.data.table(readRDS("19_long_genes/tables/lab100_contrasts_unrounded.rds"))
    checks[[paste("long",version)]] <- check_columns(long,pick(ref),paste("external 19f",version),
        "metric",fields=names(long),tolerance=1e-10,relative=if (version=="archive") 5.01e-10 else 0,
        exact=c("n1","n0","n_ctrl","n_mut"))
}
panel <- review("genes")
original_weights <- original("long_genes","lab100_weights.tsv.gz")[external!=0]
checks[["panel"]] <- check_columns(panel,original_weights,"98 gene signs and weights","gid",
    names(panel),tolerance=1e-11,relative=5.01e-10)

# Recover the original five scikit-learn fits in all 19 training folds.
scores <- review("ridge_scores")
terms <- review("ridge_terms")
forecasts <- readRDS(file.path(out,"ridge_forecasts.rds"))
prior <- as.data.table(read_parquet(file.path(where,"37y_original_forecasts.parquet")))
prior_terms <- fread(file.path(where,"37y_original_terms.tsv"))
stopifnot(nrow(terms)==6137L,all(terms$alpha==.02*terms$n_training),
          all(terms$n_training==nrow(forecasts)-as.integer(table(forecasts$chrom)[terms$chrom])))
checks[["terms"]] <- check_columns(terms,prior_terms,"training transformations and coefficients",
    c("model","chrom","term"),tolerance=1e-9,relative=1e-11)
checks[["predictions"]] <- check_columns(forecasts,prior,"full training matrices",keys,
    tolerance=1e-9,relative=1e-11)
predictions <- readRDS("34_regional/tables/rna_adjust_predictions.rds")
shortcut <- as.data.table(copy(predictions$key))
for (i in seq_len(nrow(scores))) {
    name <- scores$model[i]
    outcome <- scores$outcome[i]
    shortcut[, (paste(name,outcome,sep="_")):=predictions$predicted[[name]][,outcome]]
}
checks[["shortcut"]] <- check_columns(forecasts,shortcut,"direct vs subtracted moments",keys,
    tolerance=1e-9,relative=1e-11)
scores_text <- grep("^held-out Q2 ",values,value=TRUE)
prior_scores <- fread(text=paste(sub("^held-out Q2 ","",scores_text),collapse="\n"),
    header=FALSE,col.names=c("model","outcome","q2"))
checks[["scores"]] <- check_columns(scores,prior_scores,"direct held chromosomes",c("model","outcome"),
    tolerance=1e-9)
archive <- original("contacts","rna_adjust_models.tsv")
checks[["scores printed"]] <- check_columns(scores,
    archive[cohort=="all" & model %in% scores$model & outcome %in% scores$outcome],
    "published Q2",c("model","outcome"),fields=c("n","q2"),exact="n",tolerance=1e-9,relative=5.01e-10)
gain <- fread("34_regional/tables/rna_adjust_gains.tsv")[cohort=="all" & outcome %in% scores$outcome]
q <- gain[,.(PC1_before_RNA=delta_q2[model1=="base" & model2=="base_P"],
             PC1_after_RNA=delta_q2[model1=="base_RNA" & model2=="base_RNA_P"],
             ub_after_both=delta_q2[model1=="base_RNA_P_noU" & model2=="base_RNA_P"]),by=outcome]
checks[["gains"]] <- check_columns(review("ridge_gains"),q,"incremental Q2","outcome",tolerance=1e-9)
write_comparisons(checks,"37y.tsv")
