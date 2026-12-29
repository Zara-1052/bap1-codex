# 16_external_rna/section_16m_unselected_genes.R
# Does the Bap1 response track a perturbation without selecting its hits?
# Unit    An autosomal coding gene with both estimates, resampled by 5 Mb block
# Inputs  14b panels, 14f Bap1 responses, 16b overlaps and 16k edgeR fits
# Outputs 16_external_rna/stages/*/full_*_{bap1_correlations,bap1_directions,publisher_agreement}
# From research/R in mariner_env run   Rscript 16_external_rna/section_16m_unselected_genes.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/stages"
seed <- 86719L
effects <- inner_join(bap1_genes(),overlap_flags(),by = "gid",relationship = "many-to-one")
published <- read.delim("14_perturbations/tables/published_gene_sets_verified.tsv",na.strings = c("","NA"))
measures <- c("exon","body","introns")

# 16m.1  Establish the gene universe for Brd4 versus adult Bap1
# Starting expression in control animals is a filter on accuracy. The
# control CPM cutoff is applied to the external preparation alone.
brd4 <- public_matrix("exon","brd4")
adult <- filter(effects,stage == "adult")
lost_at_filter <- anti_join(adult,brd4,by = "gid")
example <- inner_join(adult,brd4,by = "gid",relationship = "one-to-one") %>%
  mutate(included = baseline >= 10 & control_CPM >= 1 & is.finite(logFC))
print(filter(example,symbol %in% c("Brd4","Eomes","Etv1","Bap1")) %>%
        select(gid,symbol,baseline,bap1,control_CPM,logFC,block,included))
print(table(example$included,useNA = "always"))
eligible <- filter(example,included)
cat(nrow(lost_at_filter),"absent from Brd4 fit, correlation",cor(eligible$logFC,eligible$bap1),"\n")
readr::write_tsv(example,"16_external_rna/tables/brd4_adult_unselected.tsv.gz",num_threads = 1)

# 16m.2  Compare fold changes or mean logCPM differences, without selecting
# either sign. Estimate Bap1 change per unit of external change. Cluster
# resampling uses the original sorted block labels, 1,000 draws per fit.
compare_effects <- function(genes,panel,age,stream) {
  rows <- directions <- records <- list()
  methods <- c(edgeR_LRT = "logFC",logCPM_difference = "mean_logCPM_difference")
  for (method in names(methods)) {
    x <- genes[[methods[[method]]]]
    for (baseline in c(10,50)) for (minimum in c(1,5)) {
      for (long in c(FALSE,TRUE)) for (clean in c(FALSE,TRUE)) {
        use <- which(genes$baseline >= baseline & genes$control_CPM >= minimum & is.finite(x) &
                     (!long | genes$length >= 100000) & (!clean | !genes$overlap_other_gene))
        if (length(use) < 10L) next
        external <- x[use]
        bap1 <- genes$bap1[use]
        draws <- block_draws(genes$gid[use],genes$block[use],stream,sorted = TRUE)
        estimates <- correlation_draws(external,bap1,draws)
        r <- interval95(estimates$r)
        slopes <- interval95(estimates$slope)
        definition <- data.frame(stage = age,panel,method,min_bap1 = baseline,
          min_external_cpm = minimum,long_only = long,exclude_overlaps = clean)
        records[[length(records)+1L]] <- data.frame(definition,draws$record)
        rows[[length(rows)+1L]] <- data.frame(definition,n = length(use),pearson = cor(external,bap1),
          ci_low = r[1],ci_high = r[2],spearman = cor(external,bap1,method = "spearman"),
          slope = cov(external,bap1)/var(external),slope_low = slopes[1],slope_high = slopes[2])
        # Which Bap1 signs follow an external change of at least 0.585?
        # A separate weak group requires |logFC| < 0.1.
        if (method != "edgeR_LRT" || baseline != 10 || minimum != 1) next
        bins <- list(external_loss = external <= -.585,external_gain = external >= .585,
                     external_weak = abs(external) < .1)
        for (bin in names(bins)) {
          i <- bins[[bin]]
          y <- bap1[i]
          directions[[length(directions)+1L]] <- data.frame(stage = age,panel,long_only = long,
            exclude_overlaps = clean,effect_bin = bin,n = length(y),mean_bap1 = mean(y),median_bap1 = median(y),
            n_bap1_down = sum(y < 0),n_bap1_up = sum(y > 0),n_bap1_down_large = sum(y <= -.25),
            n_bap1_up_large = sum(y >= .25),n_bap1_nearzero = sum(abs(y) < .1),
            n_external_q01 = sum(genes$FDR[use[i]] < .01))
        }
      }
    }
  }
  list(bap1_correlations = bind_rows(rows),bap1_directions = bind_rows(directions),draws = bind_rows(records))
}

# 16m.3  Revisit the selected genes only to compare with the source estimates
# The control alternatives share a publisher panel but use distinct fits.
agreement <- function(table,name) {
  panel_name <- sub("(_provisional|_alt_fingerprint|_metadata_last6|_all12)$","",name)
  if (!panel_name %in% rna_panels) return(NULL)
  authors <- filter(published,panel == panel_name,is.finite(published_effect))
  observed <- inner_join(authors,table,by = "gid",relationship = "one-to-one") %>%
    left_join(overlap_flags(),by = "gid",relationship = "one-to-one")
  measured <- filter(observed,control_CPM >= 1)
  groups <- list(all_tested = observed,control_CPM_ge1 = measured,
                 control_CPM_ge1_nonoverlap = filter(measured,!overlap_other_gene))
  bind_rows(lapply(names(groups),function(subset) {
    d <- groups[[subset]]
    if (nrow(d) < 5L) return(NULL)
    data.frame(panel = name,subset,n_published_genes = nrow(authors),n_common = nrow(d),
      pearson = cor(d$published_effect,d$logFC),spearman = cor(d$published_effect,d$logFC,method = "spearman"),
      sign_agreement = mean(sign(d$published_effect) == sign(d$logFC)),
      median_abs_difference = median(abs(d$published_effect-d$logFC)),
      n_reprocessed_LRT_q01 = sum(d$FDR < .01),n_reprocessed_QL_q01 = sum(d$QL_FDR < .01))
  }))
}

# 16m.4  Compare stages in execution order
# Each stage and measurement originally started a separate process. Reset
# the PCG64 stream once per process. Adding Brd4 changes later draws even
# for some unchanged FANS point estimates. Body and intron fits stopped at
# the confirmed FANS stage. The four-run implementation check stays isolated.
for (stage in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  for (measure in if (stage == "TRAP_KD") "exon" else measures) {
    tables <- public_tables(stage,measure)
    # Only the four-library implementation trial called all three measures
    # within one process. Its second and third measurements continue the
    # stream. Each subsequent study fit started its own process.
    if (stage != "implementation_check" || measure == "exon") stream <- pcg64(seed)
    results <- list()
    for (age in rna_ages) {
      population <- filter(effects,stage == age)
      for (panel in names(tables)) {
        external <- select(tables[[panel]],gid,logFC,control_CPM,FDR,mean_logCPM_difference)
        genes <- inner_join(population,external,by = "gid",relationship = "one-to-one")
        results[[length(results)+1L]] <- compare_effects(genes,panel,age,stream)
      }
      cat(format(Sys.time(),tz = "UTC"),stage,measure,age,length(tables),"contrasts\n")
    }
    prefix <- file.path(out,stage,paste0("full_",measure,"_"))
    for (field in c("bap1_correlations","bap1_directions","draws")) {
      d <- bind_rows(lapply(results,"[[",field))
      readr::write_tsv(d,paste0(prefix,field,".tsv"),na = "",num_threads = 1)
    }
    checks <- bind_rows(lapply(names(tables),function(name) agreement(tables[[name]],name)))
    readr::write_tsv(checks,paste0(prefix,"publisher_agreement.tsv"))
  }
}
cat("Saved estimates and block draw records under",out,"\n")
