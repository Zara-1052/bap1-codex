# From research/R run   Rscript verification/rna/check_16x.R
# Compare every displayed value to the archived estimates, explicitly
# reversing endpoints, recentering library values and rebuilding the ECDF.
suppressPackageStartupMessages(library(dplyr))
source("verification/rna/check_table.R")
out <- "16_external_rna/tables"
ref <- "../investigations/perturbation_rna/results"
read_source <- function(name) data.table::fread(file.path(ref,name),data.table = FALSE,nThread = 1)
read_points <- function(name) read.delim(file.path(out,paste0("plot_16x",name,".tsv")),quote = "")
checks <- list()
verify <- function(d,expected,key,name) {
  compare_sheet(d[names(expected)],expected,name,key,atol = 1e-9,rtol = 1e-9,signed = c("x","lo","hi","relative"))
}
# Pooled coverage
raw <- read_source("coverage_common_fans_effects.tsv.gz")
use <- filter(raw,biotype == "protein_coding",length >= 100000L,
              pmin(etv1_ctrl_body5p_intronic,etv1_ctrl_body3p_intronic,
                   top1_2b_ctrl_body5p_intronic,top1_2b_ctrl_body3p_intronic) >= 1,
              is.finite(etv1_intronic_gradient_pc0),is.finite(top1_2b_intronic_gradient_pc0))
curves <- read_points("_curves")
for (label in c("Etv1","Top")) {
  column <- if (label == "Etv1") "etv1_intronic_gradient_pc0" else "top1_2b_intronic_gradient_pc0"
  x <- filter(curves,panel == label)
  stopifnot(nrow(x) == nrow(use),all(abs(x$cdf-seq_len(nrow(use))/nrow(use)) < 1e-12),
            max(abs(x$gradient-sort(use[[column]]))) < 1e-12,abs(mean(use[[column]])-x$mean[1]) < 1e-12)
  checks[[label]] <- verify(x,data.frame(gid = use$gid,gradient = use[[column]]),"gid",label)
}
limits <- read_points("_curve_limits")
stopifnot(all(curves$visible == between(curves$gradient,min(-.7,limits$low),max(.7,limits$high))))
one <- function(file) filter(read_source(file),stage == "adult",matching == "expression_and_state",
                            long_min == 100000,!exclude_overlaps)
d <- one("coverage_length_matched_contrasts.tsv")
m <- one("coverage_length_matched_bap1_library_models.tsv")
expected <- c(m$mut_minus_ctrl,d$etv1_lfc_exon_union_pc1_median_centered,d$etv1_lfc_intron_only_pc1_median_centered,
              d$top1_2b_lfc_exon_union_pc1_median_centered,d$top1_2b_lfc_intron_only_pc1_median_centered)
lengths <- read_points("_length")
stopifnot(max(abs(lengths$estimate-expected)) < 1e-9,abs(lengths$low[1]-m$ci_low) < 1e-9,
          abs(lengths$high[1]-m$ci_high) < 1e-9,all(is.na(lengths$low[-1])),all(is.na(lengths$high[-1])))
panels <- c("brd4_exon","etv1_exon","top1_2b_exon")
for (field in c("scores","associations")) {
  x <- read_points(paste0("_pooled_",field))
  y <- if (field == "scores") {
    filter(read_source("coverage_cross_assay_bap1_library_signatures.tsv"),panel %in% c(panels,"brd4_exon_minus_etv1_exon"))
  } else filter(read_source("coverage_cross_assay_bap1_correlations.tsv"),min_signal == 1,
                !exclude_overlaps,!long_only,panel %in% panels)
  checks[[field]] <- verify(x,filter(y,model == "partial_plus_trap_development"),c("stage","panel"),field)
}

# Count-based RNA panels
correlations <- read_source("core_pooled_normal_correlations.tsv") %>% filter(model == "plus_pooled_normal_TRAP")
expected <- correlations %>% filter(population == "all",panel %in% c("brd4","etv1","top1_2b")) %>%
  transmute(stage,panel,x = pearson,low = lo,high = hi)
checks$core <- verify(read_points("2_correlations"),expected,c("stage","panel"),"core")
change <- correlations %>% filter(population %in% c("all","outside_selected"),panel == "etv1_minus_brd4") %>%
  transmute(stage,group = population,x = -pearson,low = -hi,high = -lo)
depth <- read_source("full_exon_equal_depth_sensitivity.tsv") %>% group_by(stage) %>%
  summarise(group = "depth",x = median(brd4_minus_etv1),low = min(brd4_minus_etv1),high = max(brd4_minus_etv1))
checks$contrast <- verify(read_points("2_contrasts"),bind_rows(change,depth),c("stage","group"),"contrast")
for (study in c("lab","external")) {
  y <- if (study == "lab") read_source("core_pooled_normal_bap1_library.tsv") %>% mutate(effect = mut_minus_ctrl) else
       filter(read_source("core_pooled_normal_external_direct.tsv"),normalization == "common_library_CPM")
  data <- y %>% filter(panel == "etv1_minus_brd4",model == "plus_pooled_normal_TRAP",population == "all") %>%
    transmute(stage,x = -effect,low = -ci_high,high = -ci_low)
  checks[[study]] <- verify(filter(read_points("2_scores"),group == .env$study),data,"stage",study)
}
current <- filter(read_source("core_library_scores.tsv"),stage %in% c("adult","p12"))
external <- filter(current,study == "external") %>% group_by(stage,panel) %>%
  transmute(stage,panel,sample,relative = score-mean(score[condition == "control"])) %>% ungroup()
checks$ext <- verify(read_points("2_public_libraries"),external,c("stage","panel","sample"),"external samples")
lab <- filter(current,study == "Bap1") %>% select(stage,panel,sample,condition,score) %>%
  tidyr::pivot_wider(names_from = panel,values_from = score) %>% group_by(stage) %>%
  transmute(stage,sample,relative = brd4-etv1-mean((brd4-etv1)[condition == "control"])) %>% ungroup()
checks$lab <- verify(read_points("2_lab_libraries"),lab,c("stage","sample"),"lab samples")

# Chromatin signatures, early and adult, plus count-based extension
for (kind in c("pooled","counts")) {
  suffix <- if (kind == "counts") "_raw" else ""
  get <- function(field,large = FALSE) read_source(paste0("continuous_chromatin_",field,suffix,if (large) ".tsv.gz" else ".tsv"))
  points <- function(name) read_points(paste0("3_",kind,"_",name))
  d <- filter(get("correlations"),feature == "exons",adjustment == "independent_context")
  sets <- list(response = filter(d,age == "adult",population == "all",external %in% c("brd4","etv1","top1_2b")),
    difference = filter(d,external == "brd4_minus_etv1",age == "adult" | (age == "early" & population == "all")))
  for (field in names(sets)) {
    label <- paste(kind,field)
    expected <- transmute(sets[[field]],outcome,age,population,external,x = pearson,low = lo,high = hi)
    checks[[label]] <- verify(points(field),expected,c("outcome","age","population","external"),label)
  }
  label <- paste(kind,"split")
  expected <- filter(get("split_summary"),feature == "exons",population == "all",external == "brd4_minus_etv1") %>%
    transmute(outcome,adjustment,x = median,low = smallest,high = largest)
  checks[[label]] <- verify(points("split"),expected,c("outcome","adjustment"),label)
  label <- paste(kind,"library")
  expected <- get("library_signatures",TRUE) %>% filter(feature == "exons",population == "all",external == "brd4_minus_etv1",
             outcome %in% c("ac","enh","share","mc")) %>% group_by(outcome,age) %>%
    transmute(outcome,age,sample,genotype,relative = score-mean(score[genotype == 0])) %>% ungroup()
  checks[[label]] <- verify(points("libraries"),expected,c("outcome","age","sample"),label)
}
for (name in c("points","estimates")) {
  x <- read.delim(paste0("17_introns/tables/plot_17n_",name,".tsv"))
  if (name == "points") {
    y <- filter(read_source("gradient_control_library_scores.tsv"),group != "other_FANS")
    key <- "accession"
  } else {
    y <- read_source("gradient_control_decomposition.tsv")
    key <- "contrast"
  }
  checks[[name]] <- verify(x,filter(y,variant == "sense",population == "external_parent_main"),key,paste("17n",name))
}
write_checks(do.call(rbind,checks),"verification/rna/16x.tsv")
