# 16_external_rna/section_16t_fans_gradients.R
# Do pooled Etv1 and Top1/Top2b changes differ along the same long genes?
# Unit    A coding gene with signal in both oriented intronic windows
# Inputs  16h paired effects, 16f2 control tracks, 14f Bap1 and 15c reference
# Outputs 16_external_rna/tables/coverage_common_fans_effects.tsv.gz, gradient_direct,
#         bap1_direct_comparison and common_length_bins tables
# From research/R in mariner_env run   Rscript 16_external_rna/section_16t_fans_gradients.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/pooled_effects.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/tables"
tracks <- "16_external_rna/imported"
measures <- c("exon_union","intron_only","full_body")
starts <- c("etv1_ctrl_exon_union","top1_2b_ctrl_exon_union")
ends <- c("etv1_ctrl_body5p_intronic","etv1_ctrl_body3p_intronic",
          "top1_2b_ctrl_body5p_intronic","top1_2b_ctrl_body3p_intronic")
stream <- pcg64(67291L)
write_tsv <- function(x,name) {
  file <- file.path(out,paste0("coverage_",name))
  readr::write_tsv(x,file,na = "",num_threads = 1)
  cat(file,nrow(x),"rows\n")
}
read_tsv <- function(file) data.table::fread(file.path(out,file),data.table = FALSE,nThread = 1,na.strings = "")

# 16t.1  Reconstruct the control difference on exactly the same genomic grid
# Include the ratio of control 2 to control 1. If this alone predicts Bap1,
# the difference between perturbations may depend on control selection.
annotation <- read_tsv("coverage_gene_annotation.tsv.gz")
ctrl1 <- read_signal("ctrl_1",dir = tracks)
ctrl2 <- read_signal("ctrl_2",dir = tracks)
tables <- list(etv1 = read_tsv("coverage_etv1_vs_ctrl_1.tsv.gz"),
               top1_2b = read_tsv("coverage_top1_2b_vs_ctrl_2.tsv.gz"),
               control_set_diff = paired_signal(ctrl1,ctrl2,annotation))
common <- transmute(annotation,gid = gene_id_unversioned,symbol = gene_symbol,chrom,start,end,biotype,overlap_other_gene)
fields <- c("ctrl_exon_union","ctrl_intron_only","ctrl_body5p_intronic","ctrl_body3p_intronic",
            "intronic_gradient_pc0","intronic_gradient_pc1","body_gradient_pc0",
            unlist(lapply(measures,function(x) paste0("lfc_",x,"_pc",0:1,"_median_centered"))))
for (label in names(tables)) {
  d <- tables[[label]] %>% select(gid = gene_id_unversioned,all_of(fields)) %>%
    rename_with(~paste0(label,"_",.x),-gid)
  common <- inner_join(common,d,by = "gid",relationship = "one-to-one")
}
common <- common %>% mutate(length = end-start,block = paste0(chrom,":",floor((start+end)/2/5000000)))
stopifnot(nrow(common) == nrow(annotation))
write_tsv(common,"common_fans_effects.tsv.gz")

# 16t.2  A more negative gradient means less relative RNA at the 3' end
# Keep the no-pseudocount version for this direct comparison. At least
# the stated signal is required at both ends in both control tracks.
long <- common %>% filter(biotype == "protein_coding",length >= 100000L,
                          is.finite(etv1_intronic_gradient_pc0),is.finite(top1_2b_intronic_gradient_pc0))
gradient <- draws <- list()
for (threshold in c(.1,1,5)) for (clean in c(FALSE,TRUE)) {
  d <- filter(long,if_all(all_of(ends),~.x >= threshold),!clean | !overlap_other_gene)
  e <- d$etv1_intronic_gradient_pc0
  t <- d$top1_2b_intronic_gradient_pc0
  sampled <- block_draws(d$gid,d$block,stream)
  totals <- resampled_sums(cbind(n = 1,difference = e-t),sampled)
  bounds <- interval95(totals[,"difference"]/totals[,"n"])
  gradient[[length(gradient)+1L]] <- data.frame(threshold,exclude_overlaps = clean,n = nrow(d),
    etv1_mean = mean(e),top_mean = mean(t),etv1_median = median(e),top_median = median(t),
    etv1_minus_top_mean = mean(e-t),ci_low = bounds[1],ci_high = bounds[2],etv1_gradient_negative = sum(e < 0),
    top_gradient_negative = sum(t < 0),pearson = cor(e,t))
  draws[[length(draws)+1L]] <- data.frame(comparison = "gradient",threshold,exclude_overlaps = clean,sampled$record)
}
print(bind_rows(gradient))
write_tsv(bind_rows(gradient),"gradient_direct.tsv")

# 16t.3  Hold genes fixed within each direct correlation difference
# Normalize with the same one-unit prior and exon median for all features.
# Use raw effects first, then partial out shared baseline and state variables.
compare_fans <- function(data,terms) {
  b <- data$bap1
  e <- data[[terms[1]]]
  t <- data[[terms[2]]]
  c <- data[[terms[3]]]
  interval <- correlation_difference(data,b,e,t,stream)
  result <- data.frame(n = length(b),etv1_pearson = cor(b,e),top_pearson = cor(b,t),control_diff_pearson = cor(b,c),
    etv1_spearman = cor(b,e,method = "spearman"),top_spearman = cor(b,t,method = "spearman"),
    control_diff_spearman = cor(b,c,method = "spearman"),difference = cor(b,e)-cor(b,t),
    ci_low = interval$interval[1],ci_high = interval$interval[2])
  list(summary = result,record = interval$record)
}

# Assign length categories only after restricting to complete reference
# measurements. A stratum must contain at least three genes for display.
length_bins <- function(d,terms) {
  d$span_group <- cut(d$length,c(0,25000,100000,300000,Inf),right = FALSE,
                      labels = c("<25kb","25–100kb","100–300kb",">=300kb"))
  d$baseline_bin <- quantile_band(d$baseline,4L)-1L
  d$etv1_bin <- quantile_band(d$etv1_ctrl_exon_union,4L)-1L
  d$top_bin <- quantile_band(d$top1_2b_ctrl_exon_union,4L)-1L
  d %>% group_by(baseline_bin,etv1_bin,top_bin,span_group) %>%
    summarise(n = n(),mean_bap1 = mean(bap1),mean_etv1 = mean(.data[[terms[1]]]),
              mean_top = mean(.data[[terms[2]]]),.groups = "drop") %>% filter(n >= 3L)
}
effects <- filter(bap1_genes(),baseline >= 10)
normal <- normal_genes()
state_terms <- c(normal_terms,rev(specificity_terms))
comparisons <- bins <- list()
for (age in rna_ages) {
  b <- filter(effects,stage == age) %>% select(gid,bap1,baseline)
  joined <- common %>% inner_join(b,by = "gid",relationship = "one-to-one") %>%
    left_join(normal,by = "gid",relationship = "one-to-one")
  for (measure in measures) {
    terms <- paste0(names(tables),"_lfc_",measure,"_pc1_median_centered")
    for (threshold in c(1,5)) for (clean in c(FALSE,TRUE)) for (span in c("all",">=100kb")) {
      d <- joined %>% filter(if_all(all_of(starts),~.x >= threshold),if_all(all_of(terms),is.finite),
                             !clean | !overlap_other_gene,span == "all" | length >= 100000L)
      if (nrow(d) < 10L) next
      header <- data.frame(stage = age,measure,threshold,exclude_overlaps = clean,length_group = span)
      raw <- compare_fans(d,terms)
      comparisons[[length(comparisons)+1L]] <- data.frame(header,model = "unadjusted",raw$summary)
      draws[[length(draws)+1L]] <- data.frame(header,comparison = "unadjusted",raw$record)
      if (threshold != 1 || clean || span != "all") next
      complete <- filter(d,if_all(all_of(state_terms),is.finite))
      design <- cbind(baseline_design(complete,starts),as.matrix(complete[state_terms]))
      residual <- adjust_changes(complete,c("bap1",terms),design)
      adjusted <- compare_fans(residual,terms)
      # For exons the third response is log2(ctrl2+1)-log2(ctrl1+1)
      # minus a constant. The two log terms and intercept are all design
      # columns. Its mathematical residual is exactly zero, so neither
      # correlation is defined. See 16t3 for the historical numerical path.
      if (measure == "exon_union") {
        contrast <- log2(complete[[starts[2]]]+1)-log2(complete[[starts[1]]]+1)
        remainder <- complete[[terms[3]]]-contrast
        stopifnot(diff(range(remainder)) < 1e-12,max(abs(residual[[terms[3]]])) < 1e-10)
        adjusted$summary$control_diff_pearson <- NA_real_
        adjusted$summary$control_diff_spearman <- NA_real_
      }
      comparisons[[length(comparisons)+1L]] <- data.frame(header,model = "partial_normal_and_specificity",adjusted$summary)
      draws[[length(draws)+1L]] <- data.frame(header,comparison = "partial_normal_and_specificity",adjusted$record)
      if (measure == "full_body") bins[[age]] <- length_bins(complete,terms)
    }
  }
}
write_tsv(bind_rows(comparisons),"bap1_direct_comparison.tsv")
write_tsv(bind_rows(bins,.id = "stage"),"common_length_bins.tsv")
write_tsv(bind_rows(draws),"fans_draws.tsv")
