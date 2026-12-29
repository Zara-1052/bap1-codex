# 17_introns/section_17h_external_gradients.R
# Is a distal RNA deficit evident in the perturbations measured by nuclear RNA?
# Unit    One eligible M10 gene per external FANS library or panel
# Inputs  16d decile counts, 16j/k controls and TMM normalizers, 14b verified
#         directions and 19e laboratory coverage definitions
# Outputs 16_external_rna/stages/*/raw_fans_{gene_gradients,library_gradients,gradient_direct}*
# From research/R in mariner_env run   Rscript 17_introns/section_17h_external_gradients.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/assays.R")
source("17_introns/public_windows.R")
source("shared/formats.R")
out <- "16_external_rna/stages"
models <- "16_external_rna/models"
minimum_bp <- 5000L
genes <- read_long("16_external_rna/tables/coverage_gene_annotation.tsv.gz")
parent <- read_long("19_long_genes/tables/lab100_genes.tsv.gz")
published <- read_long("14_perturbations/tables/published_gene_sets_verified.tsv")
np <- reticulate::import("numpy",convert = FALSE)
pd <- reticulate::import("pandas",convert = FALSE)
io <- reticulate::import("io",convert = FALSE)
files <- c(sense = "sense",noclip = "no_clip_or_insertion")
stages <- c("implementation_check","fans_provisional","fans_confirmed")

# 17h.1  Match the exact positions and orientation used in the Bap1 comparison
# The prior precedes normalization and the common size term cancels from
# the distal-minus-proximal ratio. Use the historical TMM text precision for
# the gene-level Welch diagnostic on very low counts.
normalization <- function(stage,contrast,ids) {
  folder <- if (stage == "implementation_check") file.path(models,stage,"body") else file.path(models,"body")
  fit <- readRDS(file.path(folder,paste0(contrast,"_fit.rds")))
  s <- fit$dge$samples
  printed <- capture.output(write.table(s,quote = FALSE,sep = "\t",row.names = FALSE))
  parsed <- reticulate::py_to_r(pd$read_table(io$StringIO(paste(printed,collapse = "\n"))))
  sizes <- (parsed$lib.size*parsed$norm.factors)[match(ids,rownames(s))]
  stopifnot(all(is.finite(sizes)),all(sizes > 0))
  logs <- reticulate::py_to_r(np$log(sizes))
  center <- reticulate::py_to_r(np$exp(as.numeric(reticulate::py_to_r(np$sum(logs)))/length(logs)))
  sizes/as.numeric(center)
}
as_log <- function(x) {
  x[!is.finite(x)] <- NaN
  result <- reticulate::py_to_r(np$log2(x))
  dimnames(result) <- dimnames(x)
  result
}
# Welch tests across libraries for every gene in the current comparison.
# The FDR family covers finite tests before the stronger mean-depth filter.
test_genes <- function(ratio,group) {
  a <- ratio[,group$treated,drop = FALSE]
  b <- ratio[,group$control,drop = FALSE]
  mean_a <- library_mean(a)
  mean_b <- library_mean(b)
  variance_a <- library_mean((a-mean_a)^2)/(ncol(a)-1)
  variance_b <- library_mean((b-mean_b)^2)/(ncol(b)-1)
  df <- (variance_a+variance_b)^2/(variance_a^2/(ncol(a)-1)+variance_b^2/(ncol(b)-1))
  df[is.na(df)] <- 1
  statistic <- (mean_a-mean_b)/sqrt(variance_a+variance_b)
  p <- 2*pt(-abs(statistic),df)
  q <- rep(NA_real_,length(p))
  good <- is.finite(p)
  q[good] <- p.adjust(p[good],"BH")
  data.frame(pvalue = p,qvalue = q)
}
measure_windows <- function(rows,contrast,group,size,endpoint,prior) {
  sides <- rows$windows[[endpoint]]
  ids <- c(group$control,group$treated)
  supported <- sides$first$bp >= minimum_bp & sides$last$bp >= minimum_bp
  first <- sides$first$counts[supported,ids]
  last <- sides$last$counts[supported,ids]
  finite <- rowSums(first+prior <= 0 | last+prior <= 0) == 0
  first <- first[finite, ]
  last <- last[finite, ]
  gid <- rownames(first)
  left <- window_log_counts(first,prior,size,as_log)
  right <- window_log_counts(last,prior,size,as_log)
  ratio <- right-left
  total <- window_log_counts(rows$total[gid,ids],prior,size,as_log)
  # The historical response means were summed across contiguous sample
  # rows. For 12 controls, pairwise versus sequential addition can change
  # the sign of a diagnostic value at numerical zero.
  mean_in_group <- function(x,ids) {
    totals <- np$sum(np$ascontiguousarray(x[,ids,drop = FALSE]),axis = 1L)
    as.numeric(reticulate::py_to_r(totals))/length(ids)
  }
  effects <- function(x) mean_in_group(x,group$treated)-mean_in_group(x,group$control)
  observed <- data.frame(gid,contrast,ends = endpoint,prior,
    bp_first = sides$first$bp[gid],bp_last = sides$last$bp[gid],mean_first = rowMeans(first),mean_last = rowMeans(last),
    ctrl_first = rowMeans(first[,group$control]),ctrl_last = rowMeans(last[,group$control]),
    intronic_ratio = effects(ratio),intronic_first = effects(left),intronic_last = effects(right),
    intronic_total = effects(total),test_genes(ratio,group),row.names = NULL)
  stopifnot(max(abs(observed$intronic_ratio-observed$intronic_last+observed$intronic_first)) < 1e-10)
  label <- sub("_provisional$","",contrast)
  assignment <- filter(published,panel == label)
  map <- match(gid,parent$gid)
  observed <- observed %>%
    inner_join(select(genes,gene_id_unversioned,chrom,start,end,biotype,overlap_other_gene),
               by = c("gid" = "gene_id_unversioned"),relationship = "one-to-one") %>%
    mutate(parent_main = parent$main[map] %in% TRUE,parent_panel = parent$panel[map],
           published_direction = coalesce(assignment$direction[match(gid,assignment$gid)],"other_not_listed"),
           measured = mean_first >= 10 & mean_last >= 10)
  stopifnot(identical(observed$gid,gid))
  list(table = observed,signals = list(ratio = ratio,first = left,last = right,total = total))
}

# 17h.2  Compare profiles within measured panels
# The reference long genes and the Bap1 common set have distinct eligibility.
# Sample uncertainty comes from the per-library means, independently of
# the gene-level tests. Control-only support is a separate sensitivity.
summarize_panel <- function(d,group,threshold,basis) {
  genes <- d$table
  strong <- if (basis == "all_samples") genes$mean_first >= threshold & genes$mean_last >= threshold else
    genes$ctrl_first >= threshold & genes$ctrl_last >= threshold
  long <- genes$end-genes$start >= 100000 & genes$biotype == "protein_coding"
  common <- genes$parent_main
  masks <- list(all_long = long,parent_main = common,parent_secondary = common & genes$parent_panel == "other",
     parent_Brd = common & genes$parent_panel == "Brd",parent_Etv = common & genes$parent_panel == "Etv",
     parent_Etv_up = common & genes$parent_panel == "Etv_up",published_loss = long & genes$published_direction == "loss",
     published_gain = long & genes$published_direction == "gain",
     other_not_listed = long & genes$published_direction == "other_not_listed")
  fits <- samples <- list()
  for (panel in names(masks)) {
    selected <- which(strong & masks[[panel]])
    if (length(selected) < 3L) next
    for (metric in names(d$signals)) {
      score <- colMeans(d$signals[[metric]][selected, ,drop = FALSE])
      estimate <- arm_comparison(score[group$treated],score[group$control])
      header <- data.frame(contrast = genes$contrast[1],ends = genes$ends[1],prior = genes$prior[1],
                           threshold,threshold_basis = basis,group = panel,metric,n_genes = length(selected))
      fits[[length(fits)+1L]] <- data.frame(header,estimate)
      samples[[length(samples)+1L]] <- data.frame(header,sample = names(score),score = unname(score),row.names = NULL)
    }
  }
  list(fits = bind_rows(fits),scores = bind_rows(samples))
}

# 17h.3  Work through the confirmed Etv1 comparison
# Retain only the first and last three tenths in the main analysis.
sense <- external_windows("sense")
members <- read.delim(file.path(out,"fans_confirmed","public_contrast_membership.tsv"))
example_group <- sample_groups(members,"etv1")
size <- normalization("fans_confirmed","etv1",c(example_group$control,example_group$treated))
example <- measure_windows(sense,"etv1",example_group,size,"main",.5)
print(head(example$table[c("gid","bp_first","bp_last","mean_first","mean_last","intronic_ratio","measured")]))
print(filter(summarize_panel(example,example_group,10,"all_samples")$fits,group == "parent_main"))

# 17h.4  Keep provisional, final and sensitivity models separate
# The no-clip/no-insertion variant uses only the primary windows, 0.5 prior
# and 10-fragment threshold. Alternate endpoint definitions change neither
# the minimum genomic span nor the treatment labels.
for (variant in names(files)) {
  rows <- if (variant == "sense") sense else external_windows(files[[variant]])
  suffix <- if (variant == "sense") "" else "_noclip"
  for (stage in stages) {
    members <- read.delim(file.path(out,stage,"public_contrast_membership.tsv"))
    fits <- samples <- details <- ratios <- groups <- list()
    for (contrast in sort(unique(members$contrast),method = "radix")) {
      group <- sample_groups(members,contrast)
      ids <- c(group$control,group$treated)
      stopifnot(all(ids %in% colnames(rows$total)))
      size <- normalization(stage,contrast,ids)
      endpoints <- if (variant == "sense") names(end_windows) else "main"
      for (endpoint in endpoints) {
        priors <- if (endpoint == "main" && variant == "sense") c(0,.5,2) else .5
        for (prior in priors) {
          result <- measure_windows(rows,contrast,group,size,endpoint,prior)
          primary <- endpoint == "main" && prior == .5
          if (primary) {
            details[[contrast]] <- result$table
            ratios[[contrast]] <- result$signals$ratio
            groups[[contrast]] <- group
          }
          thresholds <- if (primary && variant == "sense") c(3,10,25,50,100) else 10
          for (threshold in thresholds) {
            bases <- if (primary && threshold == 10) c("all_samples","control_only") else "all_samples"
            for (basis in bases) {
              fit <- summarize_panel(result,group,threshold,basis)
              fits[[length(fits)+1L]] <- fit$fits
              samples[[length(samples)+1L]] <- fit$scores
            }
          }
        }
      }
      cat(stage,variant,contrast,nrow(details[[contrast]]),"genes\n")
    }
    save <- function(d,type,large = FALSE) {
      path <- file.path(out,stage,paste0("raw_fans_",type,suffix,if (large) ".tsv.gz" else ".tsv"))
      readr::write_tsv(d,path,na = "",num_threads = 1)
      cat(path,nrow(d),"rows\n")
    }
    save(bind_rows(details),"gene_gradients",TRUE)
    save(bind_rows(fits),"library_gradients")
    save(bind_rows(samples),"individual_gradients",TRUE)
    if (all(c("etv1","top1_2b") %in% names(groups))) {
      selected <- function(d) d$gid[d$parent_main & d$measured]
      common <- sort(intersect(selected(details$etv1),selected(details$top1_2b)),method = "radix")
      e <- colMeans(ratios$etv1[common, ])
      t <- colMeans(ratios$top1_2b[common, ])
      direct <- shared_difference(e,t,groups$etv1,groups$top1_2b)
      save(data.frame(contrast = "etv1_minus_top1_2b",panel = "parent_main",n_genes = length(common),direct),
           "gradient_direct")
    }
  }
}
