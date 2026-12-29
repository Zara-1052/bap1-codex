# 17_introns/section_17g_adult_gradient.R
# Does the adult mutant lose more intronic RNA at the 3' end than at the 5' end?
# Unit    A gene and biological library, summarized within each panel
# Inputs  17b/c fragment counts, 10d/e normalized RNA and size factors, 19e common genes
# Outputs 17_introns/tables/gradient_{genes,deciles,ranks,effects,libraries} and eligibility
# From research/R in mariner_env run   Rscript 17_introns/section_17g_adult_gradient.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("19_long_genes/assays.R")
source("17_introns/intronic_windows.R")
out <- "17_introns/tables"
rna <- "10_rna/tables"
minimum_bp <- 5000L
variants <- c("intron_pairs_sense","intron_sense","intron_pairs_no_clip_or_insertion","intron_pairs_overlap")
samples <- read_long(file.path(rna,"public_rnaseq_biology.tsv")) %>% filter(stage == "adult") %>%
  arrange(condition,public_name)
labels <- samples$public_name
# At low coverage a change indistinguishable from numerical zero can
# acquire a different sign. Keep both the ordinary R precision check and
# the historical numerical primitives in view for the diagnostic rows.
np <- reticulate::import("numpy",convert = FALSE)
pd <- reticulate::import("pandas",convert = FALSE)
imported_log <- function(x) {
  x[!is.finite(x)] <- NaN
  result <- reticulate::py_to_r(np$log2(x))
  stopifnot(max(abs(result-log2(x)),na.rm = TRUE) < 1e-12)
  result
}
factors <- reticulate::py_to_r(pd$read_table(file.path(rna,"adult_te_size_factors.tsv")))
factors <- factors[match(labels,factors$sample), ]
stopifnot(all(tolower(factors$condition) == samples$condition))
size <- factors$size_factor
introns <- read_long(file.path(out,"intron_pairs_sense.tsv.gz"))
gids <- unique(introns$gid)
genes <- read_long(file.path(rna,"salmon_adult_adjusted_genes.tsv")) %>%
  rename(gid = gene_id_unversioned,name = gene_symbol)
genes <- genes[match(gids,genes$gid), ]
long <- read_long("19_long_genes/tables/lab100_genes.tsv.gz")
stopifnot(identical(genes$gid,gids))

# 17g.1  Define the comparison population before filtering on intronic reads
# The unselected reference consists of eligible genes in none of the three
# long-transcript panels. The moderate-length comparator uses 30–100 kb.
features <- select(long,gid,panel,brd4_loss,etv1_loss,etv1_gain,changed_parent,main,d14_signal,
                    adult_share_diff,adult_hmc_diff,adult_mc_diff,adult_exons_diff,adult_ac_diff,adult_enh_diff)
data <- genes %>% mutate(length = end-start) %>% left_join(features,by = "gid",relationship = "one-to-one") %>%
  mutate(long = length >= 100000,eligible = main %in% TRUE,benchmark = eligible & panel == "other",
         sensitivity = long & baseMean >= 10 & is.finite(log2FoldChange) & changed_parent %in% FALSE,
         middle = !long & baseMean >= 10 & is.finite(log2FoldChange)) %>% relocate(gid)
stopifnot(all(!is.na(data$panel[data$long])))
primary <- data$eligible
other <- data$benchmark
down <- data$log2FoldChange <= -.5
up <- data$log2FoldChange >= .5
q05 <- is.finite(data$padj) & data$padj < .05
reference <- quantile(data$d14_signal[other],c(.2,.8),na.rm = TRUE)
groups <- list(all_long = primary,secondary = other,all_coding_RNA = data$sensitivity,
  moderate_length = data$middle,Brd = primary & data$panel == "Brd",Etv = primary & data$panel == "Etv",
  Etv_up = primary & data$panel == "Etv_up",all_Brd = primary & data$brd4_loss,all_Etv = primary & data$etv1_loss,
  down_half = other & down,up_half = other & up,small = other & abs(data$log2FoldChange) < .1,
  down_half_q = other & down & q05,up_half_q = other & up & q05,
  shorter_long = other & data$length < 200000,huge = other & data$length >= 400000,
  normal_low = other & data$d14_signal <= reference[1],normal_high = other & data$d14_signal > reference[2],
  "strand_+" = primary & data$strand == "+","strand_-" = primary & data$strand == "-")
groups <- lapply(groups,function(x) x %in% TRUE)
print(vapply(groups,sum,integer(1)))
comparisons <- list(c("Brd","Etv"),c("down_half","up_half"),c("down_half","small"),
                    c("normal_high","normal_low"),c("huge","shorter_long"),c("all_long","moderate_length"))
adult_assay <- function(name,x) {
  a <- assay(name,"adult","adult","log2",labels,samples$condition == "mut",category_matrix(samples$age_days),x)
  design <- a$design
  beta <- reticulate::py_to_r(np$linalg$solve(crossprod(design),t(design)))
  original <- as.numeric(reticulate::py_to_r(np$matmul(np$asfortranarray(x),beta[1, ])))
  stopifnot(max(abs(a$change-original),na.rm = TRUE) < 1e-12)
  a$change <- original
  a
}

# 17g.2  Calculate one gradient on the log2 scale
# A decrease of distal relative to proximal RNA gives a negative value.
# Adding the pseudocount precedes library scaling, which then cancels from
# the within-gene difference. Require enough sequence and reads at both ends.
window_measures <- function(counts,annotation,ends,minimum,prior) {
  definition <- end_windows[[ends]]
  a <- sum_tenths(annotation,counts,gids,definition$first)
  b <- sum_tenths(annotation,counts,gids,definition$last)
  total <- sum_tenths(annotation,counts,gids,0:9)
  first <- window_log_counts(a$counts,prior,size,imported_log)
  last <- window_log_counts(b$counts,prior,size,imported_log)
  log_total <- window_log_counts(total$counts,prior,size,imported_log)
  keep <- a$bp >= minimum_bp & b$bp >= minimum_bp &
          rowMeans(a$counts) >= minimum & rowMeans(b$counts) >= minimum
  if (prior == 0) keep <- keep & rowSums(a$counts == 0 | b$counts == 0) == 0
  measures <- list(first = adult_assay("first",first),last = adult_assay("last",last),
                   ratio = adult_assay("ratio",last-first),total = adult_assay("total",log_total))
  difference <- measures$last$change-measures$first$change
  stopifnot(all(abs(difference[keep]-measures$ratio$change[keep]) < 1e-10))
  detail <- data.frame(bp_first = a$bp,bp_last = b$bp,mean_first = rowMeans(a$counts),mean_last = rowMeans(b$counts),
                       measured = unname(keep))
  list(measures = measures,detail = detail)
}
read_measurement <- function(name) {
  d <- read_long(file.path(out,paste0(name,".tsv.gz")))
  stopifnot(setequal(d$gid,gids),!anyNA(d[labels]))
  x <- as.matrix(d[labels])
  rownames(x) <- d$GeneID
  list(annotation = select(d,GeneID,gid,decile,length),counts = x)
}
first <- read_measurement(variants[1])
principal <- window_measures(first$counts,first$annotation,"main",10,.5)
per_gene <- bind_cols(data,principal$detail)
for (metric in names(principal$measures)) per_gene[[paste0("intronic_",metric)]] <- principal$measures[[metric]]$change
print(filter(per_gene,name %in% c("Mef2c","Wwox","Slc16a7","Rbfox1")) %>%
        select(gid,name,panel,measured,intronic_first,intronic_last,intronic_ratio,log2FoldChange))
write_long(per_gene,file.path(out,"gradient_genes.tsv.gz"),digits = 9L)
measured <- filter(per_gene,measured,benchmark)
terms <- c("log2FoldChange","intronic_first","intronic_last","intronic_ratio","intronic_total",
           "adult_share_diff","adult_enh_diff","adult_ac_diff","length")
ranks <- cor(measured[terms],method = "spearman",use = "pairwise.complete.obs")
write_long(data.frame(measure = rownames(ranks),ranks),file.path(out,"gradient_ranks.tsv"))

# 17g.3  A profile across all ten deciles requires stricter complete support
# Require 1 kb of sequence and three mean observations in each tenth.
# The second profile subtracts the first three decile means within library.
deciles <- lapply(0:9,function(j) sum_tenths(first$annotation,first$counts,gids,j))
complete <- Reduce("&",lapply(deciles,function(d) d$bp >= 1000 & rowMeans(d$counts) >= 3))
profiles <- list()
for (panel in names(groups)) {
  use <- groups[[panel]] & complete
  if (sum(use) < 4L) next
  profile <- t(vapply(deciles,function(x) colMeans(window_log_counts(x$counts[use, ],.5,size)),numeric(length(labels))))
  reference <- colMeans(profile[1:3, ])
  fit <- adult_assay("decile",profile)
  for (j in 1:10) for (metric in c("raw","minus5")) {
    score <- profile[j, ]
    if (metric == "minus5") score <- score-reference
    profiles[[length(profiles)+1L]] <- data.frame(panel,decile = j-1L,n = sum(use),metric,estimate_score(fit,score))
  }
}
write_long(bind_rows(profiles),file.path(out,"gradient_deciles.tsv.gz"),digits = 9L)

# 17g.4  Main effects compare mutant and control libraries, with adult age
# strata. The number of genes describes a score, never its residual degrees
# of freedom. For each two-panel comparison subtract within each library.
summarize_windows <- function(comparison,definition) {
  scores <- fits <- list()
  keep <- comparison$detail$measured
  for (panel in names(groups)) {
    use <- groups[[panel]] & keep
    if (sum(use) < 3L) next
    for (metric in names(comparison$measures)) {
      a <- comparison$measures[[metric]]
      value <- colMeans(a$x[use, ,drop = FALSE])
      result <- estimate_score(a,value)
      changes <- a$change[use]
      stopifnot(abs(result$estimate-mean(changes)) < 1e-10)
      scores[[length(scores)+1L]] <- data.frame(panel,metric,sample = labels,genotype = samples$condition,
        score = unname(value),definition,row.names = NULL)
      fits[[length(fits)+1L]] <- data.frame(definition,panel,metric,available = sum(groups[[panel]]),n = sum(use),
         result,median = median(changes),positive = sum(changes > 0),negative = sum(changes < 0))
    }
  }
  for (pair in comparisons) {
    left <- keep & groups[[pair[1]]]
    right <- keep & groups[[pair[2]]]
    if (min(sum(left),sum(right)) < 3L) next
    for (metric in names(comparison$measures)) {
      a <- comparison$measures[[metric]]
      difference <- colMeans(a$x[left, ])-colMeans(a$x[right, ])
      fits[[length(fits)+1L]] <- data.frame(definition,panel = paste(pair,collapse = "_minus_"),metric,
          n = sum(left),n_other = sum(right),estimate_score(a,difference))
    }
  }
  list(fits = bind_rows(fits),scores = bind_rows(scores))
}

# 17g.5  Keep the original full-overlap filter as a historical sensitivity
# The alternative pair classes and the endpoint, depth and offset changes
# each alter only one part of the definition.
all_models <- all_scores <- eligibility <- list()
for (variant in variants) {
  raw <- read_measurement(variant)
  settings <- data.frame(ends = "main",minimum = 10,pseudocount = .5)
  if (variant == "intron_pairs_sense") settings <- bind_rows(settings,
      data.frame(ends = names(end_windows)[-1],minimum = 10,pseudocount = .5),
      data.frame(ends = "main",minimum = c(3,25,50,100),pseudocount = .5),
      data.frame(ends = "main",minimum = 10,pseudocount = c(0,2)))
  for (i in seq_len(nrow(settings))) {
    definition <- data.frame(settings[i, ],variant,row.names = NULL)
    comparison <- window_measures(raw$counts,raw$annotation,definition$ends,definition$minimum,definition$pseudocount)
    result <- summarize_windows(comparison,definition)
    all_models[[length(all_models)+1L]] <- result$fits
    all_scores[[length(all_scores)+1L]] <- result$scores
    eligibility[[length(eligibility)+1L]] <- data.frame(definition,gid = gids,comparison$detail,row.names = NULL)
    cat(variant,definition$ends,definition$minimum,definition$pseudocount,sum(comparison$detail$measured),"genes\n")
  }
}
write_long(bind_rows(all_models),file.path(out,"gradient_effects.tsv.gz"),digits = 10L)
write_long(bind_rows(all_scores),file.path(out,"gradient_libraries.tsv.gz"),digits = 10L)
write_long(bind_rows(eligibility),file.path(out,"gradient_eligibility.tsv.gz"))
