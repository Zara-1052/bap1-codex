# 17_introns/section_17i_same_genes.R
# Do Bap1 and external perturbations change intronic RNA at the same positions?
# Unit    A commonly measured gene, or a mean distal/proximal score in one library
# Inputs  17g adult and 17h FANS estimates, 17b and 16d counts, 16j memberships
# Outputs 16_external_rna/stages/*/raw_fans_bap1_gradient_*
# From research/R in mariner_env run   Rscript 17_introns/section_17i_same_genes.R

suppressPackageStartupMessages(library(dplyr))
source("17_introns/public_windows.R")
source("16_external_rna/block_sampling.R")
source("14_perturbations/library_scores.R")
out <- "16_external_rna/stages"
local <- "17_introns/tables"
parent <- read.delim(file.path(local,"gradient_genes.tsv.gz"),quote = "",na.strings = c("","NA"))
counts <- read.delim(file.path(local,"intron_pairs_sense.tsv.gz"))
lab <- rna_libraries("adult")$metadata
public <- external_windows("sense")
measures <- c("intronic_ratio","intronic_total","intronic_first","intronic_last")
seed <- 67291L

# 17i.1  Rebuild ratios directly without a library scaling factor
# The two half-fragment offsets are applied before dividing. The first and
# last three tenths contain disjoint reference sequence on both strands.
raw <- as.matrix(counts[lab$sample])
rownames(raw) <- counts$GeneID
first <- sum_tenths(counts,raw,parent$gid,0:2)
last <- sum_tenths(counts,raw,parent$gid,7:9)
lab_ratio <- log2(last$counts+.5)-log2(first$counts+.5)
external_ratio <- position_score(public)
response <- rowMeans(lab_ratio[,lab$condition == "mut"])-rowMeans(lab_ratio[,lab$condition == "ctrl"])
both <- first$bp > 0 & last$bp > 0 & is.finite(parent$intronic_ratio)
stopifnot(max(abs(response[both]-parent$intronic_ratio[both])) < 1e-6)
cat(sum(both),"genes with sequence in both end windows\n")

# 17i.2  Require the same measurements in every included comparison
# The provisional model uses only Etv1. The complete FANS model requires
# Top1/Top2b as well and consequently changes the Bap1 population.
for (stage in c("implementation_check","fans_provisional","fans_confirmed")) {
  folder <- file.path(out,stage)
  memberships <- read.delim(file.path(folder,"public_contrast_membership.tsv"))
  external <- data.table::fread(file.path(folder,"raw_fans_gene_gradients.tsv.gz"),data.table = FALSE,nThread = 1)
  panels <- if (stage == "fans_confirmed") c("etv1","top1_2b") else "etv1_provisional"
  common <- filter(parent,main,measured)
  for (panel in panels) {
    d <- filter(external,contrast == panel,measured) %>% select(gid,all_of(measures),measured) %>%
      rename_with(~paste0(panel,"_",.x),-gid)
    common <- inner_join(common,d,by = "gid",relationship = "one-to-one")
  }
  common <- mutate(common,block = paste0(chrom,":",floor((start+end)/2/5000000)))
  cat(stage,nrow(common),"common genes\n")
  groups <- list(all = rep(TRUE,nrow(common)),Brd = common$panel == "Brd",Etv = common$panel == "Etv",
                 Etv_up = common$panel == "Etv_up",other = common$panel == "other",
                 bap1_down = common$log2FoldChange <= -.5,bap1_up = common$log2FoldChange >= .5)
  stream <- pcg64(seed)
  correlations <- estimates <- records <- list()
  for (group in names(groups)) {
    d <- common[which(groups[[group]]), ]
    if (nrow(d) < 5L) next
    lab_score <- colMeans(lab_ratio[d$gid, ])
    change <- library_effect(lab_score,lab) %>% rename(effect = mut_minus_ctrl)
    estimates[[length(estimates)+1L]] <- data.frame(group,panel = "Bap1",n = nrow(d),change,
                       n_control = sum(lab$condition == "ctrl"),n_perturbed = sum(lab$condition == "mut"))
    for (panel in panels) {
      split <- sample_groups(memberships,panel)
      scores <- colMeans(external_ratio[d$gid, ])
      effect <- arm_comparison(scores[split$treated],scores[split$control])
      estimates[[length(estimates)+1L]] <- data.frame(group,panel,n = nrow(d),effect)
      for (measure in measures) {
        a <- d[[measure]]
        b <- d[[paste0(panel,"_",measure)]]
        i <- which(is.finite(a) & is.finite(b))
        if (length(i) < 5L) next
        draws <- block_draws(d$gid[i],d$block[i],stream)
        ci <- interval95(correlation_draws(a[i],b[i],draws)$r)
        header <- data.frame(group,panel,measure,n = length(i))
        correlations[[length(correlations)+1L]] <- data.frame(header,pearson = cor(a[i],b[i]),
                ci_low = ci[1],ci_high = ci[2],spearman = cor(a[i],b[i],method = "spearman"))
        records[[length(records)+1L]] <- data.frame(header,draws$record)
      }
    }

    # 17i.3  Compare the two external correlations within each block draw
    if (length(panels) == 2L) for (measure in measures[1:2]) {
      columns <- c(measure,paste0(panels,"_",measure))
      use <- d[complete.cases(d[columns]), ]
      if (nrow(use) < 5L) next
      x <- use[[columns[1]]]
      a <- use[[columns[2]]]
      b <- use[[columns[3]]]
      delta <- correlation_difference(use,x,a,b,stream)
      header <- data.frame(group,panel = "etv1_minus_top1_2b",measure,n = nrow(use))
      correlations[[length(correlations)+1L]] <- data.frame(header,pearson = cor(x,a)-cor(x,b),
                            ci_low = delta$interval[1],ci_high = delta$interval[2])
      records[[length(records)+1L]] <- data.frame(header,delta$record)
    }
  }
  prefix <- file.path(folder,"raw_fans_bap1_gradient_")
  readr::write_tsv(common,paste0(prefix,"common.tsv.gz"),na = "",num_threads = 1)
  readr::write_tsv(bind_rows(correlations),paste0(prefix,"correlations.tsv"),na = "")
  readr::write_tsv(bind_rows(estimates),paste0(prefix,"library_scores.tsv"),na = "")
  readr::write_tsv(bind_rows(records),paste0(prefix,"draws.tsv"))
  print(filter(bind_rows(correlations),group == "all"))
}
