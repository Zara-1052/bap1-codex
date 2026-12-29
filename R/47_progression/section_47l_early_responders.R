# 47_progression/section_47l_early_responders.R
# Which adult outcomes can be followed after selecting genes at P12?
# Unit: a vM25 gene body measured in both releases and at common CpGs.
# Inputs: 47b,d,e,j, 02–03 signals, 06a release row IDs, 08a refits,
# 10 adjusted Salmon estimates and 15 normal cell expression.
# Outputs: 47_progression/tables/switch_genes.{tsv.gz,rds}, RNA_matches.tsv.gz,
# early_selection.tsv.gz and histone_ranks.rds. Working directory: research/R
# Rscript 47_progression/section_47l_early_responders.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/decimal_input.R")
source("shared/precision.R")
source("47_progression/directions.R")
tables <- "47_progression/tables"
rna_tables <- "10_rna/tables"
markers <- c("ac","ub","me3","atac","k36me2","k36me3","ring")
external <- c("d4","d8","d14","wt_brd","etv","brd")
keys <- c("chrom","start","end","name")
data.table::setDTthreads(2L)
release <- tsv_decimal(file.path(tables,"release_comparison.tsv.gz"))
coding <- readRDS("47_progression/measurements/genes.rds")
genes <- coding$regions
bodies <- filter(release,analysis,!is.na(id))

# 1. The historical screen asks for both q-values below .05,
# lower 5mCG and higher 5hmCG in P12 mutants. A gene can pass that
# screen and still lack the 20 common dyads in the matched analysis.
early_calls <- release %>% filter(analysis,P12_both,P12_mc_delta<0,P12_hmc_delta>0)
excluded <- filter(early_calls,is.na(id))
print(count(early_calls,included=!is.na(id)))
print(excluded[keys])
write_precise(early_calls,file.path(tables,"early_selection.tsv.gz"))

# 2. The alternate P12 screen uses moderated arcsine q-values on
# per-pool fractions. Recover source row indices before subsetting.
# Keep all three sets of adjusted p-values alongside the original.
source_key <- tsv_decimal("06_reported_regions/historical/P12_genes.tsv.gz",keys) %>%
  mutate(source_idx=row_number()-1L)
models <- tsv_decimal("08_pool_models/historical/P12_genes_exact_models.tsv.gz",
                     c("source_idx","method","mark","q"))
stopifnot(!anyDuplicated(models[c("source_idx","method","mark")]))
early_q <- tidyr::pivot_wider(models,id_cols=source_idx,names_from=c(method,mark),
                               names_prefix="early_",values_from=q)
screen <- bodies %>% left_join(source_key,by=keys,relationship="one-to-one") %>%
  left_join(early_q,by="source_idx",relationship="one-to-one")
stopifnot(!anyNA(screen$source_idx),all(screen$source_idx %in% early_q$source_idx),
          !anyDuplicated(screen$id))

# 3. Make both DNA measures comparable in percentage points. Keep
# separate sign labels for each site set. The adult q-values and signs
# classify the outcome. They play no role in the P12 selection.
screen <- screen %>%
  mutate(across(ends_with("_delta"),~100*.x),
         P12_total_common=P12_mc_common+P12_hmc_common,
         adult_total_common=adult_mc_common+adult_hmc_common,
         early=joint_sign(P12_mc_delta,P12_hmc_delta),late=joint_sign(adult_mc_delta,adult_hmc_delta),
         early_raw=joint_sign(P12_mc_common,P12_hmc_common),late_raw=joint_sign(adult_mc_common,adult_hmc_common),
         early_class=early=="M-H+" & P12_both,
         adult_switch=late=="M+H-" & adult_both,
         adult_persist=late=="M-H+" & adult_both,
         secondary_class=early=="M-H+" & early_arcsine_mc<.05 & early_arcsine_hmc<.05,
         panel=case_when(early_class & adult_switch ~ "switch",
                         early_class & adult_persist ~ "persist",early_class ~ "other_early",
                         TRUE ~ "remaining"))
print(count(screen,panel,secondary_class))

# 4. Attach features in coding-panel order. Use reference CpGs per kb
# for density. The control change D is adult minus P12.
properties <- transmute(genes,id,ensembl,density=1000*nref/length,log_length=log2(length),overlapping_gene)
for (mark in c("mc","hmc")) {
  z <- tsv_decimal(file.path(tables,paste0("genes_",mark,".tsv.gz")))
  i <- match(genes$id,z$id)
  properties[[paste0("P12_",mark,"_mean")]] <- (z$yc[i]+z$ym[i])/2
  properties[[paste0("P12_",mark,"_base")]] <- z$yc[i]
  properties[[paste0("adult_",mark,"_base")]] <- z$ac[i]
  properties[[paste0("development_",mark)]] <- z$D[i]
}

# 5. Chromatin values have different library scales. Rank each track
# among all eligible bodies first. Compare mean percentile ranks only
# then. Tied values receive the mean rank.
tracks <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv") %>%
  filter(mark %in% markers,role=="primary") %>% arrange(mark,stage,.locale="C")
measured <- read_panel("genes")
stopifnot(identical(measured$gene_id,genes$id))
eligible <- coding$populations$genes
percentile <- function(x) rank(x,na.last="keep",ties.method="average")/sum(!is.na(x))*100
ranks <- vapply(measured[eligible,tracks$track],percentile,numeric(sum(eligible)))
rownames(ranks) <- genes$id[eligible]
saveRDS(ranks,file.path(tables,"histone_ranks.rds"))
track_sets <- distinct(tracks,mark,stage)
# The historical sign counts are sensitive to the accumulation order
# at an exact rank tie. Reproduce the original ordered double addition
# here. Section 47l2 computes tied ranks with an integer numerator.
mean_percentage <- function(track_ids)
  Reduce("+",as.data.frame(ranks[,track_ids,drop=FALSE]))/length(track_ids)
for (row in seq_len(nrow(track_sets))) {
  set <- track_sets[row,]
  group <- filter(tracks,mark==set$mark,stage==set$stage)
  ctrl <- group$track[group$condition=="ctrl"]
  mut <- group$track[group$condition=="mut"]
  stopifnot(length(ctrl)>0,length(mut)>0)
  delta <- rep(NA_real_,nrow(genes))
  delta[eligible] <- mean_percentage(mut)-mean_percentage(ctrl)
  properties[[paste(set$stage,set$mark,sep="_")]] <- delta
}

# 6. Day 14 after labeling at P6 is approximately P20. The late
# normal score is log2 of external H3K27ac plus a 0.01 offset. A second
# predictor asks about timing relative to day 4 in the same study.
control <- filter(tsv_decimal(file.path(tables,"reference_signal.tsv.gz")),panel=="genes")
stopifnot(identical(control$id,genes$id))
for (label in external) properties[[label]] <- log2(control[[label]]+.01)
properties$ac_timing <- properties$d14-properties$d4

# 7. A stable ID alone need not join the same genomic feature in the
# RNA annotation. Require the same chromosome and strand and at least
# half of each body shared. Keep the reason each record is absent.
matches <- list()
for (stage in c("P12","adult")) {
  rna <- tsv_decimal(file.path(rna_tables,paste0("salmon_",tolower(stage),"_adjusted_genes.tsv")))
  stopifnot(!anyDuplicated(rna$gene_id_unversioned))
  idx <- match(genes$ensembl,rna$gene_id_unversioned)
  values <- rna[idx,]
  overlap <- pmax(0,pmin(genes$end,values$end)-pmax(genes$start,values$start))
  fraction <- overlap/pmax(genes$length,values$end-values$start)
  reason <- case_when(is.na(idx) ~ "absent ID",genes$chrom!=values$chrom ~ "chromosome",
         genes$strand!=values$strand ~ "strand",is.na(fraction) | fraction<.5 ~ "overlap",
         is.na(values$baseMean) | values$baseMean<10 ~ "expression",
         is.na(values$log2FoldChange) ~ "missing estimate",TRUE ~ "eligible")
  ok <- reason %in% c("eligible","missing estimate")
  properties[[paste0(stage,"_RNA")]] <- ifelse(ok,values$log2FoldChange,NA_real_)
  properties[[paste0(stage,"_RNAq")]] <- ifelse(ok,values$padj,NA_real_)
  properties[[paste0(stage,"_mean")]] <- ifelse(ok,values$baseMean,NA_real_)
  matches[[stage]] <- data.frame(stage,id=genes$id,rna_id=values$gene_id,overlap,fraction,
                              baseMean=values$baseMean,reason)
}
rna_links <- bind_rows(matches)
print(count(rna_links,stage,reason))
write_precise(rna_links,file.path(tables,"RNA_matches.tsv.gz"))

# 8. An independent reference identifies normal granule-cell
# expression and its specificity. Missing external measurements
# remain missing until a comparison explicitly requires that marker.
expr <- tsv_decimal("15_cell_identity/tables/sepp_gene_reference.tsv.gz",
                c("gid","adult_GC_defined_mean_gc_cpm","adult_GC_defined_specificity"))
stopifnot(!anyDuplicated(expr$gid))
i <- match(properties$ensembl,expr$gid)
properties$normal <- log2(.5+expr$adult_GC_defined_mean_gc_cpm[i])
properties$gc_specificity <- expr$adult_GC_defined_specificity[i]
stopifnot(all(screen$id %in% properties$id))
followed <- left_join(screen,properties,by="id",relationship="one-to-one")
print(followed %>% filter(name=="Xkr4") %>%
   dplyr::select(name,id,source_idx,early,late,early_class,d14,adult_hmc_common,adult_RNA,panel))
saveRDS(followed,file.path(tables,"switch_genes.rds"))
write_precise(followed,file.path(tables,"switch_genes.tsv.gz"),10)
cat(nrow(followed),"genes and both P12 masks saved in",tables,"\n")
