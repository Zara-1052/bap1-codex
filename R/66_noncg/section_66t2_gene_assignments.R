# 66_noncg/section_66t2_gene_assignments.R
# How did the 5mCG screen restrict the earlier gene-level GST comparison?
# Unit  one adult gene symbol, with every tested GST peak retained for review
# Inputs  06e adult DMR calls, 66q1 annotated GST, 66t1 knownGene BigWig means
# Outputs  66_noncg/tables/legacy86/{gst_assignment.rds,selected_gene_matrix.tsv.gz,
#          GST_genes.tsv.gz,all_genes.tsv.gz,eligible_CH.tsv.gz,cohorts.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66t2_gene_assignments.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy86"
genes <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
mc <- as.data.table(genes$adult_mc)
hmc <- as.data.table(genes$adult_hmc)
peaks <- readRDS("66_noncg/tables/legacy56/dmr_assignments.rds")$peaks
ub <- fread(file.path(out,"gene_ub.tsv.gz"))
cutoff <- .05
stopifnot(!anyDuplicated(mc$gene),!anyDuplicated(hmc$gene),!anyDuplicated(ub$symbol))

# 66t2.1  Keep the nearest peak and two averages as separate quantities
# A nearest-peak significance gate can have a different direction from
# either average. The weighted mean uses positive values of Conc as is.
named <- peaks[!is.na(SYMBOL) & SYMBOL != ""]
missing <- peaks[is.na(SYMBOL) | SYMBOL == ""]
gene <- named[,{
    j <- which.min(abs(distanceToTSS))
    stopifnot(length(j) == 1L)
    ok <- is.finite(Fold) & is.finite(Conc) & Conc > 0
    mean_fold <- mean(Fold,na.rm = TRUE)
    weighted <- if (any(ok)) sum(Fold[ok] * Conc[ok]) / sum(Conc[ok]) else mean_fold
    .(mecp2_n_peaks = .N,measured_conc = sum(ok),nearest = input_row[j],
      nearest_ties = sum(abs(distanceToTSS) == abs(distanceToTSS[j]),na.rm = TRUE),
      mecp2_nearest_fold = Fold[j],mecp2_nearest_fdr = FDR[j],simple = mean_fold,weighted,
      any_sig = any(FDR < cutoff),any_gain = any(FDR < cutoff & Fold > 0),
      any_loss = any(FDR < cutoff & Fold < 0))
}, by = .(gene = SYMBOL)]
print(gene[gene == "Grip2"])
print(named[SYMBOL == "Grip2",.(input_row,Chr,Start,End,Conc,Fold,FDR,distanceToTSS)])
cat(nrow(missing),"unassigned peaks,",nrow(gene),"symbols and",sum(gene$nearest_ties > 1),"nearest ties\n")
write_precise(gene,file.path(out,"GST_genes.tsv.gz"))

# 66t2.2  The old gene correlation file required a significant mCG DMR
# before exporting the simple mean and nearest peak. Restricting a later
# join to this file drops other tested genes even when they have GST gains.
eligible <- mc[significant == TRUE,.(gene,chr,start,end,mod_difference,dmr_qvalue,dmr_category = direction)]
selected <- gene[eligible,on = "gene",nomatch = 0L]
selected[, mecp2_mean_fold := simple]
setorder(selected,dmr_qvalue)
write_precise(selected,file.path(out,"selected_gene_matrix.tsv.gz"))

# 66t2.3  Also recreate the wider any-peak comparison behind the Fisher
# label. No significant 5mCG call does not imply unchanged methylation.
coordinated <- intersect(mc[significant & mod_difference > 0,gene],hmc[significant & mod_difference < 0,gene])
all <- mc[,.(gene,mc_significant = significant,mc_hyper = significant & mod_difference > 0)]
all[, `:=`(coordinated = gene %in% coordinated,
           mecp2_bound = gene %in% named$SYMBOL,
           mecp2_sig_change = gene %in% named[FDR < cutoff,SYMBOL],
           mecp2_sig_up = gene %in% named[FDR < cutoff & Fold > 0,SYMBOL])]
write_precise(all,file.path(out,"all_genes.tsv.gz"))
support <- all[mecp2_bound == TRUE]
overlap <- table(support$mc_significant,support$mecp2_sig_up)
dependence <- fisher.test(overlap)
print(overlap)
write_precise(data.table(test = "sig_mC_x_sig_MeCP2_up",n_genes_tested = nrow(support),
              both_sig = overlap[2,2],mc_only = overlap[2,1],mecp2_only = overlap[1,2],neither = overlap[1,1],
              fisher_OR = unname(dependence$estimate),fisher_pvalue = dependence$p.value),file.path(out,"dependence.tsv"))
cascade <- data.table(category = c("Gene bodies tested","Significant 5mC change (q<0.05)",
    "5mC Hypermethylated (mut > ctrl)","5mC Hypomethylated (mut < ctrl)","Coordinated (mC up / hmC down)",
    "Genes with any MeCP2 peak","Genes with sig MeCP2 change (FDR<0.05)","Genes with sig MeCP2 Up",
    "mC Hyper + any MeCP2 peak","mC Hyper + sig MeCP2 Up"),
    n = c(nrow(all),sum(mc$significant),sum(all$mc_hyper),sum(mc$significant & mc$mod_difference < 0),
        length(coordinated),nrow(gene),sum(gene$any_sig),sum(gene$any_gain),
        sum(all$mc_hyper & all$mecp2_bound),sum(all$mc_hyper & all$mecp2_sig_up)))
cascade[, n_in_tested := n]
cascade[6:8,n_in_tested := c(sum(all$mecp2_bound),sum(all$mecp2_sig_change),sum(all$mecp2_sig_up))]
cascade[, `:=`(pct_of_tested = 100 * n / nrow(all),pct_within_tested = 100 * n_in_tested / nrow(all))]
print(cascade)
write_precise(cascade,file.path(out,"cohorts.tsv"))

# 66t2.4  Restore the input precision of the nearest-peak export
# The earlier table used four decimal places for the Fold and three
# significant figures for FDR. Recover the source peak by position.
candidates <- support[mecp2_sig_up & !mc_significant,gene]
chosen <- gene[gene %in% candidates]
linked <- peaks[chosen$nearest]
candidate_mc <- mc[match(chosen$gene,gene)]
stopifnot(identical(linked$SYMBOL,chosen$gene),identical(candidate_mc$gene,chosen$gene))
detail <- data.table(gene = chosen$gene,mecp2_nearest_fold = round(linked$Fold,4),
    mecp2_nearest_fdr = signif(linked$FDR,3),mecp2_peak_chr = linked$Chr,
    mecp2_peak_start = linked$Start,mecp2_peak_end = linked$End,
    mecp2_annotation = sub("^Promoter.*","Promoter",linked$annotation),
    mc_ctrl = round(candidate_mc$mean_mod_group1,4),mc_mut = round(candidate_mc$mean_mod_group2,4),
    mc_difference = round(candidate_mc$mod_difference,4),mc_qvalue = round(candidate_mc$dmr_qvalue,4))
setorder(detail,gene)
write_precise(detail,file.path(out,"eligible_CH.tsv.gz"))

# 66t2.5  Locate switches and distinguish a missing test from a failed test
# The earlier script pooled both categories. Keep that class, then show
# the full available population without the preliminary 5mCG restriction.
classify <- function(fdr,fold) fcase(fdr < cutoff & fold > 0,"MeCP2 Up",fdr < cutoff & fold < 0,"MeCP2 Down",
                                        default = "Not Significant")
matrix <- gene[ub,on = .(gene = symbol)]
matrix[, tested_mc := gene %in% all$gene]
matrix[, restricted := gene %in% selected$gene]
matrix[, mecp2_mean_fold := fifelse(restricted,weighted,NA_real_)]
matrix[, selected_fdr := fifelse(restricted,mecp2_nearest_fdr,NA_real_)]
matrix[, `:=`(simple_status = classify(selected_fdr,simple),
             weighted_status = classify(selected_fdr,weighted),
             full_status = classify(mecp2_nearest_fdr,weighted),
             any_gain_without_mc = gene %in% candidates)]
matrix[, available := !is.na(mecp2_nearest_fdr)]
stopifnot(!any(matrix$weighted_status == "MeCP2 Up" & matrix$any_gain_without_mc))
print(matrix[simple_status != weighted_status,.(gene,simple,weighted,gb_log2fc,simple_status,weighted_status)])
print(matrix[is.finite(gb_log2fc),.N,by = .(weighted_status,full_status,available)])
saveRDS(list(gene = gene,restricted = selected,matrix = matrix,unassigned = missing$input_row,
             selected = detail),file.path(out,"gst_assignment.rds"))
cat("Saved all GST assignments and the two historical populations under",out,"\n")
