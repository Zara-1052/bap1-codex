# 97_rna_discussion/section_97r07_local_dna_effects.R
# Which measured DNA change accompanies a local GST gain?
# Unit    One restored gene-body interval, then one sex-and-batch pair of pools.
# Inputs  65ge09–11 restored assignments and pools, 66t2 selected export, 65gg05 DNA calls.
# Outputs 97_rna_discussion/tables/gst_{selection.tsv,restored_changes.tsv,
#         pool_effects.tsv,local_magnitudes.tsv}.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r07_local_dna_effects.R

source("shared/precision.R")
out <- "97_rna_discussion/tables"
input <- "65_gst_exposure/tables"
old <- read.delim(file.path(input,"old_genes.tsv.gz"))
export <- read.delim("66_noncg/tables/legacy86/selected_gene_matrix.tsv.gz")
dna <- read.delim("65_gst_genes/tables/coord_definition_membership.tsv.gz")
restored <- readRDS(file.path(input,"restored_assignments.rds"))
pairs <- read.delim(file.path(input,"restored_pairs.tsv"))
samples <- read.delim("07_regional_counts/tables/adult_samples.tsv")
threshold <- .05

# 1. The GST export followed the DNA significance filter. Its missing
# values therefore have information about selection. Count the missing
# joint DNA calls and the master rows lost in the symbol join separately.
call <- with(dna,dmr_qvalue_mc<threshold & dmr_qvalue_hmc<threshold &
                  mod_difference_mc>0 & mod_difference_hmc<0)
stopifnot(all(export$dmr_qvalue<threshold),!anyDuplicated(export$gene),
          all((old$gene %in% export$gene)==old$available),all(call==dna$coordinated))
selection <- data.frame(selected_for_export=nrow(export),in_master=sum(export$gene %in% old$gene),
  master_size=nrow(old),unmeasured=sum(!old$available),all_joint=sum(call),
  recorded=sum(old$coordinated),not_in_original_joint=sum(call & !dna$recorded))
print(selection)
print(export$gene[!export$gene %in% old$gene])
write_precise(selection,file.path(out,"gst_selection.tsv"))

# 2. A local gene needs a clean, assigned peak overlapping the same
# gene interval. The terminal base enters after the 09c coordinate
# correction. A changed interval and a changed DNA test are distinct.
changed <- restored[restored$any_local_clean!=restored$any_local_new |
                      restored$old_joint!=restored$new_joint,
                    c("gene","chrom","start","end","any_local_clean","any_local_new",
                      "GST_local_clean_gain","gain_local_new","old_joint","new_joint")]
print(changed)
write_precise(changed,file.path(out,"gst_restored_changes.tsv"))
genes <- restored[restored$any_local_new,]
gain <- genes$gain_local_new
stopifnot(all(genes$n_local_clean>=1L),all(table(samples$sex,samples$batch,samples$condition)==1L))

# 3. Compare continuous mutant-minus-control changes with one vote
# per gene. Repeat under chromosome omission. The total modified
# numerator includes untyped modified C in addition to 5mC and 5hmC.
marks <- c("mc","hmc","modc")
summary <- list()
for (mark in marks) {
  delta <- genes[[paste0(mark,"_delta")]]
  contrast <- function(keep) mean(delta[keep & gain])-mean(delta[keep & !gain])
  value <- contrast(rep(TRUE,nrow(genes)))
  omitted <- vapply(paste0("chr",1:19),function(chr) contrast(genes$chrom!=chr),0)
  width <- qt(.975,18)*sqrt(18/19*sum((omitted-mean(omitted))^2))

  # 4. A different interval treats the four matched pool pairs as the
  # observations. Check every pair against the eight actual library IDs.
  group <- pairs[pairs$mark==mark,]
  ctrl <- match(group$control,samples$sample_id)
  mut <- match(group$mutant,samples$sample_id)
  stopifnot(nrow(group)==4L,!anyNA(c(ctrl,mut)),all(samples$condition[ctrl]=="control"),
            all(samples$condition[mut]=="mutant"),all(samples$sex[ctrl]==samples$sex[mut]),
            all(samples$batch[ctrl]==samples$batch[mut]))
  difference <- group$gain_mean-group$other_mean
  pool_half <- qt(.975,3)*sd(difference)/sqrt(length(difference))
  stopifnot(abs(mean(difference)-value)<1e-10)
  summary[[mark]] <- data.frame(mark,gains=sum(gain),other=sum(!gain),
       change_gains=mean(delta[gain]),change_other=mean(delta[!gain]),gap=value,
       chrom_lo=value-width,chrom_hi=value+width,pool_lo=mean(difference)-pool_half,
       pool_hi=mean(difference)+pool_half,pairs_positive=sum(difference>0))
}
effects <- do.call(rbind,summary)
print(effects)
write_precise(pairs,file.path(out,"gst_pool_effects.tsv"))
write_precise(effects,file.path(out,"gst_local_magnitudes.tsv"))
cat("Saved summaries for",nrow(genes),"local genes and",nrow(samples),"pools in",out,"\n")
