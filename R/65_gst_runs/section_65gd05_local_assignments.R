# 65_gst_runs/section_65gd05_local_assignments.R
# Which GST genes have a local unmasked peak under both release definitions?
# Unit    One peak-to-gene assignment, then one of the 15,348 aligned gene records.
# Inputs  65ge09 restored records and calls, 65gd01, original GST annotations and masks.
# Outputs 65_gst_runs/tables/gene_releases/{local_inputs.rds,local_peaks.tsv.gz,
#         aug_local_genes.txt,local_gain_label_crosstab.tsv,local_members.tsv.gz,
#         local_universes.tsv,local_assignment_changes.tsv}.
# From research/R in mariner_env run
# Rscript 65_gst_runs/section_65gd05_local_assignments.R

source("65_gst_runs/gene_releases.R")
genes <- read_local("restored_assignments.rds")
masks <- chromosome_masks()
tables <- c("feb_lab","aug","feb_reannot")

# 1. Follow the peak that first overlaps Slx1b after the gene-end
# repair. GST [s,e] maps to BED [s−1,e). Retain intersections only
# with the gene that received the annotation.
select_local <- function(peaks) {
  p <- peaks[peaks$seqnames %in% autosomes & peaks$SYMBOL %in% genes$gene,]
  g <- match(p$SYMBOL,genes$gene)
  stopifnot(!anyNA(g))
  bed <- data.frame(chrom=p$seqnames,start=p$start-1L,end=p$end)
  p$gene_row <- g
  p$masked <- overlaps_bed(bed,masks$cre) | overlaps_bed(bed,masks$artifact)
  p$touches <- p$seqnames==genes$chrom[g] & p$start<=genes$end[g] & p$end>genes$start[g]
  p$keep <- !p$masked & p$touches
  p$gain <- p$FDR<threshold & p$Fold>0
  p
}
first <- select_local(release_peaks("feb_lab"))
print(subset(first,SYMBOL=="Slx1b"))
print(with(first,table(touches,masked,gain)))

# 2. Preserve a per-gene count, a tested indicator and gain status as
# separate fields. The counts also determine the strata in 65gd06.
assigned <- list(feb_lab=first,aug=select_local(release_peaks("aug")),
                 feb_reannot=select_local(release_peaks("feb_reannot")))
support <- function(p) {
  d <- genes[c("gene","chrom","start","end","width_bp","num_contexts","corrected_sites",
               "new_joint","mc_delta","hmc_delta","modc_delta")]
  d$n_local_clean <- tabulate(p$gene_row[p$keep],nrow(genes))
  d$gain_local <- tabulate(p$gene_row[p$keep & p$gain],nrow(genes))>0
  d
}
all <- lapply(assigned,support)
local <- lapply(all,function(d) d[d$n_local_clean>0,])
stopifnot(identical(all$feb_lab$n_local_clean,genes$n_local_clean),
          identical(all$feb_lab$gain_local,genes$gain_local_new))
for (name in names(local))
  cat(name,nrow(local[[name]]),"local genes,",sum(local[[name]]$gain_local),"with a gain\n")
write_precise(data.table::rbindlist(assigned,idcol="table"),file.path(releases_dir,"local_peaks.tsv.gz"))
writeLines(local$aug$gene,file.path(releases_dir,"aug_local_genes.txt"))

# 3. Compare the two peak definitions in exactly the same genes.
# The historical restricted comparison used only the February
# measurements on this common set. Include August on that set as well.
feb <- all$feb_lab
aug <- all$aug
members <- data.frame(gene=genes$gene,new_joint=genes$new_joint,
          measured_feb=feb$n_local_clean>0,measured_aug=aug$n_local_clean>0,
          feb_peaks=feb$n_local_clean,aug_peaks=aug$n_local_clean,
          feb_gain=feb$gain_local,aug_gain=aug$gain_local)
members$population <- with(members,ifelse(measured_feb & measured_aug,"both",
                            ifelse(measured_feb,"February only",ifelse(measured_aug,"August only","neither"))))
common <- members$population=="both"
cat("Same genes across definitions",sum(common),"\n")
local$feb_lab_restricted_to_aug_local <- feb[common,]
local$aug_restricted_to_feb_local <- aug[common,]
both <- members[common,]
joint <- as.data.frame(with(both,table(feb_gain,aug_gain)))
names(joint) <- c("Feb local gain","Aug local gain","n")
print(joint)
by_group <- do.call(rbind,lapply(split(members,members$population),function(d) {
   a <- d$measured_feb & d$feb_gain
   b <- d$measured_aug & d$aug_gain
   data.frame(population=d$population[1],n=nrow(d),joint=sum(d$new_joint),
       feb_gain=sum(a),feb_gain_joint=sum(a & d$new_joint),aug_gain=sum(b),aug_gain_joint=sum(b & d$new_joint),
       feb_other_joint=sum(d$measured_feb & !a & d$new_joint),
       feb_other=sum(d$measured_feb & !a))
}))
print(by_group)
reassigned <- data.frame(gene=genes$gene,old=feb$n_local_clean,updated=all$feb_reannot$n_local_clean,
                   old_gain=feb$gain_local,updated_gain=all$feb_reannot$gain_local)
different <- subset(reassigned,old!=updated | old_gain!=updated_gain)
cat(nrow(different),"changed local assignments after February reannotation\n")
write_precise(members,file.path(releases_dir,"local_members.tsv.gz"))
write_precise(joint,file.path(releases_dir,"local_gain_label_crosstab.tsv"))
write_precise(by_group,file.path(releases_dir,"local_universes.tsv"))
write_precise(different,file.path(releases_dir,"local_assignment_changes.tsv"))
saveRDS(local,file.path(releases_dir,"local_inputs.rds"))
cat("Saved all tested genes and both assignment choices in",releases_dir,"\n")
