# 65_gst_exposure/section_65ge09_restore_gene_end.R
# Which joint DNA calls, local GST peaks and gene comparisons change at the restored gene end?
# Unit    An aligned adult DNA gene, then each overlapping assigned GST peak.
# Inputs  65ge04, 07c restored gene records, 09c calls, 66q1 measured peaks and masks.
# Outputs 65_gst_exposure/tables/{restored_assignments.rds,restored_links.tsv.gz,
#         endpoint_changes.tsv,endpoint_summary.tsv,updated_gst.tsv,gst_genes.tsv.gz}.
# From research/R in mariner_env run
# Rscript 65_gst_exposure/section_65ge09_restore_gene_end.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("65_gst_exposure/local_inputs.R")
old <- read_local("eligibility_analyzed.tsv.gz")
tests <- read_gst("gene_equivalence.tsv.gz",revised)
counts <- new_genes()
masks <- chromosome_masks()
peaks <- gst_input()
inspect <- "Slx1b"

# 1. First link the two versions with the old interval key. The Gene
# BED had dropped the terminal GTF base. Change the end only after
# confirming that the old joint calls agree on these precise rows.
current <- tests %>% transmute(gene=name,chrom,start,end,exclusive_end,source_idx,
    old_joint=original_joint,new_joint,mc_delta,hmc_delta,modc_delta)
d <- old %>% select(-mc_delta,-hmc_delta,-modc_delta) %>%
  left_join(current,by=region_key,relationship="one-to-one")
stopifnot(!anyNA(d$new_joint),all(d$edge_opposed==d$old_joint),
          all(d$exclusive_end==d$end+1L))
idx <- match(d$source_idx,counts$source_idx)
stopifnot(!anyNA(idx),!anyDuplicated(idx),all(counts$archived[idx]),
        all(d$gene==counts$name[idx]),all(d$exclusive_end==counts$exclusive_end[idx]))
d$corrected_sites <- counts$corrected_sites[idx]
d$end <- d$exclusive_end
d$width_bp <- d$end-d$start
stopifnot(all(d$start<d$kr_end & d$end>=d$kr_start),
          all(d$start<d$gst_gene_end & d$end>=d$gst_gene_start))
print(with(d,table(old_joint,new_joint)))

# 2. Repeat the mask and all genomic intersections, including peaks
# assigned to other genes. Compare the local support to a separate
# match within symbol using coordinate inequalities.
p <- peaks %>% filter(seqnames %in% autosomes,SYMBOL %in% d$gene)
gene_ranges <- as_bed_ranges(d)
peak_ranges <- GRanges(p$seqnames,IRanges(p$start,p$end))
bad <- as_bed_ranges(do.call(rbind,masks))
ok <- !overlapsAny(gene_ranges,bad)
valid <- !overlapsAny(peak_ranges,bad)
if (any(!ok)) {print(d[!ok,region_key]);stop("New DNA overlap with exclusion mask")}
all <- findOverlaps(gene_ranges,peak_ranges)
i <- queryHits(all)
j <- subjectHits(all)
gain <- with(p,FDR<threshold & Fold>0)
pairs <- data.frame(gene=d$gene[i],assigned=p$SYMBOL[j],peak_row=p$input_row[j],
        same=d$gene[i]==p$SYMBOL[j],valid=valid[j],gain=gain[j],
        overlap=pmin(d$end[i],p$end[j])-pmax(d$start[i],p$start[j]-1L))
kept <- pairs$same & pairs$valid
d$n_local_clean <- tabulate(i[kept],nrow(d))
d$any_local_new <- d$n_local_clean>0
d$gain_local_new <- tabulate(i[kept & pairs$gain],nrow(d))>0
u <- match(p$SYMBOL,d$gene)
touches <- p$seqnames==d$chrom[u] & p$start<=d$end[u] & p$end>d$start[u]
stopifnot(all(d$n_local_clean==tabulate(u[valid & touches],nrow(d))),
          setequal(d$gene[d$gain_local_new],p$SYMBOL[valid & touches & gain]))
print(with(d,table(any_local_clean,any_local_new)))
print(with(d,table(GST_local_clean_gain,gain_local_new)))
print(subset(pairs,gene==inspect & same))
write_precise(pairs,file.path(local_tables,"restored_links.tsv.gz"))
saveRDS(d,file.path(local_tables,"restored_assignments.rds"))

# 3. Distinguish altered assignment, altered DNA decision and altered
# number of tested CpGs. A new call can arise through refitting even
# if the locus itself has no additional CpG.
changes <- d %>% transmute(gene,chrom,start,end,old_sites=new_sites,corrected_sites,
    old_peaks=old$n_local_clean,new_peaks=n_local_clean,
    old_gain=GST_local_clean_gain,new_gain=gain_local_new,old_joint,new_joint,
    local_changed=any_local_clean!=any_local_new,sites_changed=new_sites!=corrected_sites,
    peak_count_changed=old_peaks!=new_peaks,call_changed=old_joint!=new_joint)
changed <- changes %>% filter(local_changed | sites_changed | peak_count_changed | call_changed)
print(filter(changed,local_changed | peak_count_changed | call_changed))
summary <- changes %>% group_by(local_changed,sites_changed,peak_count_changed,call_changed) %>%
     summarise(genes=n(),gains=sum(new_gain),.groups="drop")
print(summary)
write_precise(changed,file.path(local_tables,"endpoint_changes.tsv"))
write_precise(summary,file.path(local_tables,"endpoint_summary.tsv"))

# 4. Use the same aligned genes for the two assigned-peak contrasts.
# A local comparison requires its own mask-passing measurement.
measure <- function(label,x,y) {
  positive <- x[[y]]
  contrast <- function(mark) mean(x[[mark]][positive])-mean(x[[mark]][!positive])
  data.frame(state=label,n_gain=sum(positive),joint_gain=sum(positive & x$new_joint),
        n_rest=sum(!positive),joint_rest=sum(!positive & x$new_joint),mc_delta=contrast("mc_delta"),
        hmc_delta=contrast("hmc_delta"),modc_delta=contrast("modc_delta"))
}
local <- filter(d,any_local_new)
summary <- bind_rows(measure("any",d,"GST_any_gain"),measure("local",local,"gain_local_new"),
                     measure("nearest",d,"GST_by_position"))
print(summary)
write_precise(summary,file.path(local_tables,"updated_gst.tsv"))
records <- local %>% select(gene,chrom,start,end,corrected_sites,n_local_clean,
                             gain_local_new,new_joint,mc_delta,hmc_delta,modc_delta)
write_precise(records,file.path(local_tables,"gst_genes.tsv.gz"))
cat("Saved",nrow(records),"restored local genes and all assignment changes in",local_tables,"\n")
