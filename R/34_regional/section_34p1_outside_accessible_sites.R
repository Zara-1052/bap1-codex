# 34_regional/section_34p1_outside_accessible_sites.R
# Are associations with H2AK119ub driven by CpGs near accessible elements?
# Unit  one shared CpG and one adult library, aggregated within a fixed bin
# Inputs  01b CpGs, 02b 50 bp H2AK119ub tracks, 03a intervals, 34d and 34f,
#         the original ATAC consensus and mm10 chromosome lengths
# Outputs  34_regional/tables/atac_{mask.rds,intervals.rds,support.tsv,
#          zero_denominators.tsv,site_membership.rds}
# Working directory  research/R. Rscript 34_regional/section_34p1_outside_accessible_sites.R
# On EC2 set BAP1_BINS to the directory of the complete 02b HDF5 signals.

suppressPackageStartupMessages(library(data.table))
source("34_regional/accessible_masks.R")
out <- "34_regional/tables"
intervals <- "03_regions/tables"
reference <- file.path(Sys.getenv("REPOS","/data2/codex/repos"), "mariner_hi-c/peaks")
lengths <- fread(file.path(reference,"mm10.chrom.sizes"), header = FALSE, col.names = c("chrom","size"))
atac <- fread(file.path(intervals,"atac.tsv.gz"))
ac <- fread(file.path(intervals,"ac.tsv.gz"))
islands <- fread(file.path(intervals,"islands.tsv.gz"))
genes <- fread(file.path(intervals,"genes.tsv.gz"))
consensus <- read_contact_bed(file.path(reference,"atac_seq/consensus_all.bed"))
metadata <- fread(file.path(out,"multi25_metadata.tsv"))
tracks <- metadata[stage == "adult" & mark == "ub"][order(condition,replicate),track]
d <- regional_bins(out)
stopifnot(length(tracks) == 12L, all(grepl("ctrl",tracks[1:6])), all(grepl("mut",tracks[7:12])))

# 34p1.1  Compare full peak intervals with summits and a consensus set ----
# Each summit begins as one base. Add 2 kb to each side before merging.
# The last mask first excludes accessible or active elements and islands,
# then removes entire coding genes without extending those bodies.
summits <- atac[valid_summit == TRUE, .(chrom,start = center,end = center + 1L)]
no_summit <- atac[valid_summit == FALSE, .(chrom,start,end,center,source_row)]
coding <- genes[gene_type == "protein_coding", ..bed_keys]
active <- rbindlist(list(atac[, ..bed_keys],ac[, ..bed_keys],islands[, ..bed_keys]))
combined <- expand_sites(active)
masks <- list(summit = expand_sites(summits), full = expand_sites(atac),
              consensus = expand_sites(consensus), combined = combined,
              intergenic_far = union_bed(rbind(combined,coding))[, ..bed_keys])
cat(nrow(atac), "ATAC peaks,", nrow(summits), "valid summits,", nrow(no_summit),
    "without a valid summit and", nrow(consensus), "consensus intervals\n")
print(no_summit[1:3])
saveRDS(list(intervals = masks, invalid = no_summit, tracks = tracks), file.path(out,"atac_intervals.rds"))

# 34p1.2  Recompute eight adult DNA means and all twelve chromatin tracks
# CpG rates must be available for every one of the 16 original pools.
# Excluding a site removes it from the numerator and denominator of all
# adult samples. Store membership by position on the common 01b grid.
measure_chromosome <- function(ch) {
    size <- lengths[chrom == ch,size]
    bins <- ceiling(size / 25000)
    sites <- read_sites(ch)
    pos <- sites$pos[sites$common]
    rates <- sites$milli[sites$common,9:16, ,drop = FALSE]
    ids <- dimnames(rates)[[2]]
    stopifnot(all(grepl("ctrl",ids[1:4])), all(grepl("mut",ids[5:8])))
    index <- pos %/% 25000L + 1L
    measurements <- data.table(chrom = ch, start = (seq_len(bins) - 1L) * 25000L)
    membership <- summaries <- invalid <- list()
    for (label in names(masks)) {
        mask <- masks[[label]][chrom == ch]
        stopifnot(all(tail(mask$start,-1L) > head(mask$end,-1L)))
        retain <- outside_intervals(pos,mask)
        estimate <- outside_dna(rates,index,retain,bins)
        stopifnot(sum(estimate$n) == sum(retain))
        membership[[label]] <- packBits(c(retain, rep(FALSE, (-length(retain)) %% 8L)))
        summaries[[label]] <- data.table(chrom = ch, mask = label, common = length(pos),
               outside = sum(retain), n_bins = sum(estimate$n >= 10L),
               n_defined = sum(estimate$n >= 10L & is.finite(estimate$fraction)))
        # With ten or more sites the total can still be zero. Preserve
        # those counts, their precise sample IDs and their genomic keys.
        zero <- which(as.matrix(estimate[, paste0("total_lib",1:8), with = FALSE]) == 0 &
                      estimate$n >= 10L, arr.ind = TRUE)
        if (nrow(zero)) {
            bad <- zero[,1L]
            left <- measurements$start[bad]
            invalid[[label]] <- data.table(chrom = ch, start = left, end = left + 25000L,
                mask = label, sample_id = ids[zero[,2L]], sites = estimate$n[bad], total = 0)
        }
        setnames(estimate,paste(label,names(estimate),sep = "_"))
        measurements <- cbind(measurements,estimate)
    }
    ub <- outside_ub(ch,size,masks$full[chrom == ch],tracks)
    cat(ch,length(pos),"common sites,",sum(measurements$full_n),"outside full ATAC intervals\n")
    list(table = cbind(measurements,ub), support = rbindlist(summaries),
         zero = rbindlist(invalid), membership = list(common = length(pos), kept = membership))
}
by_chrom <- setNames(lapply(unique(d$chrom),measure_chromosome),unique(d$chrom))
counts <- rbindlist(lapply(by_chrom,"[[","support"))
zero <- rbindlist(lapply(by_chrom,"[[","zero"),fill = TRUE)
print(zero)
fwrite(counts,file.path(out,"atac_support.tsv"),sep = "\t")
fwrite(zero,file.path(out,"atac_zero_denominators.tsv"),sep = "\t")
saveRDS(lapply(by_chrom,"[[","membership"),file.path(out,"atac_site_membership.rds"))
# Example. Each bit in the full mask corresponds to one common site
# in the order of 01b. Padding is excluded with seq_len().
example <- by_chrom$chr19$membership
keep <- as.logical(rawToBits(example$kept$intergenic_far)[seq_len(example$common)])
s <- read_sites("chr19")
pos <- s$pos[s$common]
print(pos[keep & pos >= 4425000L & pos < 4450000L])

# 34p1.3  Attach the masked results and rerank remaining histone means ----
# A tile need not contain a common CpG to enter the histone denominator.
# Compare the combined and intergenic masks against 34f's direct estimates.
all_bins <- rbindlist(lapply(by_chrom,"[[","table"))
stopifnot(!anyDuplicated(all_bins,by = c("chrom","start")))
matched <- all_bins[d[, ..bed_keys], on = .(chrom,start)]
stopifnot(nrow(matched) == nrow(d), !anyNA(matched$kept_bp))
for (name in c("combined","intergenic_far")) {
    prior <- if (name == "combined") "far" else "distal"
    stopifnot(all(matched[[paste0(name,"_n")]] == d[[paste0(prior,"_n")]]))
    for (label in c("mc","hmc","total")) {
        a <- matched[[paste(name,label,sep = "_")]]
        b <- d[[paste(prior,label,sep = "_")]]
        stopifnot(identical(is.na(a),is.na(b)), max(abs(a - b),na.rm = TRUE) < 1e-8)
    }
}
ranks <- column_ranks(as.matrix(matched[, ..tracks]))
matched[, ub_outside := replicate_means(ranks[,7:12]) - replicate_means(ranks[,1:6])]
setcolorder(matched, bed_keys)
saveRDS(matched, file.path(out,"atac_mask.rds"))
cat("Saved five masked DNA measurements per bin and the off-peak histone contrast in", out, "\n")
