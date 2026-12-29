# 39_trans/section_39p2_original_maps.R
# How much trans depth is available before excluding low-visibility bins?
# Unit  one chromosome band, then an endpoint in each 100 kb merged library
# Inputs  four merged Coolers, 39p1 anchor membership and 32b replicate totals
# Outputs  39_trans/tables/{source_bins.rds,raw_depth.tsv,full_bin_bias.tsv.gz,
#          chromosome_expected.tsv,depth_match.tsv,source_maps.tsv}
# Working directory  research/R. Rscript 39_trans/section_39p2_original_maps.R

source("39_trans/maps.R")
anchor_bins <- fread(file.path(out,"anchor_bins.tsv"))
earlier <- fread(file.path(out,"initial_anchors.tsv"))
replicates <- fread("32_promoters/tables/map_depth.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39p2.1  Separate the inverse ICE weight from the normalized bias --------
# The original preparation wrote 1/weight with 1 for nonfinite bins.
# The revised input normalizes finite positive inverses to mean 1 before
# applying the FitHiC2 bounds. Keep the six decimals seen by the reader.
bias_rows <- function(map, stage) {
    b <- map_bins(map)
    b[, finite := is.finite(weight) & weight > 0]
    b[, inverse := fifelse(finite,1/weight,NA_real_)]
    b[, normalized := inverse / mean(inverse[autosome & finite])]
    b[, kept := autosome & finite & normalized >= .5 & normalized <= 2]
    b[, raw_bias_written := as.numeric(sprintf("%.6f",fifelse(finite,inverse,1)))]
    b[, matched_bias_written := as.numeric(sprintf("%.6f",normalized))]
    b[, old_bias := fifelse(between(raw_bias_written,.5,2),raw_bias_written,-1)]
    b[, anchor := !is.na(anchor_bins[age == stage][b,on = .(chrom,bin),which = TRUE])]
    b[, early_definition := !is.na(unique(earlier[,.(chrom,bin)])[b,on = .(chrom,bin),which = TRUE])]
    stopifnot(sum(b$anchor) == anchor_bins[age == stage,.N])
    b
}

# 39p2.2  Count each trans pixel once and each endpoint incidence twice ---
# Compare every pair of autosomes using the original full-depth map.
# The expected balanced trans count includes zero pixels between all
# finite-weight bins, including those absent from the sparse file.
read_depth <- function(id) {
    key <- id
    record <- samples[which(samples$id %in% key)]
    stopifnot(nrow(record)==1L)
    h <- open_cooler(record$path)
    on.exit(h$close())
    b <- bias_rows(h,record$age)
    index <- cooler_index(h,100000L)
    coverage <- numeric(nrow(b))
    totals <- numeric(19L^2)
    blocks <- map_chunks(h)
    rows <- vector("list",nrow(blocks))
    for (i in seq_len(nrow(blocks))) {
        pixels <- pixel_chunk(h,blocks[i])
        left <- pixels$i
        right <- pixels$j
        n <- pixels$count
        coverage <- coverage + weighted_counts(left,n,nrow(b)) + weighted_counts(right,n,nrow(b))
        both <- b$autosome[left] & b$autosome[right]
        trans <- both & b$chromosome[left] != b$chromosome[right]
        cis <- both & !trans
        use <- trans & b$finite[left] & b$finite[right]
        u <- left[use]
        v <- right[use]
        balanced <- n[use] * b$weight[u] * b$weight[v]
        cell <- (b$chromosome[u]-1L)*19L + b$chromosome[v]
        totals <- totals + weighted_counts(cell,balanced,length(totals))
        rows[[i]] <- data.table(total = sum(n), inter_pairs = sum(trans), inter_sum = sum(n[trans]),
                           intra_pairs = sum(cis),intra_sum = sum(n[cis]),finite_inter = sum(use))
    }
    depth <- rbindlist(rows)[,lapply(.SD,sum)]
    stopifnot(depth$total == index$total, sum(coverage) == 2*index$total)
    b[, full_coverage := coverage]
    valid_bins <- tabulate(b$chromosome[b$autosome & b$finite],19L)
    cells <- CJ(a = 1:19,c = 1:19)[a < c]
    cell <- (cells$a-1L)*19L + cells$c
    reversed <- (cells$c-1L)*19L + cells$a
    cells[, `:=`(chr1 = autosomes[a],chr2 = autosomes[c],possible = valid_bins[a]*valid_bins[c],
                balanced = totals[cell]+totals[reversed])]
    cells[, expected := balanced / possible]
    cat(id,"autosomal trans",depth$inter_sum,"of",depth$total,"contacts\n")
    list(bins = b,depth = depth,expected = cells)
}
maps <- setNames(parallel::mclapply(samples$id,read_depth,mc.cores = workers),samples$id)
bad <- which(!vapply(maps,function(d) is.list(d) && !is.null(d$bins),TRUE))
if (length(bad)) stop("Failed map ",names(maps)[bad[1L]]," ",maps[[bad[1L]]])

# 39p2.3  Depth matching is within age, before quality exclusions ---------
depth <- rbindlist(lapply(maps,"[[","depth"),idcol = "id")
depth <- merge(samples,depth,by = "id")
replicates[, id := paste(age,sub("_M[123]$","",sample),sep = "_")]
rep_sums <- replicates[, .(replicate_contacts = sum(total),n = .N),by = id]
depth <- merge(depth,rep_sums,by = "id")
# The replicate genomes include chrM. The merged sources omit it and
# use a different chromosome order. Keep the total gap visible. In the
# independent pooling check, compare all remaining pixels by coordinate.
depth[, replicate_excess := replicate_contacts - total]
print(depth[, .(id,total,replicate_contacts,replicate_excess,inter_pairs,inter_sum,intra_sum)])
stopifnot(all(depth$n==3L), !anyDuplicated(depth$id),nrow(depth) == nrow(samples))
match_depth <- depth[,.(id,age,group,trans = inter_sum)]
match_depth[, `:=`(minimum = min(trans),thin_frac = min(trans) / trans),by = age]
print(match_depth)
bins <- lapply(maps,"[[","bins")
summary <- rbindlist(bins,idcol = "id")[autosome == TRUE]
print(summary[, .(full = .N,missing = sum(!finite),rejected_by_reader = sum(old_bias == -1),
                 retained_after_scaling = sum(kept)),by = id])
write_precise(depth,file.path(out,"raw_depth.tsv"))
write_precise(match_depth,file.path(out,"depth_match.tsv"))
write_precise(summary,file.path(out,"full_bin_bias.tsv.gz"))
write_precise(rbindlist(lapply(maps,"[[","expected"),idcol = "id"),file.path(out,"chromosome_expected.tsv"))
samples[, sha256 := vapply(path,function(p) digest::digest(file = p,algo = "sha256"),"")]
write_precise(samples,file.path(out,"source_maps.tsv"))
saveRDS(bins,file.path(out,"source_bins.rds"))
cat("Saved raw totals and both bias definitions in",out,"\n")
