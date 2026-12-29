# 39_trans/section_39p3_matched_maps.R
# Are the depths and the populations comparable after bias filtering?
# Unit  a stored upper-triangle pixel, then its retained coordinate pair
# Inputs  39p2 full-depth totals, visibility, bias terms and original Coolers
# Outputs  39_trans/tables/prepared/{id}.rds with fragment counts, cis totals
#          and the endpoint selection and count for each observed anchor pair
# Working directory  research/R. Rscript 39_trans/section_39p3_matched_maps.R

source("39_trans/maps.R")
source("39_trans/matched_counts.R")
bins <- readRDS(file.path(out,"source_bins.rds"))
fractions <- fread(file.path(out,"depth_match.tsv"))
depth <- fread(file.path(out,"raw_depth.tsv"))
folder <- file.path(out,"prepared")
dir.create(folder,showWarnings = FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39p3.1  Inspect the eligible bins in one chromosome ----------------------
sample_bins <- bins[["adult_ctrl"]]
print(sample_bins[chrom == "chr1" & start >= 2800000L & start <= 3300000L,
                  .(chrom,start,end,weight,inverse,normalized,old_bias,kept,anchor)])

# 39p3.2  Retain the matched counts and original counts side by side ------
prepare_pixels <- function(name) {
    b <- bins[[name]]
    row <- fractions[id == name]
    expected <- depth[id == name]
    stopifnot(nrow(row) == 1L,nrow(expected)==1L)
    draw <- contact_draw(row$thin_frac)
    file <- open_cooler(expected$path)
    on.exit(file$close())
    chunks <- map_chunks(file)
    matched_coverage <- numeric(nrow(b))
    summaries <- cis <- anchors <- vector("list",nrow(chunks))
    for (i in seq_len(nrow(chunks))) {
        block <- pixel_chunk(file,chunks[i])
        a <- block$i
        z <- block$j
        n <- block$count
        sampled <- draw(n)
        raw <- b$autosome[a] & b$autosome[z]
        keep <- b$kept[a] & b$kept[z] & sampled > 0L
        stopifnot(!any(keep & !raw))
        same <- b$chrom[a] == b$chrom[z]
        trans <- raw & !same
        valid <- trans & keep
        matched_coverage <- matched_coverage + weighted_counts(a[keep],sampled[keep],nrow(b)) +
                                              weighted_counts(z[keep],sampled[keep],nrow(b))
        summaries[[i]] <- data.table(chunk = i,start = chunks$start[i],end = chunks$end[i],
                         all_pairs = sum(raw),all_trans = sum(trans), all_count = sum(n[trans]),
                         all_hash = pixel_signatures(a[raw],z[raw],n[raw]),
                         matched_pairs = sum(keep),matched_trans = sum(valid),
                         matched_count = sum(sampled[valid]), matched_cis = sum(sampled[keep & same]),
                         matched_hash = pixel_signatures(a[keep],z[keep],sampled[keep]))
        old <- raw & same
        current <- keep & same
        cis[[i]] <- rbindlist(list(raw = cis_counts(a[old],z[old],n[old],b),
                            matched = cis_counts(a[current],z[current],sampled[current],b)),idcol = "version")

        # Earlier and revised anchor sets can include different bins.
        # Keep even the pairs with zero thinned count to show every loss.
        selected <- trans & ((b$anchor[a] & b$anchor[z]) |
                             (b$early_definition[a] & b$early_definition[z]))
        anchors[[i]] <- data.table(bin1 = a[selected] - 1L, bin2 = z[selected] - 1L,
                           count = n[selected], thinned = sampled[selected], retained = keep[selected])
        if (i %% 20 == 0L) cat(name,"block",i,"of",nrow(chunks),"\n")
    }
    by_chunk <- rbindlist(summaries)
    pairs <- rbindlist(anchors)
    pairs[, `:=`(initial = b$early_definition[bin1+1L] & b$early_definition[bin2+1L],
                revised = b$anchor[bin1+1L] & b$anchor[bin2+1L])]
    stopifnot(!anyDuplicated(pairs,by = c("bin1","bin2")))
    distances <- rbindlist(cis)[,.(pairs = sum(pairs),contacts = sum(contacts)),by = .(version,distance)]
    setorder(distances,version,distance)
    b[, matched_coverage := matched_coverage]

    # 39p3.3  Reconcile both endpoint sums and each band's depth ----------
    total <- by_chunk[, .(id = name, thin_frac = row$thin_frac,
                     raw_pairs = sum(all_pairs),raw_trans = sum(all_trans),raw_count = sum(all_count),
                     pairs = sum(matched_pairs),inter_pairs = sum(matched_trans),
                     inter_sum = sum(matched_count),intra_sum = sum(matched_cis))]
    stopifnot(total$raw_trans == expected$inter_pairs,total$raw_count == expected$inter_sum,
              distances[version == "raw",sum(contacts)] == expected$intra_sum,
              distances[version == "matched",sum(contacts)] == total$intra_sum,
              sum(b$matched_coverage)==2*(total$inter_sum + total$intra_sum))
    result <- list(summary = total,bins = b,pixels = pairs,distances = distances,chunks = by_chunk)
    saveRDS(result,file.path(folder,paste0(name,".rds")))
    write_precise(by_chunk,file.path(folder,paste0(name,"_chunks.tsv")))
    print(total)
    cat("Saved",name,"with",nrow(pairs),"observed candidate pairs in",folder,"\n")
    total
}
requested <- chosen_maps()
done <- parallel::mclapply(requested,prepare_pixels,mc.cores = workers)
bad <- which(!vapply(done,is.data.frame,TRUE))
if (length(bad)) stop("Failed preparation ",requested[bad[1L]]," ",done[[bad[1L]]])
print(rbindlist(done))
