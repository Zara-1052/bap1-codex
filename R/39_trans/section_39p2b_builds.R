# 39_trans/section_39p2b_builds.R
# Does summing the three separate maps reproduce the pooled library?
# Unit  one upper-triangle 100 kb cell, including omitted zero pixels
# Inputs  37c 25 kb maps from all twelve 5 kb sources and merged 100 kb maps
# Outputs  39_trans/tables/pooling/{id}_depth.tsv, {id}_differences.tsv.gz
# Working directory  research/R. Rscript 39_trans/section_39p2b_builds.R

source("39_trans/maps.R")
maps <- fread("37_nuclear/tables/lab25.tsv")
maps[, id := paste(age,sub("_M[123]$","",sample),sep = "_")]
folder <- file.path(out,"pooling")
dir.create(folder,showWarnings = FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39p2b.1  Compare the chromosome lists before merging -------------------
# Within each 100 kb row, collapse four fine rows and every group of four
# columns including terminal fragments. Store only its upper triangle.
pool_map <- function(name) {
    sources <- maps[id == name]
    stopifnot(nrow(sources)==3L)
    h <- lapply(sources$path,open_cooler)
    on.exit(invisible(lapply(h,function(x) x$close())))
    ref <- open_cooler(samples[id == name,path])
    on.exit(ref$close(), add = TRUE)
    fine <- lapply(h,cooler_index,bin_bp = 25000L)
    b <- map_bins(ref)
    stage <- sources$age[1L]
    b[, anchor := !is.na(anchor_rows[age == stage][b,on = .(chrom,bin),which = TRUE])]
    layout <- function(x) data.table(chrom = x$chromosomes, width = x$lengths)
    a <- layout(fine[[1L]])
    stopifnot(all(vapply(fine,function(x) identical(layout(x),a),TRUE)))
    first <- unique(b[,.(chrom, width = end)],by = "chrom",fromLast = TRUE)
    stopifnot(setequal(a$chrom,c(first$chrom,"chrM")), all(a[first,on = "chrom",width] == first$width))
    a[, `:=`(count = ceiling(width/100000L),offset = fine[[1L]]$offsets[-length(fine[[1L]]$offsets)])]
    a[, start := shift(cumsum(count),fill = 0L)]
    n <- sum(a$count)
    nfine <- sum(ceiling(a$width/25000L))
    bin <- integer(nfine)
    for (j in seq_len(nrow(a))) {
        m <- seq_len(ceiling(a$width[j]/25000L))
        bin[a$offset[j] + m] <- a$start[j] + (m-1L) %/% 4L
    }
    # The 25 kb replicate set has one additional mitochondrial row. The
    # incoming merged map has its own chromosome order, so permute both
    # axes and then swap pairs into the same upper triangle.
    ordered <- a[b,on = "chrom",start] + b$bin
    stopifnot(length(ordered) == n-1L,!anyDuplicated(ordered))
    offsets <- (0:(n-1L)) * (2*n - (0:(n-1L)) + 1)/2
    # 39p2b.2  Count each fragment once in a common upper triangle --------
    pooled <- integer(n*(n+1)/2)
    mitochondrial <- a[chrom == "chrM",start]
    dropped <- 0
    totals <- numeric(3L)
    n_positive <- 0
    for (ch in seq_len(nrow(a))) {
        for (block in seq.int(0L,a$count[ch]-1L,by = 64L)) {
            rows <- min(64L,a$count[ch]-block)
            from <- a$start[ch] + block
            lo <- a$offset[ch] + 4L*block
            hi <- min(a$offset[ch]+ceiling(a$width[ch]/25000L),lo+4L*rows)
            mass <- integer(rows*n)
            for (j in 1:3) {
                base <- fine[[j]]$first_pixel
                index <- function(field) as.integer(cooler_values(h[[j]][[field]],base[lo+1L],base[hi+1L]))
                i <- bin[index("pixels/bin1_id")+1L]
                z <- bin[index("pixels/bin2_id")+1L]
                k <- index("pixels/count")
                stopifnot(all(i >= from & i < from + rows),all(z >= i))
                cell <- as.integer((i-from)*n + z + 1L)
                mass <- mass + tabulate(rep.int(cell,k),rows*n)
                totals[j] <- totals[j]+sum(k)
                dropped <- dropped + sum(k[i == mitochondrial | z == mitochondrial])
            }
            present <- which(mass > 0L)
            i <- from+(present-1L)%/%n
            z <- (present-1L)%%n
            use <- i != mitochondrial & z != mitochondrial
            pooled[offsets[i[use]+1L]+z[use]-i[use]+1L] <- mass[present[use]]
            n_positive <- n_positive+sum(use)
        }
        cat(name, a$chrom[ch],"cumulative contacts",sum(totals),"\n")
    }
    stopifnot(all(totals == sources$total))
    # 39p2b.3  Inspect every pooled count, then locate missing cells -------
    chunks <- map_chunks(ref)
    evidence <- differences <- vector("list",nrow(chunks))
    for (i in seq_len(nrow(chunks))) {
        p <- pixel_chunk(ref,chunks[i])
        l <- ordered[p$i]
        r <- ordered[p$j]
        u <- pmin(l,r)
        v <- pmax(l,r)
        address <- offsets[u+1L]+v-u+1L
        expected <- pooled[address]
        pooled[address] <- 0L
        diff <- expected - p$count
        mismatch <- which(diff != 0)
        evidence[[i]] <- data.table(id = name, chunk = i,nonzero = length(p$count),
                             observed = sum(p$count), expected = sum(expected), different = length(mismatch),
                             largest = max(abs(diff)))
        if (length(mismatch)) {
            j <- mismatch
            differences[[i]] <- data.table(bin1 = p$i[j]-1L,bin2 = p$j[j]-1L,pooled = expected[j],source = p$count[j])
        }
    }
    d <- rbindlist(evidence)
    differences <- rbindlist(differences)
    n_observed <- nrow(differences)
    # Each positive value left after clearing recorded cells was absent
    # from the merged sparse map. Keep its zero on the merged side.
    remaining <- list()
    for (lo in seq.int(1L,length(pooled),by = 2000000L)) {
        address <- seq.int(lo,min(lo+1999999L,length(pooled)))
        positive <- address[pooled[address]>0L]
        if (!length(positive)) next
        left <- findInterval(positive-1L,offsets)-1L
        right <- positive-1L-offsets[left+1L]+left
        i <- match(left,ordered)-1L
        j <- match(right,ordered)-1L
        stopifnot(!anyNA(i),!anyNA(j))
        remaining[[length(remaining)+1L]] <- data.table(bin1 = pmin(i,j),bin2 = pmax(i,j),
                    pooled = pooled[positive],source = 0L)
    }
    changes <- rbindlist(c(list(differences),remaining))
    setorder(changes,bin1,bin2)
    changes[, `:=`(chr1 = b$chrom[bin1+1L],start1 = b$start[bin1+1L],
                   chr2 = b$chrom[bin2+1L],start2 = b$start[bin2+1L],
                   anchors = b$anchor[bin1+1L] & b$anchor[bin2+1L])]
    changes[, delta := source-pooled]
    totals <- data.table(id = name,replicate_contacts = sum(totals),chrM = dropped,
        nonzero = n_positive,merged = sum(d$observed),merged_nonzero = sum(d$nonzero),
        differing_shared_or_source = n_observed,differing_all = nrow(changes),
        autosomal_trans = changes[chr1 %in% autosomes & chr2 %in% autosomes & chr1 != chr2,.N],
        trans_anchor_changes = changes[anchors == TRUE & chr1 != chr2,.N], max_change = max(abs(changes$delta)),
        mass_moved = sum(changes$delta[changes$delta > 0]))
    print(totals)
    stopifnot(totals$replicate_contacts == totals$merged+dropped, sum(changes$delta)==0,
              !anyDuplicated(changes,by = c("bin1","bin2")),
              n_positive + sum(changes$pooled == 0) == totals$merged_nonzero + sum(changes$source == 0))
    write_precise(changes,file.path(folder,paste0(name,"_differences.tsv.gz")))
    write_precise(totals,file.path(folder,paste0(name,"_depth.tsv")))
    cat("Saved",name,"all changed pixels in",folder,"\n")
    totals
}
ids <- chosen_maps()
anchor_rows <- fread(file.path(out,"anchor_bins.tsv"))
answer <- parallel::mclapply(ids,pool_map,mc.cores = workers,mc.preschedule = FALSE)
bad <- which(!vapply(answer,is.data.frame,TRUE))
if (length(bad)) stop("Incomplete map ",ids[bad[1L]]," ",answer[[bad[1L]]])
print(rbindlist(answer))
