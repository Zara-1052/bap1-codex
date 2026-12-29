# 39_trans/section_39p2c_ice.R
# Can each pooled 100 kb measurement be recovered from the merged 10 kb map?
# Unit  a pooled upper-triangle pixel or a 100 kb bin's balancing multiplier
# Inputs  mm10 merged multi-resolution files, 10 kb group and no fitted weights
# Outputs  39_trans/tables/coarsened/{id}_{counts,weights,iterations}.tsv
# Working directory  research/R. Rscript 39_trans/section_39p2c_ice.R
# EC2. Run one map at a time. A 27268-square matrix needs about 6 GB.

source("39_trans/maps.R")
source("39_trans/matched_counts.R")
folder <- file.path(out,"coarsened")
dir.create(folder,showWarnings = FALSE)
samples[, merged := file.path(hic_root,ifelse(age == "P13","P13","."),paste0(group,"_merged.mcool"))]
maximum_iterations <- 200L
tolerance <- 1e-5
min_nnz <- 10L
mad_max <- 5
ignore_diagonals <- 2L

# 39p2c.1  Keep the source chromosome order at both resolutions ----------
balance_map <- function(name) {
    path <- samples[id == name,merged]
    file <- open_cooler(path)
    on.exit(file$close())
    source <- file[["resolutions/10000"]]
    fine <- cooler_index(source,10000L)
    fine_bins <- data.table(chrom = fine$chromosomes[cooler_values(source[["bins/chrom"]])+1L],
                    start = cooler_values(source[["bins/start"]]),end = cooler_values(source[["bins/end"]]))
    fine_bins[, interval := start %/% 100000L]
    bins <- fine_bins[, .(start = min(start),end = max(end),n_children = .N),by = .(chrom,interval)]
    stopifnot(all(bins$start == bins$interval*100000L),all(bins$n_children <= 10L))
    n <- nrow(bins)
    bins[, bin_id := seq_len(n)-1L]
    child_to_parent <- rep.int(seq_len(n),bins$n_children)
    first <- c(0L,cumsum(bins$n_children))
    n_contacts <- numeric(n)
    n_neighbors <- numeric(n)
    counts <- matrix(0,n,n)
    blocks <- list()

    # 39p2c.2  Aggregate recorded child counts within chromosome bins ------
    # Each column in the stored upper triangle denotes one unordered
    # pair. Keep exact count signatures before excluding the two central
    # diagonals. Exclusion is based on global bin IDs in this ICE version.
    for (lo in seq.int(1L,n,by = 48L)) {
        hi <- min(n,lo+47L)
        start <- fine$first_pixel[first[lo]+1L]
        end <- fine$first_pixel[first[hi+1L]+1L]
        get_column <- function(field) as.integer(cooler_values(source[[field]],start,end))
        from <- child_to_parent[get_column("pixels/bin1_id")+1L]
        to <- child_to_parent[get_column("pixels/bin2_id")+1L]
        raw <- get_column("pixels/count")
        stopifnot(all(from >= lo & from <= hi),all(to >= from),all(raw > 0L))
        key <- (from-lo)*n+to
        total <- tabulate(rep.int(key,raw),(hi-lo+1L)*n)
        used <- which(total>0L)
        i <- (used-1L)%/%n + lo
        j <- (used-1L)%%n + 1L
        k <- total[used]
        blocks[[length(blocks)+1L]] <- data.table(id = name,first_bin = lo-1L,past_bin = hi,
                     nonzero = length(used),sum = sum(k),hash = pixel_signatures(i,j,k))
        keep <- j-i >= ignore_diagonals
        i <- i[keep]
        j <- j[keep]
        k <- k[keep]
        counts[i+(j-1L)*n] <- k
        counts[j+(i-1L)*n] <- k
        n_neighbors <- n_neighbors + tabulate(i,n) + tabulate(j,n)
        n_contacts <- n_contacts + weighted_counts(i,k,n) + weighted_counts(j,k,n)
        if (length(blocks) %% 100L == 0L) cat(name,"through",hi,"of",n,"bins\n")
    }
    depth <- rbindlist(blocks)
    stopifnot(sum(depth$sum)==fine$total)
    write_precise(depth,file.path(folder,paste0(name,"_counts.tsv")))

    # 39p2c.3  Estimate separate chromosome centers, then a common floor -
    bins[, `:=`(neighbors = n_neighbors,contacts = n_contacts)]
    bins[, relative := contacts/median(contacts[contacts > 0]),by = chrom]
    log_coverage <- log(bins$relative[bins$relative > 0])
    center <- median(log_coverage)
    mad <- median(abs(log_coverage-center))
    threshold <- exp(center-mad_max*mad)
    bins[, `:=`(too_sparse = neighbors < min_nnz, low_mass = relative < threshold)]
    bins[, eligible := !too_sparse & !low_mass]
    print(bins[, .N, by = .(too_sparse,low_mass)])

    # 39p2c.4  Equalize marginals across the entire genome -----------------
    # Multiplication by the symmetric matrix sums the bias-weighted
    # partners for each bin. The outer multiplier adds its own bias.
    # Population variance uses the nonzero rows and denominator n.
    bias <- as.numeric(bins$eligible)
    progress <- list()
    for (step in seq_len(maximum_iterations)) {
        marginal <- bias * as.vector(counts %*% bias)
        nz <- marginal > 0
        scale <- mean(marginal[nz])
        variance <- mean((marginal[nz]-scale)^2)
        progress[[step]] <- data.table(id = name,step,scale,variance,positive = sum(nz))
        bias[nz] <- bias[nz] / (marginal[nz]/scale)
        if (step %% 20L == 0L) cat(name,"iteration",step,"variance",variance,"\n")
        if (variance < tolerance) break
    }
    stopifnot(variance < tolerance)
    bins[, weight := fifelse(bias == 0,NA_real_,bias/sqrt(scale))]
    write_precise(bins,file.path(folder,paste0(name,"_weights.tsv")))
    write_precise(rbindlist(progress),file.path(folder,paste0(name,"_iterations.tsv")))
    cat("Saved",name,"at iteration",step,"after",sum(depth$nonzero),"nonzero counts in",folder,"\n")
    invisible(NULL)
}
for (name in chosen_maps()) {
    balance_map(name)
    gc()
}
