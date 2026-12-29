# 34_regional/section_34t1_non_cg_tracks.R
# Which non-CG sequence contexts are observed by both deep EM-seq tracks?
# Unit  one reference base, then one 25 kb interval on each autosome
# Inputs  mm10 FASTA, two nonCG BigWigs, 34p1 full ATAC mask, 66l2 support
# Outputs  34_regional/tables/deep/{chr}.rds, {chr}_checks.tsv.gz
# Working directory  research/R. Rscript 34_regional/section_34t1_non_cg_tracks.R
# EC2 stage. The two signals are average tracks, not biological replicates.

suppressPackageStartupMessages({library(data.table);library(Rsamtools)})
source("34_regional/accessible_masks.R")
source("66_noncg/shared_non_cg.R")
out <- "34_regional/tables"
folder <- file.path(out,"deep")
dir.create(folder,showWarnings = FALSE)
reference <- file.path(Sys.getenv("WORK","/data2/codex/work"),"reference_data/mm10.fa")
sizes <- fread(paste0(reference,".fai"),header = FALSE)
locations <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"new/noncg-combined")
samples <- c("ctrl","mut")
tracks <- setNames(file.path(locations,paste0("nonCG_",samples,".bw")),samples)
atac <- readRDS(file.path(out,"atac_intervals.rds"))$intervals$full
qc <- fread("66_noncg/tables/combined_qc.tsv")
chromosomes <- strsplit(Sys.getenv("DEEP_CHROMS",paste(autosomes,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(chromosomes %in% autosomes))
chunk <- 2500000L
np <- reticulate::import("numpy",convert = FALSE)
bw <- reticulate::import("pyBigWig",convert = FALSE)

# 34t1.1  Distinguish availability of the sequence from measured coverage
# A reverse-strand cytosine appears as a G in the reference. Reuse
# the strand-oriented sequence definition of 66d. Keep all C and G
# bases for GC content, including CpGs and unmeasurable positions.
contexts <- c("CAC","other_CA","CC","CTC","other_CT","ambiguous")
stopifnot(identical(pair_contexts,c("CAC","CAA","CAG","CAT","CC","CTC","otherCT")))
code_map <- c(1L,2L,2L,2L,3L,4L,5L,6L)[ifelse(is.na(pair_code),8L,pair_code)]
print(data.table(triplet = context_labels,group = contexts[code_map]))

# Each observed value is a fraction. A missing value contributes to the
# number of available cytosines, never to the count measured in both files.
summarize_sites <- function(group, allowed, common, ctrl, mut, bins) {
    usable <- which(allowed & common)
    shared <- group[usable]
    total <- function(values) {
        sums <- numeric(bins * 6L)
        if (length(usable)) {
            by_group <- rowsum(values[usable],shared,reorder = FALSE)
            sums[as.integer(rownames(by_group))] <- by_group[,1]
        }
        sums
    }
    cbind(n = tabulate(shared,bins*6L),ctrl = total(ctrl),mut = total(mut),
          coord_n = tabulate(group[allowed],bins*6L))
}

# 34t1.2  Assign every base, including zeros and the final partial bin ----
# Chunks contain exactly 100 full bins unless they end at a chromosome
# boundary. Random probes use the original PCG64 sequence, with separate
# draws for arbitrary positions and positions measured by both tracks.
measure_deep <- function(ch) {
    size <- sizes[V1 == ch,V2]
    sequence <- scanFa(reference,GRanges(ch,IRanges(1L,size)))[[1L]]
    ref <- padded_reference(sequence)
    mask <- atac[chrom == ch]
    files <- lapply(tracks,bw$open)
    on.exit(invisible(lapply(files,function(f) f$close())))
    stopifnot(all(vapply(files,function(f) reticulate::py_to_r(f$chroms(ch)),1L) == size))
    seed <- as.integer(sub("^chr","",ch)) * 1887L
    rng <- np$random$default_rng(seed)
    choose_positions <- function(n,k) {
        array_from_file(rng$choice(as.integer(n),size = as.integer(min(n,k)),replace = FALSE)) + 1L
    }
    support <- c(ctrl = 0,mut = 0,common = 0,ambiguous = 0)
    results <- checks <- list()
    for (lo in seq.int(0L,size - 1L,by = chunk)) {
        hi <- min(size,lo + chunk)
        counts <- hi - lo
        bins <- ceiling(counts / 25000)
        pos <- (seq_len(counts) - 1L) + lo
        slot <- (pos - lo) %/% 25000L + 1L
        gc <- ref[pos + 3L] %in% as.raw(c(2L,4L))
        code <- rep(6L,counts)
        code[gc] <- code_map[context_at(ref,pos[gc]) + 1L]
        score <- lapply(files,function(f) {
            value <- array_from_file(f$values(ch,as.integer(lo),as.integer(hi),numpy = TRUE))
            observed <- value[is.finite(value)]
            stopifnot(length(value) == counts,all(observed >= 0 & observed <= 1))
            value
        })
        good <- lapply(score,is.finite)
        common <- good$ctrl & good$mut
        shared <- which(common)
        support <- support + c(sum(good$ctrl),sum(good$mut),length(shared),sum(common & code == 6L))
        # Direct sequence extraction and individual BigWig queries give
        # a second reading at the sampled coordinates.
        any_base <- choose_positions(counts,15L)
        seen <- if (length(shared)) shared[choose_positions(length(shared),3L)] else integer()
        index <- c(any_base,seen)
        checked <- direct_context(sequence,pos[index])
        stopifnot(all(code[index] == code_map[checked + 1L]))
        for (i in seen) for (sample in samples) {
            base <- as.integer(pos[i])
            run <- files[[sample]]$intervals(ch,base,base + 1L)
            interval <- array_from_file(np$asarray(run,dtype = "float64"))
            stopifnot(nrow(interval) == 1L,interval[1,3] == score[[sample]][i])
        }
        checks[[as.character(lo)]] <- data.table(chrom = ch,start = lo,position = pos[index],
            sample = rep(c("any","shared"),c(length(any_base),length(seen))),context = contexts[code[index]],
            triplet = context_labels[checked + 1L],ctrl = score$ctrl[index],mut = score$mut[index])
        # 'far' uses the expanded full ATAC mask. Keep the number of
        # reference positions independent of the number jointly measured.
        group <- (slot - 1L) * 6L + code
        restrictions <- list(all = rep(TRUE,counts), far = outside_intervals(pos,mask))
        region <- data.table(chrom = ch,start = lo + (seq_len(bins) - 1L) * 25000L,
                            gc_bp = tabulate(slot[gc],bins))
        for (label in names(restrictions)) {
            table <- summarize_sites(group,restrictions[[label]],common,score$ctrl,score$mut,bins)
            for (k in 1:5) {
                rows <- (seq_len(bins) - 1L) * 6L + k
                fields <- paste(label,contexts[k],colnames(table),sep = "_")
                region[, (fields) := as.data.table(table[rows, ,drop = FALSE])]
            }
        }
        results[[as.character(lo)]] <- region
    }
    expected <- qc[chr == ch, .(n_ctrl,n_mut,n_common,n_nonCH)]
    stopifnot(nrow(expected) == 1L, all(unlist(expected) == support))
    result <- rbindlist(results)
    stopifnot(nrow(result) == ceiling(size / 25000),all(diff(result$start) == 25000L))
    write_precise(rbindlist(checks),file.path(folder,paste0(ch,"_checks.tsv.gz")))
    saveRDS(result,file.path(folder,paste0(ch,".rds")))
    cat("Saved",ch,nrow(result),"bins,",support["common"],"shared observations\n")
}
for (ch in chromosomes) {
    measure_deep(ch)
    invisible(gc(FALSE))
}
