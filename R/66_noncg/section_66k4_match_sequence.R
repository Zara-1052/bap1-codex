# 66_noncg/section_66k4_match_sequence.R
# Within one tile, can CAC and CTC be compared at the same CpG and total motif counts?
# Unit  a nonadjacent pair of complete 200 bp segments in a selected 10 kb tile
# Inputs  66k1 tiles, 66k4a masks, FASTA, 01b CpGs and 02b signals
# Outputs  66_noncg/motifs/{chr}_{pairs,observations}.rds and sequence checks
# Working directory  research/R. Rscript 66_noncg/section_66k4_match_sequence.R
# Set BAP1_BINS to the complete 02b signal directory.

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/segment_motifs.R")
source("66_noncg/adult_cytosines.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/motifs"
reference <- file.path(Sys.getenv("WORK","/data2/codex/work"),"reference_data/mm10.fa")
sizes <- fread(paste0(reference,".fai"),header = FALSE)
tracks <- fread("66_noncg/tables/intratile_tracks.tsv")
pools <- fread("01_measurements/tables/evoc_samples.tsv")
tiles <- readRDS(file.path(out,"chosen.rds"))
autosomes <- paste0("chr",1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste(autosomes,collapse = ",")),",",fixed = TRUE)[[1L]]
stopifnot(all(targets %in% autosomes))
alternatives <- c("main","exactGC","noCG","noCG_pad100","noCG_pad200","noSimple","noRepeat","noGST_peak","zero_GCgap_noCG")
np <- reticulate::import("numpy",convert = FALSE)

# 66k4.1  Count full words inside the segment on either strand
# Unlike the slope analysis, a CAC that straddles the edge of a segment
# cannot count here. The reverse complements are GTG and GAG.
sequences <- function(ch,d) {
    sequence <- scanFa(reference,GRanges(ch,IRanges(1L,sizes[V1 == ch,V2])))[[1]]
    start <- rep(d$start,each = 50L) + seq.int(0L,9800L,by = 200L)
    pieces <- DNAStringSet(Views(sequence,start = start+1L,width = 200L))
    hits <- function(word) vcountPattern(word,pieces)
    x <- data.table(start,CAC = hits("CAC") + hits("GTG"),CTC = hits("CTC") + hits("GAG"),
                 CG = hits("CG"),GC = as.integer(rowSums(letterFrequency(pieces,c("G","C")))))
    generator <- np$random$default_rng(as.integer(361L+match(ch,autosomes)))
    draws <- array_from_file(generator$integers(as.integer(c(nrow(d),50L)),size = reticulate::tuple(48L,2L)))
    index <- draws[,1L]*50L + draws[,2L] + 1L
    strings <- as.character(pieces[index])
    count_word <- function(pattern) {
        found <- gregexpr(pattern,strings,perl = TRUE)
        vapply(found,function(m) sum(m > 0),1L)
    }
    check <- x[index]
    check[, `:=`(direct_CAC = count_word("(?=CAC|GTG)"),direct_CTC = count_word("(?=CTC|GAG)"),
               direct_CG = count_word("CG"))]
    stopifnot(all(check$direct_CAC == check$CAC),all(check$direct_CTC == check$CTC),all(check$direct_CG == check$CG))
    write_precise(check,file.path(out,paste0(ch,"_sequences.tsv")))
    x
}

# 66k4.2  For each mask, test both segments before scoring pairs
# A noCG interval has no intersecting dyad even at the leftmost base.
# Repeats and GST peaks use their ordinary half-open overlap criterion.
segment_masks <- function(x,masks,cpg) {
    start <- x$start
    end <- start + 200L
    absent <- function(pad) site_bounds(cpg,start-pad-1L,end+pad)$n == 0L
    outside <- function(a) findInterval(end,sort(a$start),left.open = TRUE) == findInterval(start,sort(a$end))
    list(noCG = absent(0L),noCG_pad100 = absent(100L),noCG_pad200 = absent(200L),
         noSimple = outside(masks$simple),noRepeat = outside(masks$repeats),noGST_peak = outside(masks$peaks))
}

# 66k4.3  Match CpG count and CAC + CTC within each tile
# The lower GC gap wins, then the shorter separation, then more motif
# substitutions. Resolve a remaining tie in favor of the leftmost pair.
select_pairs <- function(d,x,flags) {
    combinations <- combn(1:50,2L)
    separated <- combinations[2,] - combinations[1,] >= 2L
    left <- combinations[1,separated]
    right <- combinations[2,separated]
    total <- x$CAC + x$CTC
    rows <- list()
    for (first in seq.int(1L,nrow(d),by = 250L)) {
        part <- first:min(first+249L,nrow(d))
        shift <- rep((part-1L)*50L,each = length(left))
        a <- shift + left
        b <- shift + right
        gap <- abs(x$GC[a] - x$GC[b])
        diff <- x$CAC[a] - x$CAC[b]
        valid <- which(x$CG[a] == x$CG[b] & total[a] == total[b] & gap <= 4L & abs(diff) >= 3L)
        rows[[as.character(first)]] <- data.table(tile = shift[valid] %/% 50L + 1L,
                          a = a[valid],b = b[valid],gap = gap[valid],diff = diff[valid])
    }
    candidates <- rbindlist(rows)
    candidates[, cost := gap*10000L + (b-a)*100L - abs(diff)]
    setorder(candidates,tile,cost,a,b)
    selected <- list()
    for (label in alternatives) {
        include <- rep(TRUE,nrow(candidates))
        if (label %in% c("exactGC","zero_GCgap_noCG")) include <- candidates$gap == 0L
        if (!label %in% c("main","exactGC")) {
            allowed <- flags[[if (label == "zero_GCgap_noCG") "noCG" else label]]
            include <- include & allowed[candidates$a] & allowed[candidates$b]
        }
        available <- candidates[include]
        chosen <- available[!duplicated(tile)]
        count <- tabulate(available$tile,nrow(d))
        high <- ifelse(chosen$diff > 0L,chosen$a,chosen$b)
        low <- ifelse(chosen$diff > 0L,chosen$b,chosen$a)
        pair <- d[chosen$tile,c("chr","row","start",tile_selectors),with = FALSE]
        setnames(pair,"start","tile_start")
        pair[, `:=`(subset = label,n_candidate_pairs = count[chosen$tile])]
        for (field in c("start","CAC","CTC","CG","GC")) {
            pair[, (paste0("CAC_",field)) := x[[field]][high]]
            pair[, (paste0("CTC_",field)) := x[[field]][low]]
        }
        stopifnot(all(pair$CAC_CAC - pair$CTC_CAC >= 3L),
                  all(pair$CAC_CAC + pair$CAC_CTC == pair$CTC_CAC + pair$CTC_CTC),
                  all(pair$CAC_CG == pair$CTC_CG),all(abs(pair$CAC_GC - pair$CTC_GC) <= 4L))
        selected[[label]] <- pair
    }
    rbindlist(selected)
}

# 66k4.4  Only now attach measurements to the chosen coordinates
# The two segments can be reused by other sensitivity definitions.
# Deduplicate positions on the chromosome and store the zero-based key.
measure_segments <- function(ch,coords,sites) {
    raw <- data.table(start = coords)
    i <- coords %/% 50L + 1L
    for (name in tracks$track) {
        y <- read_track(ch,name)
        signal <- float32(y[i]+y[i+1L])
        signal <- float32(signal+y[i+2L])
        signal <- float32(signal+y[i+3L]) / 4
        raw[, (name) := signal]
    }
    bounds <- site_bounds(sites$pos,coords,coords+200L)
    for (field in c("mc_ctrl","mc_mut","hmc_ctrl","hmc_mut")) {
        # The original analysis accumulated these site fractions as
        # double precision in coordinate order before taking differences.
        prefix <- c(0,array_from_file(np$cumsum(np$array(sites[[field]]),dtype = "float64")))
        raw[, (field) := prefix[bounds$right+1L] - prefix[bounds$left+1L]]
    }
    raw[, n_sites := bounds$n]
    raw
}
for (ch in targets) {
    d <- tiles[chr == ch]
    seq_counts <- sequences(ch,d)
    cpg <- adult_cpg(ch,pools)
    masks <- readRDS(file.path(out,paste0(ch,"_masks.rds")))
    flags <- segment_masks(seq_counts,masks,cpg$reference)
    pairs <- select_pairs(d,seq_counts,flags)
    print(pairs[,.N,by = subset])
    coords <- sort(unique(c(pairs$CAC_start,pairs$CTC_start)))
    pairs[, `:=`(CAC_id = match(CAC_start,coords)-1L,CTC_id = match(CTC_start,coords)-1L)]
    signal <- measure_segments(ch,coords,cpg$complete)
    stopifnot(all(signal$start[pairs$CAC_id+1L] == pairs$CAC_start),all(signal$start[pairs$CTC_id+1L] == pairs$CTC_start))
    saveRDS(pairs,file.path(out,paste0(ch,"_pairs.rds")))
    saveRDS(signal,file.path(out,paste0(ch,"_observations.rds")))
    cat("Saved",ch,nrow(pairs),"segment pairs and",length(coords),"distinct observations\n")
    rm(d,seq_counts,cpg,masks,flags,pairs,signal)
    invisible(gc(FALSE))
}
