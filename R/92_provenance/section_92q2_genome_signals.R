# 92_provenance/section_92q2_genome_signals.R
# What is the autosomal denominator for each track, and do the IgG files agree?
# Unit  stored BigWig interval, sex chromosome, autosome and complete 500 bp bin
# Inputs  92q1 track registry, original BigWigs and the exact 02b signal grids
# Outputs  92_provenance/tables/markers/{genome/,track_totals,igg_summary,igg_files,
#          igg_regions,sex_screen,bin_tests}.tsv or per-track .rds
# Working directory  research/R. Rscript 92_provenance/section_92q2_genome_signals.R

source("92_provenance/marker_tracks.R")
out <- "92_provenance/tables/markers"
folder <- file.path(out,"genome")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
tracks <- fread(file.path(out,"tracks.tsv"))
grid <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
root <- "/media/rs_256/anjali_tests/pearson_corr"
old <- "/media/rs_256/pearson_corr"
igv <- "/data2/codex/repos/new/igv"
autosomes <- paste0("chr",1:19)
step <- 500L
pybw <- reticulate::import("pyBigWig",convert=FALSE)
float <- reticulate::import_builtins(convert=FALSE)$float
rank_ids <- c("earlier_SUZ12",paste0("earlier_IgG_aligned_reads_",c("ctrl","mut")),
       paste0("earlier_H3K9me3ctrl",1:2),"earlier_H3K27me1ctrl1",paste0("plotted_ATACctrl",1:2),
       paste0("plotted_ATACmut",2:3),paste0("plotted_H3K27me3ctrl",1:2),paste0("plotted_H3K27me3mut",1:2))
sex_ids <- c(paste0("earlier_IgG_aligned_reads_",c("ctrl","mut")),paste0("plotted_H2AK119ubCtrl",1:6),
             paste0("plotted_H2AK119ubMut",c(1,5)),"plotted_H3K27me3ctrl1",
             paste0("earlier_H3K27me1ctrl",1:2),"earlier_H3K9me3ctrl1","earlier_H3K4me3ctrl1")
# Save both candidates for duplicated H3K27me3 filenames.
used <- tracks[match(unique(c(rank_ids,sex_ids,paste0("earlier_H3K27me3ctrl",1:2))),id)]
stopifnot(!anyNA(used$id))
regions <- data.table(region=c("Atoh1_locus","Math1cre_insertion_site","Bap1_region_100kb"),
         chrom=c("chr6","chr8","chr14"),start=c(64725000L,49660000L,31200000L),
         end=c(64735000L,49835000L,31300000L))

# 92q2.1  Identify byte-for-byte copies and preserve the truncated input ---
files <- c(file.path(igv,paste0("IgGnegCtrl",1:2,".bw")),
      file.path(root,paste0("IgG_aligned_reads_",c("ctrl","mut"),".bw")),
      file.path(root,paste0("H2AK119ubOldCtrl",1:2,".bw")),
      file.path(old,c("H2AK119ubP94ctrl1.bw","H2AK119ubP94ctrl2.bw","H2AK119ubBrain1.bw")),
      file.path(root,"IgG_aligned_ctrl.bw"))
records <- data.table(path=files,bytes=file.size(files),md5=unname(tools::md5sum(files)))
records[,opens:=vapply(path,function(p) tryCatch({
      f <- pybw$open(p)
      f$close()
      TRUE
    },error=function(e) {cat(basename(p),conditionMessage(e),"\n"); FALSE}),logical(1))]
print(records[,.(path,bytes,opens)])
write_precise(records,file.path(out,"igg_files.tsv"))

# 92q2.2  Exact integrated signal over 500 bp, dropping partial last bins --
# For a reference with variable runs, integrate intervals up to each
# complete-bin edge. For the 02b profiles ten 50 bp heights span a bin.
run_bins <- function(runs,size) {
    edge <- seq.int(0L,size%/%step*step,by=step)
    if (!nrow(runs)) return(numeric(length(edge)-1L))
    stopifnot(!is.unsorted(runs$end),all(tail(runs$start,-1L)>=head(runs$end,-1L)))
    total <- c(0,cumsum(runs$value*(runs$end-runs$start)))
    k <- findInterval(edge,runs$end)
    inside <- which(k<nrow(runs))
    ix <- k[inside]+1L
    value <- total[k+1L]
    value[inside] <- value[inside]+runs$value[ix]*pmax(0,edge[inside]-runs$start[ix])
    diff(value)
}
track_totals <- headers <- spans <- windows <- tests <- list()
for (i in seq_len(nrow(used))) {
    record <- used[i]
    name <- record$id
    igg <- startsWith(name,"earlier_IgG")
    ranking <- name %in% c(rank_ids,paste0("earlier_H3K27me3ctrl",1:2))
    cat(format(Sys.time()),name,"500 bp profile",ranking,"\n")
    bw <- pybw$open(record$path)
    sizes <- unlist(reticulate::py_to_r(bw$chroms()))
    chr_names <- if (igg) names(sizes) else intersect(c(autosomes,"chrX","chrY","chrM"),names(sizes))
    chr_sum <- by_chr <- intensity <- list()
    y_p <- NA_real_
    for (chr in chr_names) {
        size <- sizes[[chr]]
        if (record$source=="plotted" && chr %in% autosomes) {
            signal <- read_h5(file.path(grid,paste0(record$track,".h5")),chr)
            stopifnot(length(signal)==ceiling(size/50))
            chr_sum[[chr]] <- sum(signal)*50-(length(signal)*50-size)*tail(signal,1)
            if (ranking) by_chr[[chr]] <- colSums(matrix(signal[seq_len((size%/%step)*10L)],nrow=10L))*50
            next
        }
        runs <- read_bigwig(record$path,chr)
        span <- runs$end-runs$start
        chr_sum[[chr]] <- sum(runs$value*span)
        if (chr=="chrY") y_p <- window_signal(runs,500000L,3000000L)
        if (ranking && chr %in% autosomes) by_chr[[chr]] <- run_bins(runs,size)
        if (!igg) next

        # 92q2.3  For the IgG tracks retain every chromosome and the raw
        # run distribution. The header stores bp totals and weighted sums.
        intensity[[chr]] <- runs$value
        spans[[paste(name,chr)]] <- data.table(id=name,chrom=chr,
              n_intervals=nrow(runs),positive=sum(span[runs$value>0]),all_bases=sum(span),
              signal=chr_sum[[chr]],length=size)
        if (length(span)) {
            histogram <- table(head(span,1000L))
            spans_record <- data.table(id=name,chrom=chr,span=as.integer(names(histogram)),n=as.integer(histogram))
            write_precise(spans_record,file.path(folder,paste0(name,"_",chr,"_lengths.tsv")))
        }
        for (j in which(regions$chrom==chr)) {
            reg <- regions[j]
            left <- reg$start
            right <- reg$end
            middle <- window_signal(runs,left,right)
            bg <- window_signal(runs,left-1000000L,left)+window_signal(runs,right,right+1000000L)
            windows[[paste(name,chr)]] <- data.table(id=name,region=reg$region,region_sum=middle,
                 flank_sum=bg,relative_density=(middle/(right-left))/(bg/2e6))
        }
        if (name=="earlier_IgG_aligned_reads_ctrl" && chr %in% c("chr6","chr19")) {
            n <- length(by_chr[[chr]])
            probes <- if (chr=="chr6") c(0:4,129450:129469,(n-3L):(n-1L)) else c(1000:1009,50000:50009)
            native <- vapply(probes,function(bin) {
                v <- reticulate::py_to_r(bw$stats(chr,as.integer(step*bin),as.integer(step*(bin+1L)),
                                                  type="sum",exact=TRUE))
                if (is.null(v[[1]])) 0 else v[[1]]
            },numeric(1))
            tests[[chr]] <- data.table(chrom=chr,bin=probes,exact=native,
                                      integrated=by_chr[[chr]][probes+1L])
        }
    }
    if (ranking) {
        stopifnot(all(autosomes %in% names(by_chr)))
        saveRDS(by_chr[autosomes],file.path(folder,paste0(name,".rds")))
    }
    if (igg) {
        raw <- unlist(intensity,use.names=FALSE)
        first <- sort(unique(head(raw,200000L)))
        head_data <- bw$header()
        fields <- c("version","nLevels","nBasesCovered","minVal","maxVal","sumData","sumSquared")
        header <- lapply(fields,function(k) reticulate::py_to_r(float(head_data[[k]])))
        headers[[name]] <- cbind(data.table(id=name,n_chroms=length(sizes),autosomes=sum(names(sizes) %in% autosomes),
             n_intervals=length(raw),min=min(raw),max=max(raw),median=median(raw),distinct=length(first),
             first_values=paste(head(first,12L),collapse=",")),as.data.table(setNames(header,fields)))
    }
    bw$close()
    totals <- unlist(chr_sum)
    auto <- sum(totals[autosomes])
    track_totals[[name]] <- data.table(id=name,file=record$file,autosomal=auto,
                chrX=unname(totals["chrX"]),chrY=unname(totals["chrY"]),chrM=unname(totals["chrM"]),
                short_Y=y_p,sex_test=name %in% sex_ids)
    invisible(gc(FALSE))
}
summary <- rbindlist(track_totals)
summary[,`:=`(short_Y_per_million=1e6*short_Y/autosomal,chrX_over_auto=chrX/autosomal,
              chrY_over_auto=chrY/autosomal,chrM_over_auto=chrM/autosomal)]
igg_regions <- rbindlist(windows)
igg_regions[summary,on="id",fraction:=region_sum/i.autosomal]
print(igg_regions)
print(summary[sex_test==TRUE,.(id,short_Y_per_million,chrX_over_auto)])
print(rbindlist(headers))
write_precise(summary,file.path(out,"track_totals.tsv"))
write_precise(summary[sex_test==TRUE],file.path(out,"sex_screen.tsv"))
write_precise(rbindlist(headers),file.path(out,"igg_summary.tsv"))
write_precise(rbindlist(spans),file.path(out,"igg_chromosomes.tsv"))
write_precise(igg_regions,file.path(out,"igg_regions.tsv"))
write_precise(rbindlist(tests),file.path(out,"bin_tests.tsv"))
cat("Saved autosomal measurements and",length(tests),"chromosome checks in",out,"\n")
