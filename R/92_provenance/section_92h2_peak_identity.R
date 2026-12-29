# 92_provenance/section_92h2_peak_identity.R
# Can mean signal inside control peaks identify the corresponding library?
# Unit  one control consensus peak and the plotted and public profiles across peaks
# Inputs  92h1 run registry, public counts, 02a BigWigs, 02b grids
# Outputs  92_provenance/tables/identity/{peak_best,peak_pairs,peak_means}.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92h2_peak_identity.R
# Historical exploratory test. The same library can win more than once.

source("92_provenance/identity.R")
out <- "92_provenance/tables/identity"
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
samples <- fread(file.path(out,"public.tsv"),colClasses=list(character="date"))
plotted <- fread(file.path(out,"plotted.tsv"))
marks <- c("ac","me3")

# 92h2.1  Decode the earlier BigWig queries and check them against direct sums
# pyBigWig uses stored summary levels by default. Send only the previously
# defined BED coordinates to its native reader. The second estimate sums
# the original 50 bp heights in R with partial-bin weights at each edge.
peak_means <- function(info,peaks) {
    bw <- reticulate::import("pyBigWig",convert=FALSE)$open(info$path)
    on.exit(bw$close())
    # This single batch of file reads saves one R/Python call per peak.
    read_means <- reticulate::py_eval(
       "lambda bw, C, S, E: [bw.stats(c, int(s), int(e), type='mean', exact=False)[0] for c,s,e in zip(C,S,E)]",
       convert=FALSE)
    native <- reticulate::py_to_r(read_means(bw,peaks$chrom,peaks$start,peaks$end))
    gaps <- lengths(native)==0L
    native[gaps] <- 0
    native <- as.numeric(unlist(native,use.names=FALSE))
    direct <- numeric(nrow(peaks))
    for (chr in unique(peaks$chrom)) {
        signal <- read_h5(file.path(bins,paste0(info$track,".h5")),chr)
        j <- which(peaks$chrom==chr)
        direct[j] <- signal_mean(signal,peaks$start[j],peaks$end[j])
    }
    cat(format(Sys.time()),info$file,nrow(peaks),"regions,",sum(gaps),"gaps,",
        sum(abs(native-direct)>1e-5),"means differ by more than 0.00001\n")
    data.table(mark=info$assay,track=info$file,chrom=peaks$chrom,start=peaks$start,end=peaks$end,
               missing=gaps,native,direct)
}

# 92h2.2  Compare the signal on log1p scale to each public library ---------
# Avoid pooling the controls. Correlate one plotted track at a time with
# each candidate's deduplicated MAPQ-30 midpoint counts over the same peaks.
all_means <- all_pairs <- list()
for (k in marks) {
    peaks <- fread(file.path(out,paste0("peaks_",k,".tsv")))
    libs <- samples[mark==k]
    tracks <- plotted[mark==k]
    public <- vapply(libs$run,function(run)
       readRDS(file.path(out,"public_profiles",paste0(run,".rds")))$peaks,integer(nrow(peaks)))
    colnames(public) <- libs$library
    for (i in seq_len(nrow(tracks))) {
        info <- tracks[i]
        means <- peak_means(info,peaks)
        all_means[[info$file]] <- means
        all_pairs[[info$file]] <- data.table(mark=info$assay,track=info$file,
              assumed_public=info$assumed,library=libs$library,n_peaks=nrow(peaks),
              native=as.numeric(cor(log1p(means$native),log1p(public))),
              direct=as.numeric(cor(log1p(means$direct),log1p(public))))
    }
}
pairs <- rbindlist(all_pairs)
write_precise(rbindlist(all_means),file.path(out,"peak_means.tsv.gz"))
write_precise(pairs,file.path(out,"peak_pairs.tsv"))

# 92h2.3  Count ties and repeated choices before interpreting any match ----
scores <- melt(pairs,measure.vars=c("native","direct"),variable.name="method",value.name="r")
best <- scores[order(-r),.(best_public=library[1],r_best=r[1],r_second=r[2],
             r_assumed=r[library==assumed_public[1]],ties=sum(r==r[1])),
             by=.(mark,method,track,assumed_public,n_peaks)]
best[,`:=`(matches_assumption=best_public==assumed_public,
       assumed_date=samples$date[match(assumed_public,samples$library)],
       best_date=samples$date[match(best_public,samples$library)])]
best[,n_wins:=.N,by=.(mark,method,best_public)]
print(best[method=="native",.(track,best_public,r_best,r_second,n_wins)])
write_precise(best,file.path(out,"peak_best.tsv"))
cat("Saved peak comparisons under",out,"\n")
