# 92_provenance/section_92q4_igg_deletion.R
# Is the contrast between the two IgG files consistent with a Bap1 deletion?
# Unit  integrated signal per base in the deletion interval and its two flanks
# Inputs  92q1 plotted tracks and IgG paths, 92q2 autosomal totals
# Outputs  92_provenance/tables/markers/{igg_bap1,igg_pair_equivalents,igg_tail}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92q4_igg_deletion.R
# This exploratory calculation does not establish the original donor identities.

source("92_provenance/marker_tracks.R")
out <- "92_provenance/tables/markers"
tracks <- fread(file.path(out,"tracks.tsv"))
totals <- fread(file.path(out,"track_totals.tsv"))
libraries <- tracks[startsWith(id,"earlier_IgG_") | startsWith(id,"plotted_H2AK119ub")]
regions <- sites[chrom=="chr14"]
pair_guess <- 7.46e6
pybw <- reticulate::import("pyBigWig",convert=FALSE)

# 92q4.1  Compare the same coverage scale in both assays ------------------
# The initial analysis clipped stored runs. The independent test decoded
# every base separately, replacing gaps by zero. Compare the two directly.
deletion <- function(info) {
    bw <- pybw$open(info$path)
    on.exit(bw$close())
    runs <- read_bigwig(info$path,"chr14",min(regions$start),max(regions$end))
    direct <- piece <- numeric(nrow(regions))
    for (j in seq_len(nrow(regions))) {
        a <- regions$start[j]
        b <- regions$end[j]
        values <- as.numeric(reticulate::py_to_r(bw$values("chr14",a,b,numpy=TRUE)))
        values[is.na(values)] <- 0
        direct[j] <- sum(values)
        piece[j] <- window_signal(runs,a,b)
    }
    stopifnot(identical(direct,piece))
    data.table(track=sub("^earlier_IgG_aligned_reads_","IgG_",info$id),deleted_sum=direct[1],
              flank_sum=sum(direct[-1L]),density_ratio=deletion_ratio(direct[1],sum(direct[-1L])))
}
measurements <- rbindlist(lapply(seq_len(nrow(libraries)),function(i) deletion(libraries[i])))
measurements[,genotype:=ifelse(grepl("ctrl",track,ignore.case=TRUE),"ctrl","mut")]
measurements[,assay:=ifelse(startsWith(track,"IgG_"),"IgG","H2AK119ub")]
ratios <- measurements[,.(n=.N,ratio=mean(density_ratio[genotype=="mut"])/
                    mean(density_ratio[genotype=="ctrl"])),by=assay]
print(measurements)
print(ratios)
write_precise(measurements,file.path(out,"igg_bap1.tsv"))

# 92q4.2  Approximate a count scale without interpreting it as real depth -
# Divide by the signal per concordant pair for one historical candidate.
# This assumes that the two tracks have the same signal scale and that
# normalized signal units act as independent pairs. Neither is known.
signal_per_pair <- totals[id=="earlier_IgG_aligned_reads_ctrl",autosomal]/pair_guess
estimated <- measurements[assay=="IgG",
        .(track,genotype,signal_per_pair,deleted=deleted_sum/signal_per_pair,flank=flank_sum/signal_per_pair)]
ctrl <- estimated[genotype=="ctrl"]
mut <- estimated[genotype=="mut"]
expected_odds <- ctrl$deleted/ctrl$flank*ratios[assay=="H2AK119ub",ratio]
p <- expected_odds/(1+expected_odds)
n <- round(mut$deleted+mut$flank)
k <- round(mut$deleted)
tail <- data.table(trials=n,deleted=k,observed=k/n,baseline=ctrl$deleted/(ctrl$deleted+ctrl$flank),
           expected=p,probability=pbinom(k-1L,n,p,lower.tail=FALSE),
           ub_ratio=ratios[assay=="H2AK119ub",ratio],igg_ratio=ratios[assay=="IgG",ratio])
print(tail)
write_precise(estimated,file.path(out,"igg_pair_equivalents.tsv"))
write_precise(tail,file.path(out,"igg_tail.tsv"))
cat("Saved the signal and approximate-count comparisons under",out,"\n")
