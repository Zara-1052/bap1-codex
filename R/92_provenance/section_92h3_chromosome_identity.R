# 92_provenance/section_92h3_chromosome_identity.R
# Do complete 200 bp and 10 kb windows support the same track identities?
# Unit  one complete autosomal window in each adult H3K27me3 profile
# Inputs  92h1 public profiles, numbered laboratory BigWigs
# Outputs  92_provenance/tables/identity/{chr18_*,chr19_*,track_bins/}
# Working directory  research/R. Rscript 92_provenance/section_92h3_chromosome_identity.R

source("92_provenance/identity.R")
out <- "92_provenance/tables/identity"
folder <- file.path(out,"track_bins")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
samples <- fread(file.path(out,"public.tsv"),colClasses=list(character="date"))[mark=="me3"]
plotted <- fread(file.path(out,"plotted.tsv"))[mark=="me3"]
genome <- fread(file.path(out,"genome.tsv"))
focus <- Sys.getenv("AUDIT_TRACK_BINS","")

# 92h3.1  Use the two original window widths and preserve missing values ----
# Use the BigWig reader's default summary levels as in the archived
# queries. A missing response became zero before either comparison.
jobs <- if (nzchar(focus)) plotted[file %in% strsplit(focus,",",fixed=TRUE)[[1]]] else plotted
stopifnot(nrow(jobs)>0)
for (i in seq_len(nrow(jobs))) {
    info <- jobs[i]
    cat(format(Sys.time()),info$file,"\n")
    values <- list(small=track_bins(info$path,"chr18",genome[chrom=="chr18",length],200L),
                   large=track_bins(info$path,"chr19",genome[chrom=="chr19",length],10000L))
    saveRDS(values,file.path(folder,paste0(info$file,".rds")))
}
profiles <- lapply(samples$run,function(run) readRDS(file.path(out,"public_profiles",paste0(run,".rds"))))
signals <- lapply(plotted$file,function(file) readRDS(file.path(folder,paste0(file,".rds"))))
names(profiles) <- samples$library
names(signals) <- plotted$file

# 92h3.2  On chr19, require a positive value in all sixteen profiles -------
# Correlate a 10 kb mean signal with midpoint counts over the same retained
# windows. The two largest correlations can be very close.
x <- do.call(cbind,lapply(signals,"[[","large"))
y <- do.call(cbind,lapply(profiles,"[[","chr19_10kb"))
x[is.na(x)] <- 0
keep <- rowSums(x>0)==ncol(x) & rowSums(y>0)==ncol(y)
pairs <- identity_pairs(log1p(x[keep,]),log1p(y[keep,]))
pairs[,public:=paste(library,samples$date[match(library,samples$library)],sep="|")]
setnames(pairs,"track","plotted")
top <- pairs[order(-r),.(best=public[1],best_r=r[1],second=public[2],second_r=r[2]),by=plotted]
print(top)
write_precise(pairs,file.path(out,"chr19_pairs.tsv"))
write_precise(top,file.path(out,"chr19_best.tsv"))
write_precise(data.table(start=(seq_along(keep)-1L)*10000L,keep),file.path(out,"chr19_bins.tsv"))

# 92h3.3  On chr18, include a window if either set has positive signal -----
# Compare mean coverage across all bases in each 200 bp bin. Then remove
# same-genotype log means independently in each data set. A residual
# match is less sensitive to a pattern common to all controls or mutants.
x <- do.call(cbind,lapply(signals,"[[","small"))
y <- do.call(cbind,lapply(profiles,"[[","chr18_200bp"))
x[is.na(x)] <- 0
keep <- rowSums(!is.finite(x))==0 & rowSums(!is.finite(y))==0 &
        (rowSums(x)>0 | rowSums(y)>0)
cat(sum(keep),"of",length(keep),"chr18 windows used\n")
write_precise(data.table(start=(seq_along(keep)-1L)*200L,keep),file.path(out,"chr18_bins.tsv.gz"))
x <- x[keep,]
y <- y[keep,]
raw <- identity_pairs(x,y)
logs <- identity_pairs(log1p(x),log1p(y))
centred <- identity_pairs(remove_genotype(log1p(x),plotted$condition),
                          remove_genotype(log1p(y),samples$genotype))
stopifnot(identical(raw[,.(track,library)],centred[,.(track,library)]))
info <- match(raw$library,samples$library)
raw[,`:=`(run=samples$run[info],date=samples$date[info],r_log=logs$r,r_centred_log=centred$r)]
setnames(raw,"r","r_raw")
ranked <- melt(raw,measure.vars=c("r_log","r_centred_log"),variable.name="metric",value.name="r")
best <- ranked[order(-r),.(best_library=library[1],best_r=r[1],best_date=date[1],
                            second_library=library[2],second_r=r[2]),by=.(track,metric)]
print(best[metric=="r_centred_log"])
write_precise(raw,file.path(out,"chr18_pairs.tsv"))
write_precise(best,file.path(out,"chr18_best.tsv"))
n_fragments <- vapply(profiles,function(x) x$totals[chrom=="chr18",unique_q30],integer(1))
write_precise(samples[,.(library,run,date,fragments=n_fragments)],file.path(out,"chr18_counts.tsv"))
cat("Saved the single-chromosome identity tests in",out,"\n")
