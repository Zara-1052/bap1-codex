# 92_provenance/section_92h4_track_residuals.R
# After removing shared genotype patterns, which public libraries match the tracks?
# Unit  complete 1 kb window on chr1–10 for each of three adult assays
# Inputs  92h1 all-fragment midpoint counts and 02b exact 50 bp signals
# Outputs  92_provenance/tables/identity/{bins_1kb,depths_1kb,pairs_1kb,best_1kb}.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92h4_track_residuals.R

source("92_provenance/identity.R")
out <- "92_provenance/tables/identity"
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
samples <- fread(file.path(out,"public.tsv"),colClasses=list(character="date"))
plotted <- fread(file.path(out,"plotted.tsv"))
genome <- fread(file.path(out,"genome.tsv"))[1:10]
marks <- c("me3","ac","ub")
window <- 1000L
threshold <- 5L

# 92h4.1  Integrate signal over complete windows ---------------------------
# The 02b grid contains the original 50 bp heights. Its contiguity and
# alignment checks allow summing exactly 20 cells per whole kb. Retain bp
# times height, since the reference normalized these integrals by column.
genome[,windows:=length%/%window]
positions <- genome[,.(start=(seq_len(windows)-1L)*window),by=chrom]
plotted_profile <- function(id) {
    file <- file.path(bins,paste0(id,".h5"))
    x <- lapply(seq_len(nrow(genome)),function(j) {
        h <- read_h5(file,genome$chrom[j])
        used <- genome$windows[j]*20L
        colSums(matrix(h[seq_len(used)],nrow=20L))*50
    })
    unlist(x,use.names=FALSE)
}

# 92h4.2  Keep the same rows in all columns of a given mark ----------------
# Test the public mean *before* normalizing. Use every public fragment in
# this comparison, even those failing the peak test's MAPQ filter.
# Scale each retained column to a million and then take log(1 + x).
per_million <- function(x) log1p(sweep(x,2L,colSums(x),"/")*1e6)
compare_mark <- function(k) {
    libs <- samples[mark==k]
    tracks <- plotted[mark==k]
    cat(format(Sys.time()),k,nrow(tracks),"tracks and",nrow(libs),"public libraries\n")
    x <- vapply(tracks$track,plotted_profile,numeric(nrow(positions)))
    y <- vapply(libs$run,function(run)
        readRDS(file.path(out,"public_profiles",paste0(run,".rds")))$chr1_10_1kb,integer(nrow(positions)))
    colnames(x) <- tracks$short
    colnames(y) <- paste(libs$library,libs$date,sep="|")
    keep <- rowMeans(y)>=threshold & rowSums(!is.finite(x))==0L
    cat(sum(keep),"of",length(keep),"windows pass\n")
    x <- x[keep,]
    y <- y[keep,]
    depth <- rbind(data.table(source="plot",id=colnames(x),total=colSums(x)),
                   data.table(source="public",id=colnames(y),total=colSums(y)))
    p <- per_million(x)
    q <- per_million(y)
    original <- identity_pairs(p,q)
    centred <- identity_pairs(remove_genotype(p,tracks$condition),remove_genotype(q,libs$genotype))
    stopifnot(identical(original[,.(track,library)],centred[,.(track,library)]))
    pairs <- original[,.(plotted=track,public=library,resid_r=centred$r,raw_r=r)]
    list(keep=keep,depth=depth,pairs=pairs)
}

# 92h4.3  Check H3K27me3 before extending this test to other marks ---------
# The public candidate suffix contains a collection date. Rank the
# within-genotype residual correlations over *both* genotypes. Preserve
# all runner-up values so the degree of ambiguity remains visible.
results <- list(me3=compare_mark("me3"))
print(results$me3$pairs[plotted=="ctrl1"][order(-resid_r)])
for (k in marks[-1]) {
    invisible(gc(FALSE))
    results[[k]] <- compare_mark(k)
}
for (k in marks) positions[,(k):=results[[k]]$keep]
depth <- rbindlist(lapply(results,"[[","depth"),idcol="mark")
pairs <- rbindlist(lapply(results,"[[","pairs"),idcol="mark")
best <- pairs[order(-resid_r),.(public=public[1],resid_r=resid_r[1],raw_r=raw_r[1],
                               runner_up=resid_r[2],second=public[2]),by=.(mark,plotted)]
key <- plotted[,.(mark,plotted=short,file,assumed)]
best <- merge(key,best,by=c("mark","plotted"),all=TRUE)
best[,`:=`(library=sub("[|].*","",public),date=sub("^.*[|]","",public))]
best[,matches_assumption:=assumed==library]
stopifnot(!anyNA(best))
print(best[,.(file,library,date,resid_r,runner_up,matches_assumption)])
write_precise(positions,file.path(out,"bins_1kb.tsv.gz"))
write_precise(depth,file.path(out,"depths_1kb.tsv"))
write_precise(pairs,file.path(out,"pairs_1kb.tsv"))
write_precise(best,file.path(out,"best_1kb.tsv"))
cat("Saved all 1 kb identities under",out,"\n")
