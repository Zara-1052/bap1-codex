# 29_polycomb/section_29a9_off_sheet_peaks.R
# Do the four older P56 H3K27 peak labels agree with independent control signals?
# Unit    one unmasked autosomal peak in a September 2023 or listed BED file
# Inputs  29a8 source list, laboratory reference intervals, 29c04 masks and 02b individual profiles
# Outputs 29_polycomb/tables/support/ cross-mark overlaps, genotype-matched correlations and earlier failed comparison
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a9_off_sheet_peaks.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/support"
sources <- fread(file.path(out,"plot_sources.tsv"))
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
masks <- readRDS("29_coding/tables/masks.rds")
files <- anchor_paths()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
stopifnot(all(sources$sha256==fingerprint(sources$path)))
sources[,p56:=startsWith(basename(path),"230927_")]
stopifnot(all(is.na(sources$sheet_rep)==(sources$p56 & sources$mark %in% c("ac","me3"))))

# 29a9.1  Test which reference mark covers the midpoint ----
# Retain both labels where control acetylation and trimethylation
# overlap. Counts are per source, so a locus can occur in two files.
read_source <- function(i) {
  source <- sources[i]
  d <- fread(source$path,header=FALSE,select=1:5,col.names=c(coordinates,"integral","height"))
  d <- d[chrom %in% autos]
  d <- d[overlap_flags(d,masks)$clean]
  d[,c("center","width","density"):=list((start+end-1L)%/%2L,end-start,integral/(end-start))]
  stopifnot(all(d$width>0 & d$density>0))
  d[,c("file","mark","condition","listed","p56"):=list(basename(source$path),
        source$mark,source$gt,!is.na(source$sheet_rep),source$p56)]
  d
}
d <- rbindlist(lapply(seq_len(nrow(sources)),read_source))
points <- centered_region(d,0L)
keys <- c("file","mark","condition","listed","p56")
profiles <- d[,.(peaks=.N,median_width=median(as.numeric(width)),bases=sum(width)),by=keys]
for (label in c("normal","epi","P60")) {
  ac <- touching(points,read_intervals(files[paste0(label,"_ac")]))>0L
  me3 <- touching(points,read_intervals(files[paste0(label,"_me3")]))>0L
  count <- d[,.(ac_only=sum(ac[.I] & !me3[.I]),me3_only=sum(!ac[.I] & me3[.I]),both=sum(ac[.I] & me3[.I])),by=file]
  stopifnot(identical(count$file,profiles$file))
  profiles[,(paste0(label,c("_ac_only","_me3_only","_both"))):=count[,!"file"]]
}
print(profiles[,.(n=sum(peaks),acetylated=sum(normal_ac_only),trimethylated=sum(normal_me3_only)),by=.(mark,p56,listed)])
write_precise(profiles,file.path(out,"extra_profile.tsv"))

# 29a9.2  Measure seven adult signals over the full P56 spans ----
# The single-library comparisons also retain the 400 bp and five
# chromosome rule used for the earlier same-mark identification.
x <- d[p56==TRUE]
x[,fingerprint_panel:=width>=400L & chrom %in% paste0("chr",c(1L,2L,5L,8L,16L))]
profile_comparison <- function(signal) {
  by_track <- by_genotype <- list()
  for (genotype in c("ctrl","mut")) {
    tracks <- primary_tracks(signal,genotype)
    values <- vapply(tracks,function(id) signal_at(x,id,bins),numeric(nrow(x)))
    pooled <- rowMeans(values)
    for (id in unique(x$file)) {
      ix <- which(x$file==id)
      z <- x[ix]
      key <- paste(id,genotype)
      metadata <- data.table(file=id,mark=z$mark[1L],condition=z$condition[1L],signal,genotype)
      by_genotype[[key]] <- cbind(metadata,data.table(n=nrow(z),rho=cor(z$density,pooled[ix],method="spearman"),
                                      mean_track=mean(pooled[ix]),median_track=median(pooled[ix])))
      if (!signal %in% c("ac","me3","ub")) next
      keep <- ix[z$fingerprint_panel]
      baseline <- rowMeans(log2(pmax(values[keep,,drop=FALSE],.001)))
      residual <- log2(x$density[keep])-baseline
      by_track[[key]] <- rbindlist(lapply(tracks,function(track) {
        y <- values[keep,track]
        cbind(metadata,data.table(track,n=length(y),rho=cor(y,x$density[keep],method="spearman"),
                         residual=cor(log2(pmax(y,.001))-baseline,residual)))
      }))
    }
  }
  cat(signal,length(by_genotype),"genotype comparisons\n")
  list(pooled=rbindlist(by_genotype),single=if (length(by_track)) rbindlist(by_track) else NULL)
}
marks <- c("ac","me3","ub","atac","ring","k27me1","k4")
parts <- parallel::mclapply(marks,profile_comparison,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(marks[bad[1L]]," ",parts[[bad[1L]]])
summary <- rbindlist(lapply(parts,"[[","pooled"))
individual <- rbindlist(lapply(parts,"[[","single"))
print(summary[condition==genotype & signal %in% c("ac","me3","ub"),.(mark,signal,genotype,n,rho)])
write_precise(summary,file.path(out,"extra_correlations.tsv"))
write_precise(individual,file.path(out,"extra_library.tsv"))

# 29a9.3  Keep the first, incompatible residual check visible ----
# Section 29a8 subtracts a mean for the *source* genotype. The
# cross-mark calculation above uses that of the *track*. Their
# residual correlations coincide only when the genotypes also match.
first <- fread(file.path(out,"plot_correlations.tsv"))
comparison <- merge(individual[mark==signal],first[,.(file,track=plot,old_rho=rho,residual_r)],by=c("file","track"))
comparison[,same_genotype:=genotype==condition]
comparison[,residual_gap:=residual-residual_r]
print(comparison[,.(n=.N,disagree=sum(abs(residual_gap)>1e-7*abs(residual_r)),
     largest=max(abs(residual_gap))),by=same_genotype])
stopifnot(nrow(comparison)==nrow(individual[mark==signal]),max(abs(comparison$rho-comparison$old_rho))<1e-12,
          max(abs(comparison[same_genotype==TRUE,residual_gap]))<1e-12)
write_precise(comparison,file.path(out,"extra_old_comparison.tsv"))
cat("Saved the P56 investigation under",out,"\n")
