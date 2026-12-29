# 29_marker_signals/section_29ms02_exclusive_bins.R
# Does the signal at bins unique to one H3K27me1 preparation identify the plotted track?
# Unit    a 50 bp bin on chr3, chr7, chr11, chr15 or chr19, using whole template spans
# Inputs  29ms01 nominated H3K27me1 files and original retained paired fragments, 02b native grids
# Outputs 29_marker_signals/tables/ me1_proxy_grid, grid QC and summary, full-vector checksums
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms02_exclusive_bins.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/proxy_tracks.R")
out <- marker_root
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
meta <- fread("29_coding/tables/coding_me1_libraries.tsv")
tracks <- proxy_key()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29ms02.1  Measure all eight candidates on the same native grid ----
# A positive template count gives presence. Private bins contain
# a fragment from exactly one preparation. Test both the complete
# archive and templates with MAPQ at least 30 on both mates.
compare_chromosome <- function(chr) {
  pa <- reticulate::import("pyarrow",convert=FALSE)
  pa$set_cpu_count(1L)
  pa$set_io_thread_count(1L)
  n <- ceiling(bp[[chr]]/50)
  all <- filtered <- matrix(0L,n,nrow(meta),dimnames=list(NULL,meta$key))
  for (i in seq_len(nrow(meta))) {
    y <- one_chromosome(meta$path[i],chr)
    all[,i] <- count_touched(y,bp[[chr]])
    filtered[,i] <- count_touched(y[mapq>=30L],bp[[chr]])
  }
  results <- support <- checks <- list()
  for (mode in c("all","map30")) {
    v <- if (mode=="all") all else filtered
    present <- v>0
    seen <- rowSums(present)
    logged <- log1p(v)
    checks[[mode]] <- data.table(chrom=chr,mode=mode,candidate=meta$key,n=n,
        sha256=vapply(seq_len(ncol(v)),function(i)
          digest::digest(writeBin(v[,i],raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE),""))
    means <- lapply(c("ctrl","mut"),function(g)rowMeans(logged[,meta$condition==g]))
    names(means) <- c("ctrl","mut")
    for (j in seq_len(nrow(tracks))) {
      condition <- tracks$condition[j]
      grid <- read_track(chr,tracks$track[j],bins)
      stopifnot(length(grid)==n,min(grid)>=0)
      positive <- grid>0
      target <- log1p(grid)
      step <- diff(target)
      support[[paste(mode,condition)]] <- data.table(assay=condition,mode=mode,chrom=chr,n_bins=n,
         empty=sum(seen==0L),positive_no_raw=sum(positive & seen==0L),private=sum(seen==1L),
         positive_private=sum(positive & seen==1L),detected=sum(positive))

      # 29ms02.2  Separate shared coverage from the individual signature ----
      # Check level, adjacent-bin change and residual from the
      # within-genotype mean. The original rho columns here are
      # ordinary Pearson correlations after log1p.
      for (k in seq_len(nrow(meta))) {
        measured <- present[,k]
        exclusive <- measured & seen==1L
        x <- logged[,k]
        residual <- x-means[[meta$condition[k]]]
        results[[length(results)+1L]] <- data.table(assay=condition,candidate=meta$key[k],
             nominated=meta$key[k]==candidates[[condition]],match_genotype=meta$condition[k]==condition,
             mode=mode,chrom=chr,n=n,proxy_positive=sum(positive),fragment_positive=sum(measured),
             exclusive=sum(exclusive),exclusive_positive=sum(positive & exclusive),
             exclusive_rate=sum(positive & exclusive)/sum(exclusive),positive_covered=sum(positive & measured),
             positive_uncovered=sum(positive & !measured),coverage_fraction=sum(positive & measured)/sum(positive),
             rho_level=cor(target,x),rho_step=cor(step,diff(x)),rho_residual=cor(target,residual))
      }
    }
    cat(chr,mode,n,"native bins\n")
  }
  list(results=rbindlist(results),support=rbindlist(support),checks=rbindlist(checks))
}
pieces <- parallel::mclapply(heldout,compare_chromosome,mc.cores=workers)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(heldout[bad[1L]]," ",pieces[[bad[1L]]])
results <- rbindlist(lapply(pieces,"[[","results"))
support <- rbindlist(lapply(pieces,"[[","support"))
checks <- rbindlist(lapply(pieces,"[[","checks"))

# 29ms02.3  Pool counts before computing coverage fractions ----
# The three correlations give every chromosome equal weight.
fields <- c("n","proxy_positive","fragment_positive","exclusive","exclusive_positive",
            "positive_covered","positive_uncovered")
summary <- results[,c(lapply(.SD,sum),list(rho_level=mean(rho_level),
      rho_step=mean(rho_step),rho_residual=mean(rho_residual))),
      by=.(assay,candidate,nominated,match_genotype,mode),.SDcols=fields]
summary[,exclusive_rate:=exclusive_positive/exclusive]
summary[,covered_rate:=positive_covered/proxy_positive]
print(summary[mode=="all",.(assay,candidate,nominated,exclusive_rate,covered_rate,rho_residual)])
write_precise(results,file.path(out,"me1_proxy_grid.tsv"))
write_precise(support,file.path(out,"me1_proxy_grid_qc.tsv"))
write_precise(summary,file.path(out,"me1_proxy_summary.tsv"))
write_precise(checks,file.path(out,"grid_checksums.tsv"))
cat("Saved",nrow(results),"track comparisons in",out,"\n")
