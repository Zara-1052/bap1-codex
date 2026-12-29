# 29_me1_design/section_29md20_me3_identity.R
# Could either generic reference be a single historical H3K27me3 sample or an exact four-sample mixture?
# Unit    one matched 50 bp position in any of five held chromosomes and one candidate profile
# Inputs  29a6 and 29a8 identities, 20b regenerated P12 pairs, adult templates, 02b grids and two generic BigWigs
# Outputs 29_me1_design/tables/ figure_me3 identity, mixture and grid comparisons plus recovered peak measurements
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md20_me3_identity.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/reference_tracks.R")
out <- study_root
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
pairs <- Sys.getenv("BAP1_PAIR_DIR")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
masks <- readRDS("29_coding/tables/masks.rds")
paths <- reference_files()
identities <- fread("29_polycomb/tables/bam/fragment_identity.tsv")
catalog <- fread("29_coding/tables/libraries.tsv")
sources <- fread("29_polycomb/tables/support/plot_sources.tsv")[mark=="me3"]
historic <- fread("29_polycomb/tables/legacy/source_files.tsv")[name %in% c("normal_me3","P60_me3")]
write_precise(paths,file.path(out,"figure_me3_input.tsv"))

# 29md20.1  Follow the age-specific sample order into the grid ----
# The first two adult H3K27me3 tracks are reversed relative
# to the source sheet in both genotypes. Check these identities
# independently against the closest fragment profile.
libraries <- list()
for (assay_name in c("early","adult")) {
  age <- if (assay_name=="early") "P12" else "adult"
  s <- catalog[assay==assay_name][order(condition,rep)]
  if (assay_name=="early") s[,path:=file.path(pairs,paste0(key,".parquet"))]
  best <- unique(identities[assay==assay_name][order(-rho)],by="key")
  track_labels <- age_tracks(age)
  s[,track:=track_labels]
  s[,group:=paste(if (assay_name=="early") "P12" else "adult",condition,sep="_")]
  stopifnot(identical(s$track,best$track[match(s$key,best$key)]))
  if (assay_name=="adult") stopifnot(all(fingerprint(s$path)==s$sha256))
  libraries[[assay_name]] <- s
}
meta <- rbindlist(libraries)
stopifnot(nrow(meta)==16L,!anyDuplicated(meta$key),!anyDuplicated(meta$track))
print(meta[,.(key,track,age,group)])

# 29md20.2  Reuse two earlier normal references and the ten individual sources ----
# Retain peaks at least 400 bp wide outside the two blacklist
# types on the original held chromosomes. Integrate the exact
# individual grid across their actual base boundaries.
peak_sets <- function(data,reference=FALSE) {
  rows <- list()
  stopifnot(all(fingerprint(data$path)==data$sha256))
  for (i in seq_len(nrow(data))) {
    z <- fread(data$path[i],header=FALSE,select=1:5,col.names=c(coordinates,"integral","height"))
    z <- z[chrom %in% heldout & end-start>=400L]
    z <- z[which(overlap_flags(z,masks)$clean)]
    z[,density:=integral/(end-start)]
    z[,source:=if (reference) data$name[i] else basename(data$path[i])]
    rows[[i]] <- z
  }
  rbindlist(rows)
}
peaks <- rbind(peak_sets(sources),peak_sets(historic,TRUE))
stopifnot(uniqueN(peaks$source)==12L)
print(peaks[,.N,by=source])

# 29md20.3  Measure all sixteen libraries before counting exclusive bins ----
compare_reference <- function(chr) {
  pa <- reticulate::import("pyarrow",convert=FALSE)
  pa$set_cpu_count(1L)
  pa$set_io_thread_count(1L)
  y <- peaks[chrom==chr]
  n <- ceiling(bp[[chr]]/50)
  reference <- checks <- list()
  for (k in seq_len(nrow(paths))) {
    group <- paths$group[k]
    value <- candidate_grid(paths$path[k],chr)
    reference[[group]] <- value$signal
    checks[[group]] <- cbind(group=group,value$checks)
    y[,(paste0("alias_",group)):=signal_mean(value$signal,start,end)]
  }
  individual <- mixture <- grid <- list()
  for (method in c("plot","all","map30")) {
    signals <- matrix(0,n,nrow(meta))
    for (i in seq_len(nrow(meta))) {
      if (method=="plot") {
        v <- read_track(chr,meta$track[i],bins)
        y[,(meta$track[i]):=signal_mean(v,start,end)]
        if (meta$assay[i]=="adult") {
          gt <- meta$condition[i]
          g <- reference[[gt]]
          grid[[i]] <- data.table(group=gt,sample=meta$track[i],chrom=chr,n,
                intersection=sum(g>0 & v>0),union=sum(g>0 | v>0),r=cor(g,v),
                difference=cor(float32(diff(g)),float32(diff(v))))
        }
      } else {
        fragments <- one_chromosome(meta$path[i],chr)
        if (method=="map30") fragments <- fragments[mapq>=30L]
        v <- count_touched(fragments,bp[[chr]])
      }
      signals[,i] <- v
    }
    for (group in names(reference)) {
      tag <- paste(method,group)
      target <- reference[[group]]
      individual[[tag]] <- single_library_support(signals,target,meta,group,chr,method)
      if (method=="plot") mixture[[tag]] <- track_mixture(signals,target,meta,group,chr)
    }
    cat(chr,method,n,"bins and",nrow(meta),"library signals\n")
  }
  list(peaks=y,qc=rbindlist(checks),support=rbindlist(individual),models=rbindlist(mixture,fill=TRUE),
       steps=rbindlist(grid))
}
results <- parallel::mclapply(heldout,compare_reference,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(vapply(results,inherits,TRUE,"try-error"))
if (length(bad)) stop("Check reference at ",heldout[bad[1L]]," ",results[[bad[1L]]])
saveRDS(rbindlist(lapply(results,"[[","peaks")),file.path(out,"measured_peaks.rds"))
write_precise(rbindlist(lapply(results,"[[","qc")),file.path(out,"me3_off_grid.tsv"))
write_precise(rbindlist(lapply(results,"[[","steps")),file.path(out,"figure_me3_grid_check.tsv"))
write_precise(rbindlist(lapply(results,"[[","support")),file.path(out,"figure_me3_identity_native.tsv"))
models <- rbindlist(lapply(results,"[[","models"),fill=TRUE)
print(models[,.(missing=mean(missing_fraction),mean_r2=mean(r2)),by=.(file,group)])
write_precise(models,file.path(out,"figure_me3_identity_mixture.tsv"))
cat("Saved all held reference comparisons in",out,"\n")
