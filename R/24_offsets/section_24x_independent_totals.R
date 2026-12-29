# 24_offsets/section_24x_independent_totals.R
# Do the offsets persist with non-N bases or assembly-gap-filtered bins?
# Unit is a registered library under an alternative set of covered bases.
# Inputs are 02b autosomal profiles, native chrX BigWigs, 20a, 24q and
# the separate single-precision calculation in 24a.
# Outputs are tables/independent/totals_*.tsv, by_chromosome.tsv.gz and
# float32_pair.tsv. No 24r totals or quantiles are used here.
# Working directory is research/R
# Rscript 24_offsets/section_24x_independent_totals.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("24_offsets/height_distributions.R")
out <- "24_offsets/tables/independent"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
mask_dir <- "24_offsets/tables/mask"
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv",colClasses="character")
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character")
metadata <- fread("20_fragments/tables/local_bams.tsv",colClasses="character")
prior <- fread("24_scale/tables/track_totals.tsv",integer64="double")
sets <- c("adult_ub","adult_ac","adult_me3","adult_zub","adult_gst16","p12_ub","p12_me3")
chromosomes <- c(mouse_autosomes,"chrX")

# 24x.1  Define the seven comparison panels directly from the catalog ----
tracks[,id:=paste(stage,mark,sep="_")]
tracks[id=="adult_gst",id:="adult_gst16"]
tracks[stage=="P12",id:=tolower(id)]
samples <- tracks[id %in% sets]
samples[,genotype:=condition]
samples[,name:=track]
samples[,batch_alt:=""]
for (mark_name in c("ub","ac","me3")) {
  id_name <- paste0("adult_",mark_name)
  index <- which(samples$id==id_name)
  prefix <- c(ub="H2AK119ubLate",ac="H3K27acLate",me3="H3K27me3Late")[[mark_name]]
  genotype <- ifelse(samples$condition[index]=="ctrl","Ctrl","Mut")
  number <- as.integer(samples$replicate[index])
  initial <- paste0(prefix,genotype,number)
  samples[index,batch:=public$collection_date[match(initial,public$public_name)]]
  samples[index,name:=basename(path)]
  if (mark_name=="me3") {
    revised <- paste0(prefix,genotype,c(2L,1L,3L,4L)[number])
    samples[index,batch_alt:=public$collection_date[match(revised,public$public_name)]]
  }
}
run_id <- tstrsplit(metadata$flowcell_lane,":",fixed=TRUE)[[2L]]
samples[id=="adult_zub",batch_alt:=run_id[match(track,metadata$track)]]
stopifnot(!anyNA(samples$batch),!anyNA(samples$batch_alt))
print(samples[,.(n=.N,first=batch[1L],alternative=batch_alt[1L]),by=id])

# 24x.2  Integrate N intervals independently of the stored bin counts ----
# Up to a given boundary u, every complete hard-mask run counts at its
# full width and a partially traversed run contributes only its prefix.
n_before <- function(u,runs) {
  k <- findInterval(u,runs$start,left.open=TRUE)
  width <- runs$end-runs$start
  last <- pmax(k,1L)
  before <- c(0,cumsum(width))[last]
  partial <- pmin(width[last],u-runs$start[last])
  ifelse(k>0L,before+partial,0)
}
# Preserve the strided float32 sum for the two-track early H3K27ac
# diagnostic. The other measurements use the 24a full-panel calculation.
np <- reticulate::import("numpy",convert=FALSE)
add32 <- reticulate::py_get_attr(reticulate::py_get_attr(np,"add"),"accumulate")
single_sum <- function(y) {
  accumulated <- add32(np$asarray(y,dtype="float32"))
  float32(tail(as.numeric(reticulate::py_to_r(accumulated)),1L)*50)
}

# 24x.3  Use the same unmasked nonzero bin population for each run ----
# Adult GST is checked once across all batches and once within each
# batch. In every case pool the observations before computing p99.
measurements <- list()
for (chr in chromosomes) {
  mask <- readRDS(file.path(mask_dir,paste0(chr,".rds")))
  boundary <- pmin((0:mask$n)*50,mask$length)
  widths <- diff(boundary)
  usable_bp <- widths-diff(n_before(boundary,mask$runs))
  stopifnot(all(usable_bp==as.integer(mask$non_n)))
  for (chosen in sets) {
    selected <- samples[id==chosen]
    values <- lapply(seq_len(nrow(selected)),function(i) {
      if (chr=="chrX") {
        native <- read_signal_runs(selected$path[i],chr,mask$length)
        return(expand_signal(native,mask$n))
      }
      as.numeric(read_track(chr,selected$track[i],bins))
    })
    stopifnot(all(lengths(values)==mask$n))
    groups <- list(all=seq_along(values))
    if (chosen=="adult_gst16") {
      for (batch_id in unique(selected$batch)) {
        groups[[paste0("batch_",batch_id)]] <- which(selected$batch==batch_id)
      }
    }
    for (g in names(groups)) {
      members <- groups[[g]]
      nonzero <- Reduce(`|`,lapply(values[members],function(y) y>0))
      use <- nonzero & !mask$inclusive
      for (j in members) {
        y <- values[[j]]
        tag <- paste(chosen,g,selected$track[j],chr)
        hist <- frequency(y[use])
        # Exclude chrX from totals but include it in percentile counts.
        autosomal <- chr!="chrX"
        reduced <- chosen=="adult_ac" && selected$replicate[j]=="1" && autosomal
        totals <- data.table(id=chosen,group=g,track=selected$track[j],chrom=chr,
             T_nonN=if (autosomal) sum(y*usable_bp) else 0,
             T_opusbins64=if (autosomal) 50*sum(y[mask$opus]) else 0,
             T_all=if (autosomal) sum(y*widths) else 0,nonzero_bins=sum(y>0),
             plotted_bins=sum(use),pair_f32=if (reduced) single_sum(y[mask$opus]) else NA_real_)
        measurements[[tag]] <- list(hist=hist,totals=totals)
      }
    }
  }
  cat(chr,"checked",nrow(samples),"plotted libraries\n")
}
by_chromosome <- rbindlist(lapply(measurements,"[[","totals"))
write_precise(by_chromosome,file.path(out,"by_chromosome.tsv.gz"))
q <- rbindlist(lapply(names(measurements),function(key) {
  block <- measurements[[key]]
  cbind(block$totals[,.(track,group)],block$hist)
}))
percentiles <- q[,.(p99=quantiles(.SD,.99),nbins=sum(bins)),by=.(group,track)]
totals <- by_chromosome[group=="all",.(T_nonN=sum(T_nonN),T_opusbins64=sum(T_opusbins64),
                                     T_all=sum(T_all),nonzero_bins=sum(nonzero_bins)),by=track]
for (chosen in sets) {
  selected <- samples[id==chosen]
  table <- copy(selected[,.(track=name,path,genotype,batch,batch_alt)])
  table <- cbind(table,totals[match(selected$track,track),.(T_nonN,T_opusbins64,T_all,nonzero_bins)])
  if (chosen %in% c("adult_ac","adult_me3","adult_ub"))
    table[,T_opus_f32:=prior$old_total[match(track,prior$track)]]
  groups <- if (chosen=="adult_gst16") c("all",paste0("batch_",sort(unique(table$batch)))) else "all"
  for (g in groups) {
    estimates <- percentiles[group==g]
    index <- match(selected$track,estimates$track)
    table[,(paste0("p99_",g)):=estimates$p99[index]]
    table[,(paste0("nbins_",g)):=estimates$nbins[index]]
  }
  write_precise(table,file.path(out,paste0("totals_",chosen,".tsv")))
}
# The smaller two-library diagnostic kept a float32 running total across
# chromosomes. This differs from the full 24a sum of rounded chromosome totals.
pair <- by_chromosome[!is.na(pair_f32),.(t32=Reduce(function(a,b)float32(a+b),pair_f32),
                     t64=sum(T_opusbins64)),by=track]
pair[,ratio:=t32/t64]
print(pair)
write_precise(pair,file.path(out,"float32_pair.tsv"))
cat("Saved independent p99 and intensity totals in",out,"\n")

