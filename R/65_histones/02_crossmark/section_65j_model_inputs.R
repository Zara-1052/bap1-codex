# 65_histones/02_crossmark/section_65j_model_inputs.R
# How does the choice of denominator change the relative amount
# of a mark we compare between mutants and controls?
# Unit    One autosomal laboratory peak by library, or one scale by library.
# Inputs  65h4 matrices and reference totals, 65i laboratory membership.
# Outputs 65_histones/02_crossmark/tables/models/<coordinate>_<quality>/
#         <analysis>/input.rds and tables/{scales,calibration}.tsv
# From research/R in R_env run
# Rscript 65_histones/02_crossmark/section_65j_model_inputs.R

suppressPackageStartupMessages(library(edgeR))
source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
panels <- read.delim(file.path(out,"panels.tsv"))
laboratory <- read.delim(file.path(out,"lab_rows.tsv.gz"))
libraries <- read.delim(file.path(out,"library_sizes.tsv"))
classes <- read.delim(file.path(out,"class_counts.tsv"))
peaks <- subset(read.delim(file.path(out,"regions.tsv.gz")),autosomal)
q15 <- readRDS(file.path(out,"q15.rds"))
q0 <- readRDS(file.path(out,"q0.rds"))
data.table::setDTthreads(1L)

# 1. Restrict 4C to the exact peak keys left by the lab. The other
# panels keep their own keys. This isolates the effect of changing
# counts and models from the effect of choosing a new site universe.
panel_counts <- function(panel,coordinate,quality) {
  lab <- laboratory[laboratory$analysis==panel$analysis & laboratory$auto,]
  samples <- libraries[libraries$mark==panel$mark,]
  samples <- samples[order(samples$genotype,samples$date,samples$sample),]
  source <- if (quality=="q15") q15 else q0
  counts <- source[[coordinate]][,samples$sample]
  stopifnot(!anyDuplicated(lab$peak_id),all(lab$peak_id %in%
    peaks$peak_id[peaks$set==panel$peakset]))
  y <- counts[lab$peak_id,,drop=FALSE]
  stopifnot(identical(rownames(y),lab$peak_id),identical(colnames(y),samples$sample))
  design <- data.frame(row.names=samples$sample,
      genotype=factor(samples$genotype,levels=c("ctrl","mut")),date=factor(samples$date))
  list(panel=panel,coordinate=coordinate,quality=quality,lab=lab,samples=samples,
       y=y,design=design,counts=counts)
}
four_c <- panel_counts(panels[1,],"lab","q15")
print(head(four_c$y))
print(model.matrix(~date+genotype,four_c$design))

# 2. A depth denominator compares percentages of the library. TMM
# centers ratios within the selected set. Compute its effective library
# as the product of the chosen column sum and its normalization factor.
tmm <- function(x) {
  model <- calcNormFactors(DGEList(x,lib.size=colSums(x)),method="TMM")
  list(size=model$samples$lib.size,factor=model$samples$norm.factors)
}
scales <- function(x) {
  samples <- x$samples
  cl <- classes[classes$mapq==x$quality,]
  cl <- cl[match(samples$sample,cl$sample),]
  stopifnot(identical(samples$sample,cl$sample),all(cl$total>0))
  # Both Q0 and Q15 models use Q15 genome bins. The >=20 threshold
  # applies across this mark's libraries before TMM and its column sums.
  genome <- q15$bins[,samples$sample]
  eligible <- rowSums(genome)>=20L
  bg <- tmm(genome[eligible,,drop=FALSE])
  peak <- tmm(x$y)
  depth <- as.numeric(cl$total)
  mut <- x$design$genotype=="mut"
  reference <- function(name,size,factor=rep(1,length(size))) {
    relative <- log2(size*factor/depth)
    data.frame(coordinate=x$coordinate,variant=x$quality,analysis=x$panel$analysis,
        sample=samples$sample,genotype=samples$genotype,date=samples$date,reference=name,
        size=as.numeric(size),factor=as.numeric(factor),effective=as.numeric(size*factor),
        norm_offset_vs_full=mean(relative[mut])-mean(relative[!mut]))
  }
  offsets <- rbind(reference("full",depth),
      reference("tmm",peak$size,peak$factor),reference("bg",colSums(genome[eligible,,drop=FALSE]),bg$factor),
      reference("quiet",samples$quiet),reference("quiet_bed",samples$quiet_bed))
  # ATAC has no own histone peak set. For histones the anchor is a
  # sum of overlapping fragments. The closure reference subtracts
  # a count of distinct midpoints in the mark's own 100 bp mask.
  if (x$panel$mark!="ATAC") {
    acetyl <- x$panel$mark=="H3K27ac"
    own <- if (acetyl) "inK27ac" else "inK27me3"
    anchor <- colSums(x$counts[peaks$set==own,,drop=FALSE])
    occupied <- if (acetyl) cl$ac_peak else cl$me3_peak
    flanks <- if (acetyl) cl$flank_me3 else cl$flank_ac
    offsets <- rbind(offsets,reference("anchor",anchor),reference("closure",depth-occupied),
                     reference("flank",flanks),reference("remote",cl$remote))
  }
  list(eligible_bins=which(eligible),offsets=offsets)
}
print(subset(scales(four_c)$offsets,sample==four_c$samples$sample[1],
             c(reference,size,factor,effective,norm_offset_vs_full)))

# 3. The lab's concentrations suggest a calibration check for four
# definitions of depth. Use +1 after averaging and only evaluate
# peaks supported by >=20 fragments across this panel's libraries.
calibration <- function(x,denominator) {
  depth <- x$samples[[denominator]]
  nc <- sweep(x$y,2,depth/mean(depth),"/")
  mut <- x$design$genotype=="mut"
  ctrl_mean <- log2(rowMeans(nc[,!mut])+1)
  mut_mean <- log2(rowMeans(nc[,mut])+1)
  use <- rowSums(x$y)>=20L
  observed <- (mut_mean-ctrl_mean)[use]
  lab <- x$lab[use,]
  data.frame(coordinate=x$coordinate,variant=x$quality,analysis=x$panel$analysis,
    libsize=denominator,n_peaks_ge20=sum(use),
    median_my_minus_lab_dConc=median(observed-lab$dConc),
    pearson_dConc=cor(observed,lab$dConc),pearson_Conc_ctrl=cor(ctrl_mean[use],lab$Conc_ctrl),
    median_ConcCtrl_offset=median(ctrl_mean[use]-lab$Conc_ctrl),
    lab_median_dConc=median(lab$dConc),my_median_dConc=median(observed))
}
print(calibration(four_c,"frag_autosomal_q15"))

# 4. Save identical ordered inputs for the factorial, post hoc and
# independent comparisons. The BED variant changes the left edge of
# the counted interval only. Its laboratory membership stays fixed.
size_names <- c("frag_autosomal_q15","frag_autosomal_all","proper","all_pairs")
conditions <- expand.grid(panel=seq_len(nrow(panels)),quality=c("q15","q0"),
                          coordinate=c("lab","bed"),stringsAsFactors=FALSE)
offsets <- comparisons <- list()
for (i in seq_len(nrow(conditions))) {
  cnd <- conditions[i,]
  x <- panel_counts(panels[cnd$panel,],cnd$coordinate,cnd$quality)
  s <- scales(x)
  offsets[[i]] <- s$offsets
  comparisons[[i]] <- do.call(rbind,lapply(size_names,function(key) calibration(x,key)))
  x$counts <- NULL
  x$eligible_bins <- s$eligible_bins
  x$offsets <- s$offsets
  dest <- file.path(out,"models",paste(x$coordinate,x$quality,sep="_"),x$panel$analysis)
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  saveRDS(x,file.path(dest,"input.rds"))
  cat(nrow(x$y),"peaks by",ncol(x$y),"libraries in",dest,"\n")
}
write_precise(do.call(rbind,offsets),file.path(out,"scales.tsv"))
write_precise(do.call(rbind,comparisons),file.path(out,"calibration.tsv"))
cat("Saved scale choices and comparisons in",out,"\n")
