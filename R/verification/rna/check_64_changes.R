# From research/R in mariner_env after 64t
# Rscript verification/rna/check_64_changes.R
source("verification/rna/atac_checks.R")
source("64_atac/peak_intervals.R")
changes <- "64_atac/changes"
regional <- "64_atac/regional"
checks <- list()
readings <- read64("comparisons.tsv",changes)
rows <- read64("changed_rows.tsv.gz",changes)
stopifnot(!anyDuplicated(rows[c("choice","family","model","rid")]))
# Reconstruct summary changes from reported IDs and underlying test
# summaries by joining on branch names.
for (i in seq_len(nrow(readings))) {
  rec <- readings[i,]
  d <- rows[rows$family==rec$family & rows$model==rec$model,]
  n <- nrow(d)
  stopifnot(identical(d$call,!is.na(d$q) & d$q<.05),
      identical(d$updated_call,!is.na(d$updated_q) & d$updated_q<.05))
  lost <- d$call & !d$updated_call
  added <- d$updated_call & !d$call
  other <- d$call & d$updated_call & sign(d$lfc)!=sign(d$updated_lfc)
  missing <- xor(is.na(d$lfc),is.na(d$updated_lfc)) | xor(is.na(d$q),is.na(d$updated_q))
  stopifnot(all(lost | added | other | missing))
  expected <- data.frame(lost=sum(lost),added=sum(added),opposite=sum(other),missing_changed=sum(missing),
                         after=rec$before+sum(added)-sum(lost))
  checks[[paste0("contrast_",i)]] <- compare_sheet(rec[names(expected)],expected,paste(rec$family,rec$model),atol=0,rtol=0)
}
# Independent checks through the arithmetic and geometric fits
# of the fitted-sample omission.
for (root in c("64_atac","64_atac/arithmetic")) for (area in c("fullpeak","bed_full")) {
  folder <- file.path(root,"mutant_one",area)
  d <- read64("regions.tsv.gz",folder)
  summary <- read64("sensitivity.tsv",folder)
  stopifnot(nrow(summary)==6L,nrow(d)==148870L)
  for (name in c("diffbind_full_library","RLE_peaks")) {
    fit <- readRDS(file.path(folder,paste0(name,".rds")))
    g <- readRDS(file.path(root,"models",area,paste0(name,"+date.rds")))
    dd <- d[d$scale==name,]
    j <- match(dd$rid,as.numeric(fit$rows))
    stopifnot(!anyNA(j),!anyDuplicated(j),identical(fit$rows,g$rows),
      identical(rownames(fit$design),setdiff(rownames(g$design),"ATACmut1")),
      all(fit$design==g$design[rownames(fit$design),]))
    native <- data.frame(original=g$values$log2FoldChange[j],reduced=fit$values$log2FoldChange[j],
           original_q=g$values$padj[j],reduced_q=fit$values$padj[j])
    checks[[paste(root,area,name)]] <- compare_sheet(dd[names(native)],native,paste(root,area,name),
           atol=0,rtol=1e-12,signed=c("original","reduced"),hits=c("original_q","reduced_q"))
    for (scope in unique(summary$area)) {
      select <- switch(scope,all=rep(TRUE,nrow(dd)),outside=!dd$chr8_30_72,chr8_30_72=dd$chr8_30_72)
      z <- dd[select,]
      tab <- table(factor(z$first,levels=c(FALSE,TRUE)),factor(z$last,levels=c(FALSE,TRUE)))
      count <- data.frame(n=sum(tab),original=sum(tab[2,]),reduced=sum(tab[,2]),new=tab[1,2],lost=tab[2,1],retained=tab[2,2])
      obs <- summary[summary$area==scope & summary$scale==name,names(count)]
      label <- paste(root,area,name,scope)
      checks[[label]] <- compare_sheet(obs,count,label,atol=0,rtol=0)
    }
  }
}
# Compare later ancestry flags against an independent interval implementation.
flags <- read64("ancestry_flags.tsv.gz",regional)
ranges <- read64("chr8_boundaries.tsv",regional)
for (label in unique(ranges$method)) {
  s <- subset(ranges,method==label)
  gr <- GenomicRanges::GRanges(s$chrom,IRanges::IRanges(s$start_mb*1e6+1,s$end_mb*1e6))
  flag <- GenomicRanges::countOverlaps(bed_ranges(flags),gr)>0
  checks[[label]] <- compare_sheet(data.frame(masked=flags[[label]]),data.frame(masked=flag),
                                   paste("genomic assignment",label),atol=0,rtol=0)
}
stopifnot(sum(flags$call & flags$cluster)==3862L)
# Check the repaired nonpeak rules independently using half-open endpoints.
grid <- read64("background_support.tsv.gz",regional)
p <- read64("universe_fullpeak_autosomal.tsv.gz")
for (name in c("reported","reported_strict","bed_strict")) {
  expected <- logical(nrow(grid))
  for (chr in unique(grid$chr)) {
    j <- which(grid$chr==chr)
    q <- p[p$chr==chr,]
    a <- sort(q$start-5000L-as.integer(name!="bed_strict"))
    b <- sort(q$end+5000L+as.integer(name=="reported"))
    expected[j] <- findInterval(grid$end[j],a,left.open=TRUE)==findInterval(grid$start[j]-1L,b)
  }
  checks[[name]] <- compare_sheet(data.frame(background=grid[[name]]),data.frame(background=expected),
                                  paste("background",name),atol=0,rtol=0)
}
write_checks(do.call(rbind,checks),"verification/rna/64_changes.tsv")
