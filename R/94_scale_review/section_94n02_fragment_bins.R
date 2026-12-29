# 94_scale_review/section_94n02_fragment_bins.R
# Do the candidate reference bins carry the same fraction of each library?
# Unit    A unique autosomal fragment midpoint in one library.
# Inputs  94n01 masks and library key, 22d unique MAPQ ≥30 midpoint profiles.
# Outputs 94_scale_review/tables/{fragment_bins.rds,bin_depth.tsv,
#         fragment_remainders.tsv,bin_example.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n02_fragment_bins.R

source("94_scale_review/scale_inputs.R")
libraries <- read_scale("libraries.tsv")
bins <- readRDS(file.path(tables,"bin_eligibility.rds"))
first <- libraries[1,]

# 1. In 22d, retain one record per chromosome, left endpoint and
# positive span after the quality filter. For an even span use the
# right central base, left + floor(span/2), in zero-based coordinates.
# Both large bin sizes divide exactly into the original 50 bp units.
read_midpoints <- function(accession,chr) {
  readRDS(file.path(ub,"midpoints",paste0(accession,"_",chr,".rds")))
}
sum_bins <- function(midpoints,width) {
  k <- width%/%label_width
  n <- length(midpoints)%/%k
  stopifnot(all(midpoints>=0L))
  x <- matrix(midpoints[seq_len(n*k)],nrow=k)
  total <- as.integer(colSums(x))
  remainder <- sum(midpoints)-sum(total)
  # The original count routine reserved an extra bin per chromosome.
  # It never applied the readability mask to this shorter last bin.
  list(total=total,extra=remainder)
}
example <- read_midpoints(first$run_accession,"chr1")
profile <- sum_bins(example,15000L)
usable <- bins[["15000"]]
selected <- head(which(usable$chr=="chr1" & usable$keep))
show <- data.frame(usable[selected,],library=first$public_name,midpoints=profile$total[selected])
print(show)
save_scale(show,"bin_example.tsv")

# 2. Keep all counts for complete bins before any masking. In
# particular an eligible bin can contain some unreadable positions.
# The historical count includes all midpoints within that large bin.
counts <- lapply(bins,function(d) matrix(0L,nrow=nrow(d),ncol=nrow(libraries),
                      dimnames=list(NULL,libraries$public_name)))
indices <- lapply(bins,function(d) split(seq_len(nrow(d)),d$chr))
partial <- list()
for (i in seq_len(nrow(libraries))) {
  srr <- libraries$run_accession[i]
  name <- libraries$public_name[i]
  for (chr in chromosomes) {
    by_site <- read_midpoints(srr,chr)
    for (width in widths) {
      id <- as.character(width)
      z <- sum_bins(by_site,width)
      index <- indices[[id]][[chr]]
      stopifnot(length(z$total)==length(index))
      counts[[id]][index,i] <- z$total
      partial[[paste(name,chr,id)]] <- data.frame(library=name,chr,width,
             all=sum(by_site),complete=sum(z$total),remainder=z$extra)
    }
  }
  cat(name,"counted",sum(counts[["15000"]][,i]),"midpoints in complete 15 kb bins\n")
}
remainders <- do.call(rbind,partial)
saveRDS(counts,file.path(tables,"fragment_bins.rds"))
save_scale(remainders,"fragment_remainders.tsv")

# 3. The total used for scaling is the sum over eligible bins only.
# The extra bin contributes to the genome-wide quality check alone.
depth <- list()
for (id in names(counts)) {
  x <- counts[[id]]
  d <- bins[[id]]
  extra <- subset(remainders,width==as.integer(id))
  lost <- tapply(extra$remainder,extra$library,sum)
  stopifnot(all(colSums(x)+lost[colnames(x)]==libraries$n_unique))
  depth[[id]] <- data.frame(library=colnames(x),width=as.integer(id),
    original=libraries$n_unique,remainder=as.integer(lost[colnames(x)]),
    unreadable=colSums(x[!d$half_readable,]),cre=colSums(x[d$half_readable & d$cre,]),
    eligible=colSums(x[d$keep,]),half_open=colSums(x[d$keep_half_open,]))
}
summary <- do.call(rbind,depth)
stopifnot(with(summary,all(eligible+cre+unreadable+remainder==original)))
print(summary)
save_scale(summary,"bin_depth.tsv")
cat("Saved complete fragment count matrices and all exclusions in",tables,"\n")
