# 94_scale_review/section_94n01_background_regions.R
# What chromatin is treated as a background reference in adult H2AK119ub?
# Unit    A 15 kb or 10 kb autosomal bin containing 300 or 200 smaller intervals.
# Inputs  20a public metadata, 22a control labels and 22d midpoint library totals.
# Outputs 94_scale_review/tables/{libraries.tsv,cre_intervals.tsv,bin_eligibility.rds,
#         eligibility_summary.tsv,eligibility_changes.tsv,quiet_bins.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n01_background_regions.R

source("94_scale_review/scale_inputs.R")
metadata <- read_scale("public_metadata.tsv",public)
keys <- read_scale("class_counts.tsv",ub)
classes <- read_scale("class_key.tsv",ub)
sites <- data.frame(chr=c("chr6","chr8","chr8"),start=c(64725000L,49660000L,30000000L),
                    end=c(64735000L,49835000L,43000000L))
save_scale(sites,"cre_intervals.tsv")

# 1. Use all adult names ending in one genotype and one replicate
# digit. The first two dates contribute one pair each. On later
# dates a second library per genotype is available.
d <- metadata[grepl("^H2AK119ubLate(Ctrl|Mut)[0-9]$",metadata$public_name),]
key <- keys[match(d$run_accession,keys$srr),]
d$genotype <- ifelse(grepl("Mut",d$public_name),"mut","ctrl")
stopifnot(nrow(d)==12L,!anyDuplicated(d$public_name),!anyDuplicated(d$run_accession),
          identical(key$library,d$public_name),identical(key$date,d$collection_date),
          identical(key$genotype,d$genotype))
libraries <- cbind(d[c("run_accession","public_name","collection_date","genotype","sex","age")],
          key[c("n_all","n_q30","n_unique","readable_total")])
print(libraries)
print(with(libraries,table(collection_date,genotype)))
save_scale(libraries,"libraries.tsv")

# 2. A complete large bin is eligible if at least half of its 50 bp
# positions have a readable label. A terminal remainder never enters.
# The historical Cre mask excludes the bin containing the right end
# even if the coordinate lies exactly on the next bin's left boundary.
# Show the half-open alternative separately.
unreadable <- classes$code[classes$class=="unreadable"]
quiet <- classes$code[classes$class %in% c("quiet_inter","quiet_genic")]
make_bins <- function(label,chr,w) {
  k <- w%/%label_width
  n <- length(label)%/%k
  blocks <- matrix(label[seq_len(n*k)],nrow=k)
  readable <- colSums(blocks!=unreadable)
  unmarked <- colSums(blocks==quiet[1] | blocks==quiet[2])
  start <- (seq_len(n)-1L)*w
  end <- start+w
  remove <- remove_open <- rep(FALSE,n)
  for (i in which(sites$chr==chr)) {
    remove <- remove | (end>sites$start[i] & start<=sites$end[i])
    remove_open <- remove_open | (end>sites$start[i] & start<sites$end[i])
  }
  enough <- 2L*readable>=k
  data.frame(chr,start,end,width=w,readable,unmarked,slots=k,
         cre=remove,cre_half_open=remove_open,half_readable=enough,
         keep=enough & !remove,keep_half_open=enough & !remove_open)
}
example <- readRDS(file.path(ub,"labels/chr8.rds"))$lab
one <- make_bins(example,"chr8",10000L)
print(subset(one,start>=42990000L & start<=43010000L))
print(with(one,table(half_readable,cre)))

# 3. Preserve chromosome order when concatenating bins. Summarize
# quiet bases within a readable bin and the prevalence of majority
# quiet bins. These are different from the fraction of reads in them.
bins <- summary <- list()
for (size in widths) {
  measured <- list()
  for (chr in chromosomes) {
    label <- readRDS(file.path(ub,"labels",paste0(chr,".rds")))$lab
    x <- make_bins(label,chr,size)
    measured[[chr]] <- x
    summary[[paste(chr,size)]] <- data.frame(chr,width=size,slots=length(label),
       remainder=length(label)%%(size%/%label_width),complete=nrow(x),
       too_sparse=sum(!x$half_readable),at_half=sum(2*x$readable==x$slots),
       removed_cre=sum(x$half_readable & x$cre),retained=sum(x$keep),
       half_open=sum(x$keep_half_open))
  }
  all <- do.call(rbind,measured)
  all$bin <- seq_len(nrow(all))
  bins[[as.character(size)]] <- all
}
coverage <- do.call(rbind,summary)
changes <- do.call(rbind,lapply(bins,function(x) subset(x,keep!=keep_half_open)))
share <- do.call(rbind,lapply(bins,function(x) {
  z <- x[x$keep,]
  p <- z$unmarked/z$readable
  data.frame(width=z$width[1L],eligible=nrow(z),median_fraction=median(p),
       majority_quiet=sum(p>.5),entirely_quiet=sum(p==1),
       pooled_fraction=sum(z$unmarked)/sum(z$readable))
}))
print(aggregate(cbind(retained,removed_cre,at_half,half_open)~width,coverage,sum))
print(changes)
print(share)
saveRDS(bins,file.path(tables,"bin_eligibility.rds"))
save_scale(coverage,"eligibility_summary.tsv")
save_scale(changes,"eligibility_changes.tsv")
save_scale(share,"quiet_bins.tsv")
cat("Saved the two bin definitions and both Cre conventions in",tables,"\n")
