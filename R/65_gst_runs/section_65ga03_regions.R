# 65_gst_runs/section_65ga03_regions.R
# Which observed intervals identify the libraries in each GST table?
# Unit    A sampled peak of known width, or one decoded count column.
# Inputs  65ga01 lab tables and 04a mm10 sequence lengths.
# Outputs 65_gst_runs/tables/ identity_loci.tsv, read_rule_loci.tsv,
#         length_windows.tsv, normalized_factors.tsv and raw_{version}.rds.
# From research/R in mariner_env run   Rscript 65_gst_runs/section_65ga03_regions.R

source("65_gst_runs/input_tables.R")
n <- 2000L
seed <- 20261219L
versions <- c("feb","aug","agectrl","agemut")
genome <- read.delim("04_reference/tables/sequence.tsv")
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)

# 1. Sample without replacement within each autosomal result table,
# continuing the same generator across tables. The sorted sampled
# indices give the requested row order, not geographic order.
loci <- list()
for (version in versions) {
  d <- read_results(version,key)
  kept <- which(d$seqnames %in% autosomes)
  pick <- sort(array_from_file(rng$choice(length(kept),n,replace=FALSE)))+1L
  original_row <- kept[pick]
  loci[[version]] <- data.frame(d[original_row,key],table=version,auto_row=pick,original_row)
}
queries <- do.call(rbind,loci)
print(head(queries))
print(table(queries$table))
write_precise(queries,file.path(run_tables,"identity_loci.tsv"))

# 2. Each normalized count is an integer times one column-specific
# multiplier. A filtered table may have lost every count of one.
# Find the smallest feasible minimum among one, two, three and four.
# Preserve the historical failure at multiplier = minimum separately.
recover_column <- function(x) {
  positive <- min(x[x>0])
  gaps <- vapply(1:4,function(k) {
    scaled <- x/(positive/k)
    max(abs(scaled-round(scaled)))
  },0)
  k <- which(gaps<1e-6)[1]
  if (is.na(k)) {print(head(x));stop("Unable to recover integral GST counts")}
  factor <- positive/k
  raw <- round(x/factor)
  data.frame(factor,k,dev_at_one=gaps[1],max_dev=gaps[k],zeros=sum(raw==0),
             total=sum(raw),min_positive=positive)
}
samples <- counts <- list()
for (version in versions[-1]) {
  d <- read_normalized(version)
  labels <- names(d)[-(1:5)]
  factors <- do.call(rbind,lapply(d[labels],recover_column))
  raw <- round(sweep(as.matrix(d[labels]),2,factors$factor,"/"))
  storage.mode(raw) <- "integer"
  stopifnot(all(colSums(raw)==factors$total),all(raw>=0L))
  samples[[version]] <- data.frame(table=version,column=labels,factors)
  counts[[version]] <- list(interval=d[c(key,"width")],raw=raw,factor=setNames(factors$factor,labels))
  saveRDS(counts[[version]],file.path(run_tables,paste0("raw_",version,".rds")))
}
sizes <- do.call(rbind,samples)
print(sizes)
write_precise(sizes,file.path(run_tables,"normalized_factors.tsv"))

# 3. Independent checks sampled different positions. Here the
# column's own count must be at least three before sampling. Retain
# the original random order for the comparisons with the two BAMs.
conditional <- function(generator,version,column,label,size) {
  m <- counts[[version]]
  x <- m$raw[,column]
  eligible <- which(x>=3L & m$interval$seqnames %in% autosomes)
  draw <- array_from_file(generator$choice(length(eligible),as.integer(size),replace=FALSE))+1L
  picked <- eligible[draw]
  data.frame(table=version,column,label,m$interval[picked,key],source_row=picked,
             exported=x[picked],eligible=length(eligible))
}
test <- np$random$default_rng(7L)
mapping <- rbind(conditional(test,"aug","S50mut2","aug_calibration",400),
     conditional(test,"aug","S48mut1","aug_S48",400),
     conditional(test,"agemut","P90_mut1","age_S48",300),
     conditional(test,"agectrl","adult_ctrl6","map_ctrl6",150),
     conditional(test,"agemut","adult_mut6","map_mut6",150))
alternate <- np$random$default_rng(11L)
rules <- rbind(conditional(alternate,"aug","S50mut2","aug calib S50",300),
     conditional(alternate,"aug","S48mut1","aug S48",300),
     conditional(alternate,"agemut","P90_mut2","age calib S50",300),
     conditional(alternate,"agemut","P90_mut1","age S48",300))
inputs <- rbind(data.frame(seed=7L,mapping),data.frame(seed=11L,rules))
print(table(inputs$seed,inputs$label))
write_precise(inputs,file.path(run_tables,"read_rule_loci.tsv"))

# 4. A separate generator sampled one set of 100 shared 200 kb
# windows to estimate fragment lengths. Keep 5 Mb away from each edge.
length_rng <- np$random$default_rng(seed)
chrom <- autosomes[array_from_file(length_rng$choice(length(autosomes),100L))+1L]
last <- genome$length[match(chrom,genome$chrom)]-5000000L
start0 <- vapply(last,function(bound) as.numeric(reticulate::py_to_r(
   length_rng$integers(5000000L,as.integer(bound)))),0)
windows <- data.frame(chrom,start0,end=start0+200000L)
print(head(windows))
write_precise(windows,file.path(run_tables,"length_windows.tsv"))
cat("Saved",nrow(queries),"identity loci and",nrow(inputs),"rule checks in",run_tables,"\n")
