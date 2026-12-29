source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/chromhmm/results"
out <- "29_chromhmm/tables"
verify <- file.path(dirname(reference),"verify/results")
source("shared/intervals.R")
dest <- file.path(out,"peaks")
keys <- c("chrom","start","end")
segments <- new("state_segments.tsv.gz")[main==TRUE]
sizes <- new("chromosomes.tsv")
peaks <- readRDS(file.path(dest,"coordinate_sets.rds"))
bins <- readRDS(file.path(dest,"occupied_bins.rds"))
state_bins <- readRDS(file.path(out,"state_bins.rds"))
hits <- readRDS(file.path(dest,"state_hits.rds"))
pair <- new("peaks/paired_sets.tsv")
selected <- new("peaks/selection.tsv.gz")
stopifnot(length(peaks)==88L,length(hits)==88L,length(bins)==88L)
# The full spans and directions used by the original work must agree
# after reconstructing the BED from inclusive workbook fields.
full <- new("peaks/diffbind.tsv.gz")
for (name in unique(full$peakset)) {
  file <- paste0(sub("DB_","",name),".bed.gz")
  original <- fread(file.path("../paper/fullpeaks",file),header=FALSE,col.names=c(keys,"class"))
  actual <- full[peakset==name,.(chrom,start,end,class)]
  compare_tables(paste0("29ch05_",name),actual,original,keys)
}
# Independently count hits and exclusions directly on ordered edges,
# before conversion to bins. Overlap requires both half-open inequalities.
for (i in 1:nrow(pair)) {
  a <- peaks[[pair$query[i]]]
  b <- peaks[[pair$other[i]]]
  expected <- integer(nrow(a))
  for (chr in sizes$chrom) {
    j <- which(a$chrom==chr)
    y <- b[chrom==chr]
    expected[j] <- findInterval(a$end[j],sort(y$start),left.open=TRUE)-findInterval(a$start[j],sort(y$end))
  }
  label <- pair$selection[i]
  source <- selected[selection==label]
  id <- match(a$source_row,source$source_row)
  stopifnot(!anyNA(id),all(source$overlaps[id]==expected),all(source$exclusive[id]==(expected==0L)),
            identical(peaks[[label]]$source_row,a$source_row[expected==0L]))
}
cat("All",nrow(selected),"directional peak decisions checked on exact BED edges\n")
# Recover all 200 bp occupancy IDs independently as IRanges unions.
# State hits on each peak count intersection with disjoint segments
# after expanding just that peak to the bin edges.
bounds <- function(x) {
   start <- floor(x$start/200)
   end <- ceiling(x$end/200)
   chromosome <- match(x$chrom,sizes$chrom)
   offset <- c(0L,cumsum(sizes$bins))[chromosome]
   IRanges::IRanges(offset+start+1L,offset+end)
}
state_ranges <- bounds(segments)
field_counts <- list()
for (label in names(peaks)) {
  x <- peaks[[label]]
  raw <- bounds(x)
  merged <- IRanges::reduce(raw)
  marked <- sequence(IRanges::width(merged),from=IRanges::start(merged))
  stopifnot(identical(marked,bins[[label]]),identical(x$source_row,hits[[label]]$source_row))
  pairs <- IRanges::findOverlaps(raw,state_ranges)
  a <- S4Vectors::queryHits(pairs)
  b <- S4Vectors::subjectHits(pairs)
  count <- pmin(IRanges::end(raw)[a],IRanges::end(state_ranges)[b])-
            pmax(IRanges::start(raw)[a],IRanges::start(state_ranges)[b])+1L
  exact <- data.table(id=a,state=segments$state[b],count=count)[,.(total=sum(count)),by=.(id,state)]
  for (state_name in names(state_bins)) {
    indices <- exact[state==state_name]
    test <- integer(nrow(x))
    test[indices$id] <- indices$total
    if (!identical(test,hits[[label]][[state_name]])) {
      print(head(x[test!=hits[[label]][[state_name]]]))
      stop(label," ",state_name)
    }
  }
  field_counts[[label]] <- data.table(peakset=label,peaks=nrow(x),bins=length(marked),pairs=length(a))
}
check <- rbindlist(field_counts)
print(check[,.(sets=.N,peaks=sum(peaks),bins=sum(bins),pairs=sum(pairs))])
write_precise(check,"verification/chromatin/fields/29ch07_assignments.tsv")
for (name in c("state_mark_overlap","source_wt_vs_bap1ctrl")) {
  label <- paste0(name,".tsv")
  x <- record(dest,label)
  y <- old(label)
  fields <- names(y)
  measures <- intersect(fields,c("p_state","p_genome","fold","share_of_peakbins","frac_peaks_hit"))
  compare_printed(paste0("29ch07_",name),x[,..fields],y,c("peakset","state"),"%.5g",quantities=measures)
  point <- merge(x[,.(peakset,state,fold)],y[,.(peakset,state,fold)],by=c("peakset","state"))
  print(point[sign(fold.x-1)!=sign(fold.y-1)])
}
cat("Every full-width DiffBind key, exclusive peak, occupied position, state assignment and aggregate checked\n")
