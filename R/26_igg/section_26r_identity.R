# 26_igg/section_26r_identity.R
# Are the two additional IgG controls independent of the earlier
# libraries? What measurement do their coverage tracks contain?
# Unit: a source file, a constant-valued interval or an isolated event.
# Inputs: two IgGnegCtrl tracks, older IgG track candidates and their
# BigWig contig dictionaries. No class or genotype information enters.
# Outputs: tables/identity/ file matches, interval properties, 50 bp
# integrals, isolated events and the highest 25 signal regions.
# Working directory: research/R
# Rscript 26_igg/section_26r_identity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
root <- "26_igg/tables"
out <- file.path(root,"identity")
dir.create(file.path(out,"bins"),recursive=TRUE,showWarnings=FALSE)
tracks <- igg_paths()
media <- Sys.getenv("BAP1_MEDIA","/media/rs_256")
locations <- file.path(media,c("pearson_corr","anjali_tests/pearson_corr"))
names <- c("IgG_aligned_reads_ctrl.bw","IgG_aligned_reads_mut.bw","IgG_aligned_ctrl.bw")
gap <- 2000L
maximum <- 1000L

# 26r.1  Compare complete files, including differently named copies ----
# Keep failed path probes. A renamed byte-identical file cannot offer
# a second replicate. The old file name is not genotype evidence.
prior <- as.vector(outer(locations,names,file.path))
files <- c(unname(tracks),prior)
table <- data.table(path=files,available=file.exists(files),bytes=file.size(files),
                    md5=unname(tools::md5sum(files)))
identity <- rbindlist(lapply(names(tracks),function(name) {
  i <- match(tracks[[name]],files)
  matches <- table[available==TRUE & md5==table$md5[i] & path %in% prior]
  matches[,identical_bytes:=vapply(path,function(p)
         system2("cmp",c("-s",shQuote(p),shQuote(tracks[[name]])))==0L,logical(1L))]
  cbind(track=name,matches)
}))
stopifnot(setequal(identity$track,names(tracks)),all(identity$identical_bytes))
print(identity)
write_precise(table,file.path(out,"paths.tsv"))
write_precise(identity,file.path(out,"identical.tsv"))

# 26r.2  Identify isolated coverage without assuming a fragment size ----
# A gap of at least 2 kb separates events. Count uninterrupted runs
# inside each event. Keep events no more than 1 kb wide. Their size in
# 50 bp bin hits is area divided by 50, including repeated coverage.
isolated <- function(table) {
  d <- as.data.table(table)[value>0]
  separation <- d$start-shift(d$end,fill=-gap)
  d[,event:=cumsum(separation>=gap)]
  d[,internal_gap:=separation>0 & separation<gap]
  d[,area:=value*(end-start)]
  events <- d[,.(start=min(start),end=max(end),binhits=sum(area)/50,
                 maxv=max(value),n_runs=1L+sum(internal_gap)),by=event]
  events[,extent:=end-start]
  events[extent<=maximum,!"event"]
}

# 26r.3  Preserve all autosomal bins, including uncovered bases ----
# Values are integrated over interval overlaps. The two top lists
# sort by interval height and by total area in 10 kb windows. Use
# the earlier tie ordering for the preliminary chromosome shortlists.
shortlist <- function(value,n) {
  ordering <- np$argsort(as.numeric(value))
  tail(as.integer(reticulate::py_to_r(ordering))+1L,n)
}
headers <- summaries <- events <- peaks <- broad <- chromosomes <- list()
for (name in names(tracks)) {
  path <- tracks[[name]]
  bw <- bw_reader$open(path)
  # pyBigWig returns integers wider than the R integer type. Convert
  # these small header dictionaries to double before the R transfer.
  builtin <- reticulate::import("builtins",convert=FALSE)
  raw_header <- bw$header()
  fields <- unlist(reticulate::py_to_r(builtin$list(raw_header$keys())))
  info <- setNames(lapply(fields,function(key)
               reticulate::py_to_r(builtin$float(raw_header[[key]]))),fields)
  stopifnot(info$nBasesCovered>0,info$sumSquared>=info$sumData)
  lengths <- unlist(reticulate::py_to_r(bw$chroms()))
  bw$close()
  headers[[name]] <- data.table(track=name,field=names(info),value=as.numeric(unlist(info)))
  by_chromosome <- list()
  for (chr in names(lengths)) {
    runs <- as.data.table(read_bigwig(path,chr))
    n <- lengths[chr]
    inside <- runs$end<n
    value <- runs$value
    total <- sum(value*(runs$end-runs$start))
    by_chromosome[[chr]] <- data.table(track=name,chrom=chr,bp=n,n_intervals=nrow(runs),area=total,
       interior=sum(inside),aligned=sum(inside & runs$start%%50==0L & runs$end%%50==0L),
       integer=all(value==round(value)))
    if (!chr %in% mouse_autosomes) next
    id <- paste(name,chr)
    events[[id]] <- cbind(track=name,chrom=chr,isolated(runs))
    peaks[[id]] <- cbind(track=name,chrom=chr,runs[shortlist(value,40L)])
    curve <- coverage_curve(runs)
    edges <- (0:ceiling(n/10000))*10000L
    sums <- diff(at_boundary(curve,edges))
    ix <- shortlist(sums,20L)
    broad[[id]] <- data.table(track=name,chrom=chr,start=edges[ix],end=edges[ix+1L],sum=sums[ix])
    bins <- diff(at_boundary(curve,(0:ceiling(n/50))*50L))
    stopifnot(all(bins==round(bins)),sum(bins)==total)
    saveRDS(as.integer(bins),file.path(out,"bins",paste0(name,"_",chr,".rds")))
    cat(format(Sys.time()),name,chr,nrow(runs),"intervals,",nrow(events[[id]]),"isolated\n")
  }
  signal <- rbindlist(by_chromosome)
  chromosomes[[name]] <- signal
  auto <- signal[chrom %in% mouse_autosomes,sum(area)]
  sx <- signal[chrom=="chrX",area]
  sy <- signal[chrom=="chrY",area]
  old <- unique(basename(identity[track==name,path]))
  stopifnot(length(old)==1L)
  summaries[[name]] <- data.table(track=name,md5_identical_to=old,
     header_sumData=info$sumData,header_maxVal=info$maxVal,n_contigs=nrow(signal),n_intervals=sum(signal$n_intervals),
     frac_inner_intervals_on_50bp_grid=sum(signal$aligned)/sum(signal$n_intervals),
     all_values_integer=all(signal$integer),sum_autosomes=auto,sum_chrX=sx,sum_chrY=sy,
     sum_chrM=signal[chrom=="chrM",area],sum_random_Un=signal[!chrom %in% c(mouse_autosomes,"chrX","chrY","chrM"),sum(area)],
     chrX_over_auto=sx/auto,chrY_over_auto=sy/auto)
}
s <- rbindlist(summaries)
# The historical grid ratio used all intervals in its denominator.
# Report the fraction among interior intervals separately.
contigs <- rbindlist(chromosomes)
ratios <- contigs[,.(reported=sum(aligned)/sum(n_intervals),interior_only=sum(aligned)/sum(interior),
                     omitted_terminals=sum(n_intervals-interior)),by=track]
for (size in c(42,120,150,200,250))
  s[,(paste0("approx_units_if_len_",size)):=sum_autosomes/(size+49)]
top <- rbindlist(peaks)[order(track,-value)][,head(.SD,25L),by=track]
windows <- rbindlist(broad)[order(track,-sum)][,head(.SD,25L),by=track]
windows[s,on="track",share_of_autosomal:=sum/i.sum_autosomes]
print(s)
print(ratios)
write_precise(s,file.path(out,"characterize_summary.tsv"))
write_precise(contigs,file.path(out,"contig_signal.tsv"))
write_precise(rbindlist(headers),file.path(out,"headers.tsv"))
write_precise(ratios,file.path(out,"grid_denominator.tsv"))
write_precise(top,file.path(out,"top_bins.tsv"))
write_precise(windows,file.path(out,"top_10kb.tsv"))
write_precise(rbindlist(events),file.path(out,"isolated_events.tsv.gz"))
cat("Saved source identities, signal diagnostics and events in",out,"\n")
