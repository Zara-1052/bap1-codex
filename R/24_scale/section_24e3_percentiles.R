# 24_scale/section_24e3_percentiles.R
# Does the 99th percentile fall in similar territories in both genotypes?
# Unit: a 50 bp bin in one library, then a region or a class.
# Inputs: 24e2 chromosome measurements and the 24c fragment counts.
# Outputs: tables/trace/quantiles.tsv, threshold_location.tsv and fractions,
# class_sums.tsv, region_sums.rds, chr19_mapping.tsv and rounding_by_track.tsv.
# Working directory: research/R
# Rscript 24_scale/section_24e3_percentiles.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- file.path(peak_result_dir("24_scale","tables"),"trace")
chromosomes <- c(mouse_autosomes,"chrX")
catalog <- fread("24_scale/tables/trace/version_hashes.tsv",na.strings="NA")
libs <- catalog$lib
territory <- c(class_names,"chrX","none","ub_up","ub_down","ub_invariant")
files <- file.path(out,"chromosomes",paste0(chromosomes,".rds"))
data <- setNames(lapply(files,readRDS),chromosomes)
stopifnot(identical(vapply(data,"[[","", "chr",USE.NAMES=FALSE),chromosomes))
classes <- rbindlist(lapply(data,"[[","totals"),idcol="chrom")
freq <- rbindlist(lapply(data,"[[","frequency"),idcol="chrom")
dates <- catalog[,.(lib,date,genotype)]
depth <- rbindlist(lapply(file.path("24_scale/tables/trace",paste0("depth_",libs,".tsv")),fread))[
  ,.(n_all=sum(n_all),n_unique=sum(n_unique)),by=lib][match(libs,lib)]

# 24e3.1  What does one library contribute around the threshold? ----
# The ordered heights include zeros in this library whenever another
# library has signal. A height can represent many tied bins across classes.
# Reconstruct the two adjacent ranks in the type-7 sample quantile.
quantile_by_count <- function(d,p) {
  tally <- d[,.(n=sum(bins)),by=height][order(height)]
  at <- 1 + p*(sum(tally$n)-1)
  rank <- floor(at)
  cumulative <- cumsum(tally$n)
  lower <- tally$height[findInterval(rank-1,cumulative)+1L]
  upper <- tally$height[findInterval(rank,cumulative)+1L]
  lower + (at-rank)*(upper-lower)
}
trial <- freq[type=="rnorm" & lib=="Ctrl1"]
threshold <- quantile_by_count(trial,.99)
print(trial[height>=threshold,.(n_bins=sum(bins)),by=lab])
cat("Ctrl1",threshold,"at rank",1+.99*(sum(trial$bins)-1),"including ties\n")

quantiles <- freq[,{
  q <- quantile_by_count(.SD,c(.985,.99,.995))
  auto <- .SD[lab!=8L]
  list(n_bins_kept=sum(bins),n_bins_kept_autosomal=sum(auto$bins),
       z99=q[2],z99_autosomes=quantile_by_count(auto,.99),
       z985=q[1],z995=q[3],frac_kept_zero=sum(bins[height==0])/sum(bins))
},by=.(type,lib)]
quantiles[,nf_z99:=z99/z99[lib=="Ctrl1"],by=type]
quantiles[,nf_z99_autosomes:=z99_autosomes/z99_autosomes[lib=="Ctrl1"],by=type]
print(quantiles[type=="input",.(lib,z99,nf_z99,frac_kept_zero)])
write_precise(quantiles,file.path(out,"quantiles.tsv"))

# 24e3.2  Count ties at the boundary in both the top and the nearby band ----
# The primary class and H2AK119ub overlay are two different partitions.
# The overlay calls came from the same libraries, so their enrichment is
# descriptive. It does not independently validate the threshold choice.
tally_bins <- function(d) {
  by_class <- vapply(0:8,function(i)sum(d$bins[d$lab==i]),0)
  by_call <- vapply(0:3,function(i)sum(d$bins[d$ovl==i]),0)
  stopifnot(sum(by_class)==sum(by_call))
  setNames(as.list(c(sum(by_class),by_class,by_call)),c("n_bins",paste0("n_",territory)))
}
tagged <- merge(freq,quantiles[,.(type,lib,z985,z99,z995)],by=c("type","lib"),sort=FALSE)
top <- tagged[height>=z99,tally_bins(.SD),by=.(type,lib)]
band <- tagged[height>=z985 & height<=z995,tally_bins(.SD),by=.(type,lib)]
location <- rbindlist(list(top1pct=top,band985_995=band),idcol="selection")
fractions <- copy(location)
for (field in territory) {
  col <- paste0("n_",field)
  fractions[,(col):=get(col)/n_bins]
  setnames(fractions,col,paste0("f_",field))
}
fractions[,genotype:=dates$genotype[match(lib,dates$lib)]]
print(fractions[type=="rnorm",.(me3=mean(f_me3_only),up=mean(f_ub_up),active=mean(f_active)),
                by=.(selection,genotype)])
write_precise(location,file.path(out,"threshold_location.tsv"))
write_precise(fractions,file.path(out,"threshold_fractions.tsv"))

# 24e3.3  Reapply the measured scaling and round at the BigWig boundary ----
# BigWig stores single-precision values. The lab divided every output
# bin by the factor, even bins excluded from estimating the percentile.
pairs <- rbindlist(lapply(data,"[[","scaled"),idcol="chrom")
normalizer <- quantiles[type=="input"]
pairs[,factor:=normalizer$nf_z99[match(lib,normalizer$lib)]]
pairs[,predicted:=float32(round(before/factor,2L))]
rounding <- pairs[,.(n=sum(bins),different=sum(bins[predicted!=after]),
                     maximum=max(abs(predicted-after)),mean_abs=weighted.mean(abs(predicted-after),bins)),
                  by=lib]
print(rounding)
write_precise(rounding,file.path(out,"rounding_by_track.tsv"))
write_precise(pairs[predicted!=after],file.path(out,"rounding_exceptions.tsv.gz"))

# 24e3.4  Recover independent region and class observations ----
# Repeated coordinates in a BED file retain separate row numbers here.
# The regional analysis will collapse exact duplicates at the next step.
classes[,unit:=territory[field]]
sums <- dcast(classes,type+lib~unit,value.var="total",fun.aggregate=sum)
sums[,n_fragments:=fcase(type=="frag_all",depth$n_all[match(lib,depth$lib)],
                          type=="frag_q30u",depth$n_unique[match(lib,depth$lib)])]
setcolorder(sums,c("type","lib","n_fragments",territory))
write_precise(sums,file.path(out,"class_sums.tsv"))
regions <- readRDS(file.path(out,"regions.rds"))
by_region <- list()
for (k in c("rnorm","input","frag_all","frag_q30u","midpoint")) {
  block <- rbindlist(lapply(data[mouse_autosomes],function(d) cbind(d$key,as.data.table(d$region[[k]]))))
  stopifnot(identical(names(block)[-(1:2)],libs),!anyDuplicated(block,by=c("set","index")))
  by_region[[k]] <- lapply(names(regions),function(s) {
    rows <- block[set==s][order(index)]
    stopifnot(identical(rows$index,seq_len(nrow(regions[[s]]))))
    cbind(regions[[s]],rows[,..libs])
  })
  names(by_region[[k]]) <- names(regions)
}
saveRDS(by_region,file.path(out,"region_sums.rds"))
mapping <- as.data.table(data$chr19$chr19)
setnames(mapping,paste0("frag_",libs))
mapping[,track:=paste0("track_",libs)]
write_precise(mapping,file.path(out,"chr19_mapping.tsv"))
print(head(by_region$frag_q30u$me3late,3))
cat("Saved ordered region measurements and percentile composition in",out,"\n")
