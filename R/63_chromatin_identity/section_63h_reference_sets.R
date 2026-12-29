# 63_chromatin_identity/section_63h_reference_sets.R
# Which measurements can share a Bap1 control reference?
# Unit    One library with one primary count source and any supporting metadata.
# Inputs  63a–g counts and 20a public metadata including collection dates.
# Outputs 63_chromatin_identity/tables/{observations,unlinked_metadata,sex_splits}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63h_reference_sets.R

source("shared/precision.R")
source("63_chromatin_identity/track_calibration.R")
out <- "63_chromatin_identity/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
bam <- read.delim(file.path(out,"bam_counts.tsv"))
pub <- read.delim(file.path(out,"parquet_counts.tsv"))
bw <- read.delim(file.path(out,"bigwig_calibrated.tsv"))
fq <- read.delim(file.path(out,"fastq_counts.tsv"))
meta <- read.delim("20_fragments/tables/public_metadata.tsv",colClasses="character")
data.table::setDTthreads(1L)

# 1. A duplicate at Bap1 can mimic more supporting observations.
# Use position-collapsed fragments for retention and keep raw counts
# for the two Cre markers, whose ratios were calibrated on raw data.
measurement <- function(x,keys,source,flow,sex_ratio,metric) {
  stopifnot(identical(x$library,keys$library))
  y <- data.frame(keys[c("library","mark","stage","label","batch","rep")],
                  count_source=source,path=keys$path,flowcell_lane=flow,sex_metric=sex_ratio,
                  sex_metric_name=metric,date=NA_character_,sex_meta=NA_character_)
  for (name in core_regions) {
    y[[name]] <- x[[paste0("col_",name)]]
    y[[paste0("raw_",name)]] <- x[[paste0("frag_",name)]]
  }
  for (name in marker_regions) {
    field <- paste0("frag_",name)
    y[[name]] <- if (field %in% names(x)) x[[field]] else NA_real_
  }
  y$dup_frac <- 1-rowSums(y[core_regions])/pmax(1,rowSums(y[paste0("raw_",core_regions)]))
  y$cre_pairs <- y$total_pairs <- NA_integer_
  y
}
bam_key <- subset(libraries,source=="bam")
aligned <- measurement(bam,bam_key,"bam_fragments_collapsed",bam$flowcell_lane_first,
                       ifelse(bam$chrX_frac>0,bam$chrY_frac/bam$chrX_frac,NA_real_),"chrY/chrX reads")
print(subset(aligned,library=="ATAC_mut1",c(library,core,raw_core,Ldist,prom,R,dup_frac)))

# 2. Public adult fragments have run metadata but no chromosome-wide
# sex estimates here. Unknown tissue stays separate from adults and P12.
pub_key <- data.frame(library=pub$library,mark=sub("(Late|Ctrl|Mut).*","",pub$library),
                      stage="adult",label=ifelse(grepl("Mut",pub$library),"mut","ctrl"),
                      batch=pub$date,rep=sub(".*([0-9])$","\\1",pub$library),path=pub$path)
public <- measurement(pub,pub_key,"parquet_fragments_collapsed",NA_character_,NA_real_,NA_character_)
public$date <- pub$date
public$sex_meta <- pub$sex_meta

fq_key <- subset(libraries,source=="fastq")
fq_key <- fq_key[match(fq$library,fq_key$library),]
# The local alignment table entered the historical analysis at five
# significant digits. Preserve the unrounded rate alongside it in 63g.
unknown <- measurement(fq,fq_key,"fastq_realigned_fragments_collapsed",fq$flowcell_lane,
                       as.numeric(sprintf("%.5g",fq$chrY_per_flank)),"chrY:0.7-1.4Mb / Bap1 flankA fragments")
unknown$cre_pairs <- fq$cre_pairs
unknown$total_pairs <- fq$total_pairs

# 3. Effective fragments from normalized tracks keep a separate
# reference pool. Their physical duplicates cannot be counted here.
bw$flowcell_lane <- bw$date <- bw$sex_meta <- NA_character_
bw$sex_metric_name <- "chrY/chr19 bigwig units"
bw$dup_frac <- NA_real_
bw$cre_pairs <- bw$total_pairs <- NA_integer_
observations <- rbind(aligned,public,bw[names(aligned)],unknown)
observations$stage[observations$stage %in% c("P12_early","early")] <- "P12"
observations$stage[observations$stage=="late"] <- "adult"
stopifnot(!anyDuplicated(observations$library),!anyDuplicated(meta$public_name))
pub_id <- sub("^ATAC_(ctrl|mut)","ATAC\\1",observations$library)
matches <- match(pub_id,meta$public_name)
unlinked <- observations[is.na(matches),c("library","stage","batch")]
write_precise(unlinked,file.path(out,"unlinked_metadata.tsv"))
update <- !is.na(matches) & is.na(observations$date)
observations$date[update] <- meta$collection_date[matches[update]]
observations$sex_meta[update] <- meta$sex[matches[update]]
observations$batch[update] <- observations$date[update]
cat(sum(update),"new date and sex annotations,",nrow(unlinked),"without public records\n")
family <- ifelse(startsWith(observations$count_source,"bigwig"),"bigwig","counts")
observations$group <- paste(observations$mark,observations$stage,family,sep="|")
# Pool PCI and NEB for the two single-pair CTCF preparations.
observations$group[startsWith(observations$mark,"CTCF")] <- "CTCF|adult|bigwig"
observations$flank_A <- observations$Ldist+observations$prom+observations$R
observations$flank_B <- observations$Ldist+observations$R
print(with(observations,table(group,label)))

# 4. Sex proxies have different scales. Split within each source group
# only if the largest adjacent gap exceeds a factor of two.
observations$sex_call_data <- NA_character_
splits <- list()
for (group in unique(observations$group)) {
  loc <- which(observations$group==group & !is.na(observations$sex_metric))
  if (length(loc)<3L) next
  logs <- log(pmax(observations$sex_metric[loc],1e-6))
  ordered <- sort(logs)
  gaps <- diff(ordered)
  cut <- ordered[which.max(gaps)]
  informative <- max(gaps)>log(2)
  splits[[group]] <- data.frame(group=group,n=length(loc),gap=max(gaps),cut=cut,informative=informative)
  if (informative) observations$sex_call_data[loc] <- ifelse(logs>cut,"M","F")
}
write_precise(do.call(rbind,splits),file.path(out,"sex_splits.tsv"))
write_precise(observations,file.path(out,"observations.tsv"))
cat(nrow(observations),"libraries saved to",out,"\n")
