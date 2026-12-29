# 25_assays/section_25d_library_key.R
# Which assay, collection, pair and sequencing route does each library represent?
# Unit: one library under one counting rule. Pair and date differ when
# several pairs were collected together.
# Inputs: 20a BAM labels, 22d sample register and the 25b fragment counts.
# Outputs: tables/library_key.tsv, all_counts.rds, assay_counts.tsv,
# orientation.tsv.gz, filter_limits.tsv and half_pair_depth.tsv.
# Working directory: research/R
# Rscript 25_assays/section_25d_library_key.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "25_assays/tables"
bams <- fread("20_fragments/tables/local_bams.tsv")
libraries <- fread("22_ubiquitin/tables/library_key.tsv",na.strings="NA")
files <- file.path(out,"counts",paste0(libraries$library,".rds"))
measurements <- setNames(lapply(files,readRDS),libraries$library)

# 25d.1  Compare the numbered pairs with the date labels ----
# The three 260810 RING1B preparations define the current comparison.
# Preserve the 260430 pair as p4 for the historical four-pair averages.
samples <- copy(libraries)
samples[,assay:=paste(assay,stage,sep="_")]
samples[assay=="H2AK119ub_adult",assay:="H2AK119ub_adult_reference"]
samples[,assay_sample:=mark %in% c("ub","me3","ring1b")]
samples[,number:=as.integer(sub(".*([0-9])$","\\1",library))]
samples[,pair:=paste0(date,"_p",number)]
samples[,bam:=bams$bam[match(library,bams$sample)]]
samples[,lab_index:=NA_integer_]
samples[mark=="ring1b",lab_index:=as.integer(sub(".*_index_([0-9]+)_.*","\\1",bam))]
samples[mark=="ub" & stage=="P12",lab_index:=as.integer(sub("^index_([0-9]+)_.*","\\1",basename(bam)))]
samples[,public_name:=library]
samples[mark=="ring1b",c("age","public_name"):=list("adult",NA_character_)]
samples[,primary:=role=="primary"]
print(samples[assay_sample==TRUE,.(sample=library,assay,date,pair,genotype,lab_index,primary)])
pairs <- samples[assay_sample==TRUE,.(n=.N,n_genotypes=uniqueN(genotype)),by=.(pair,assay)]
stopifnot(all(pairs$n==2L & pairs$n_genotypes==2L),!anyDuplicated(samples$library))
fwrite(samples,file.path(out,"library_key.tsv"),sep="\t",na="NA")

# 25d.2  Form class and overlay counts before choosing the denominator ----
# The class totals include all four overlay states. Two overlay definitions
# are kept. "all" includes unreadable bins, "rd" removes those bins.
# Retain the older numerator to reproduce every intermediate before
# measuring the effect of using readable bins on both sides.
totals <- rbindlist(lapply(measurements,"[[","totals"),idcol="library")
for (base in c("","dup_")) {
  for (label in class_names) {
    columns <- paste0(base,label,"__",overlay_names)
    totals[,(paste0(base,label)):=rowSums(.SD),.SDcols=columns]
  }
  for (overlay in overlay_names[-1L]) {
    columns <- paste0(base,class_names,"__",overlay)
    totals[,(paste0(base,"ov_",overlay)):=rowSums(.SD),.SDcols=columns]
    totals[,(paste0(base,"rd_",overlay)):=rowSums(.SD),.SDcols=columns[1:7]]
  }
}
totals[,dup_readable:=n_mapq30-dup_unreadable]
stopifnot(all(totals$readable_total==totals$n_unique-totals$unreadable))
all_counts <- merge(samples,totals,by="library")
saveRDS(all_counts,file.path(out,"all_counts.rds"))
polarity <- rbindlist(lapply(measurements,"[[","polarity"),idcol="library")
fwrite(polarity,file.path(out,"orientation.tsv.gz"),sep="\t")
limits <- rbindlist(lapply(measurements,"[[","limits"))
write_precise(limits,file.path(out,"filter_limits.tsv"))

# 25d.3  Name the two routes and quantify the depth change ----
# For the 16 read-1 checks here n_all is still autosomal depth before
# selecting MAPQ. Section 25c additionally counts the sex chromosomes
# before the autosomal filter, which is the original read-1 denominator.
counts <- all_counts[assay_sample==TRUE &
                       (version=="full" | (version=="read1" & mark %in% c("ring1b","ub")))]
counts[,route:=ifelse(version=="read1","samtools","pairs")]
counts[,sample:=library]
counts[,c("n_all","n_q30"):=list(n_raw,n_mapq30)]
fields <- c("sample","assay","route","genotype","date","pair","lab_index","public_name","srr",
            "sex","age","n_all","n_q30","n_unique")
compact <- counts[,..fields]
for (base in c("","dup_")) {
  for (group in c(class_names,paste0("ov_",overlay_names[-1L])))
    compact[,(paste0(base,"n_",group)):=counts[[paste0(base,group)]]]
}
fwrite(compact,file.path(out,"assay_counts.tsv"),sep="\t",na="NA")
versions <- all_counts[assay_sample==TRUE & input=="lab_bam" & version %in% c("historical","full")]
depth <- dcast(versions,library+name~version,value.var=c("n_raw","n_mapq30","n_unique"))
check <- depth[,.(sample=library,parquet=paste0(name,".parquet"),full_n_all=n_raw_full,
     half_n_raw=n_raw_historical,ratio_raw=n_raw_historical/n_raw_full,
     ratio_q30=n_mapq30_historical/n_mapq30_full,ratio_unique=n_unique_historical/n_unique_full)]
print(check)
write_precise(check,file.path(out,"half_pair_depth.tsv"))
cat(sum(polarity$disagree),"mapped pairs where forward strand and positive TLEN differ\n")
cat("Saved all assay labels, complete counts and release contrasts in",out,"\n")
