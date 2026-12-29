# Rscript verification/rna/check_65_early_counts.R in mariner_env after 65a–a7
source("verification/rna/histone_checks.R")
source("64_atac/peak_intervals.R")
dir <- early65
samples <- read65("samples.tsv",dir)
ids <- samples$SampleID
checks <- list()
x <- readRDS(file.path(dir,"initial.rds"))
s <- readRDS(file.path(dir,"direct/support.rds"))
key <- read65("merged.tsv.gz",file.path(dir,"direct"))
components <- data.frame(chr=x$chrmap[x$merged[,1]],start=x$merged[,2],end=x$merged[,3])
checks$merged <- compare_sheet(key[bed_fields],components,"all merged coordinates",atol=0,rtol=0)
checks$support <- compare_sheet(setNames(as.data.frame(s$support),ids),
    setNames(as.data.frame(x$allcalled!=0),ids),"library support in each merged region",atol=0,rtol=0)
stopifnot(all(s$called==x$called))
for (name in c("centers.tsv.gz","merged.tsv.gz","full_filter.tsv.gz","summit_windows.tsv.gz")) {
  checks[[name]] <- compare_sheet(read65(name,file.path(dir,"direct")),read65(name,dir),name,atol=0,rtol=0)
}
for (id in ids) {
  direct <- readRDS(file.path(dir,"extended",paste0(id,".rds")))
  native <- readRDS(file.path(dir,"unfiltered",paste0(id,".rds")))
  stopifnot(identical(bed_key(native$intervals),bed_key(direct$regions)))
  checks[[id]] <- compare_sheet(direct$measurement,as.data.frame(native$reads[names(direct$measurement)]),
                  paste(id,"read counts, summit and height"),atol=0,rtol=0)
  windows <- readRDS(file.path(dir,"paired",paste0(id,".rds")))
  expected <- readRDS(file.path(dir,"window_pairs",paste0(id,".rds")))
  checks[[paste0(id,"_pairs")]] <- compare_sheet(data.frame(count=windows$summit_pairs),
      data.frame(count=as.numeric(expected$reads$counts)),paste(id,"paired summit counts"),atol=0,rtol=0)
  physical <- direct$qc
  checks[[paste0(id,"_sizes")]] <- compare_sheet(
     data.frame(reads=physical["q15"],pairs=windows$paired,first=physical["q15_read1"]),
     data.frame(reads=native$reads$libsize,pairs=expected$reads$libsize,first=expected$reads$libsize),
                 paste(id,"raw library depths"),atol=0,rtol=0)
}
ctrl <- read65("ctrl1.tsv",file.path(dir,"extended"))
lines <- readLines(file.path(dpa65,"verify/logs/v_bam_ctrl1.log"))
flagstat <- as.numeric(sub(" .*","",grep("^[0-9]+ [+]",lines,value=TRUE)))
record <- with(ctrl,c(records,records,secondary,supplementary,duplicate,duplicate,records-unmapped,
        records-unmapped,paired,r1,r2,proper,paired-unmapped,0,different_chr,different_chr))
checks$flags <- compare_sheet(data.frame(count=record),data.frame(count=flagstat),"first BAM flags",atol=0,rtol=0)
checks$mapq <- compare_sheet(data.frame(count=unlist(ctrl[c("q15","q15_read1","q15_nonM")],use.names=FALSE)),
    data.frame(count=as.numeric(sub(".*: ","",grep("MAPQ",lines,value=TRUE)))),"first BAM Q15",atol=0,rtol=0)
for (stage in c("full","summit")) {
  counted <- readRDS(file.path(dir,paste0(stage,".rds")))
  fitted <- readRDS(file.path(dir,stage,"fit.rds"))
  d <- read65("decisions.tsv.gz",file.path(dir,"direct",stage))
  before <- setNames(counted$peaks[[1]][,1:3],bed_fields)
  after <- setNames(fitted$object$peaks[[1]][,1:3],bed_fields)
  checks[[paste(stage,"retained")]] <- compare_sheet(d[d$pass,bed_fields],before,
              paste(stage,"maximum RPKM filter"),atol=0,rtol=0)
  checks[[paste(stage,"filtered")]] <- compare_sheet(d[d$pass & !d$blacklist,bed_fields],after,
              paste(stage,"mm10 package blacklist"),atol=0,rtol=0)
  checks[[paste(stage,"reported")]] <- compare_sheet(d[d$fit,bed_fields],
           setNames(fitted$report[,1:3],bed_fields),paste(stage,"to DESeq2"),key=bed_fields,atol=0,rtol=0)
  M <- do.call(cbind,lapply(counted$peaks,function(x) x$Reads))
  colnames(M) <- ids
  actual <- if (stage=="full") s$counts else do.call(cbind,lapply(ids,function(id)
     readRDS(file.path(dir,"paired",paste0(id,".rds")))$summit_pairs))
  colnames(actual) <- ids
  checks[[paste(stage,"filtered counts")]] <- compare_sheet(as.data.frame(actual[d$pass,]),as.data.frame(M),
             paste(stage,"all post-RPKM counts"),atol=0,rtol=0)
}
write_checks(do.call(rbind,checks),"verification/rna/65_early_counts.tsv")
