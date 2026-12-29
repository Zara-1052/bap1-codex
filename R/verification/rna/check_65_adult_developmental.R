# Rscript verification/rna/check_65_adult_developmental.R from research/R.
# Match both archived reference comparisons, preserving duplicate lines.
source("verification/rna/adult_histone_checks.R")
folder <- file.path(adult,"developmental")
source <- "/data/rs_256/workdir"
logs <- readLines(file.path(cm,"logs/scope_checks_2.log"))
second <- readLines(file.path(cm,"verify/logs/dev_peaks_fullline.log"))
files <- read_adult("files.tsv",folder)
d <- aggregate(cbind(entries=rep(1L,nrow(files)),beds=as.integer(stringent))~path,files,sum)
expected <- strsplit(grep("^SEACR_DIR",logs,value=TRUE),"\t")
e <- do.call(rbind,lapply(expected,function(x)
  data.frame(path=x[2],entries=sub(".*=","",x[3]),beds=sub(".*=","",x[4]))))
check(d,e,"SEACR folder entries",key="path")
short <- subset(files,path %in% file.path(source,c("seacr.aug12","seacr.aug12.dedup")))
check(data.frame(name=sort(short$file)),data.frame(name=sort(trimws(grep("^  ",second,value=TRUE)))),
      "files in the under-120 folders")
sheets <- read_adult("peak_files.tsv",folder)
observed <- do.call(rbind,lapply(split(sheets,sheets$sheet),function(d)
  data.frame(sheet=d$sheet[1],rows=nrow(d),prefix=sum(d$sorted),
    fields=paste0("[",paste(sort(unique(d$fields)),collapse=", "),"]"))))
logsheets <- strsplit(grep("^PEAKFILES",logs,value=TRUE),"\t")
e <- do.call(rbind,lapply(logsheets,function(x)
  data.frame(sheet=x[2],rows=sub(".*=","",x[3]),prefix=sub(".*=","",x[4]),fields=sub(".*=","",x[5]))))
check(observed,e,"names and fields of all five sheets",key="sheet")

# Compare coordinate and six-column byte strings after C-order sort,
# then verify every original row and piece again via bedtools subtract.
s <- read_adult("subtraction.tsv",folder)
bedtools <- "/data2/codex/work/environments/mariner_env/bin/bedtools"
black <- file.path(source,"blklist_subtract/250123blacklist.bed")
keys <- function(d,n) sort(do.call(paste,c(d[seq_len(n)],sep="\t")),method="radix")
for (i in seq_len(nrow(s))) {
  name <- s$name[i]
  r <- read.delim(file.path(folder,paste0(name,"_pieces.tsv.gz")),colClasses="character")
  old <- file.path(source,"blklist_subtract/subtracted_bedfiles",paste0(name,"_aligned_reads_treat.stringent.sort_subtracted.bed"))
  original <- read.delim(old,header=FALSE,colClasses="character")
  direct <- system2(bedtools,c("subtract","-a",s$path[i],"-b",black),stdout=TRUE)
  stopifnot(ncol(original)==6L,nrow(r)==s$retained[i])
  for (n in c(3,6)) check(data.frame(key=keys(r,n)),data.frame(key=keys(original,n)),
      paste(name,n,"columns from lab"))
  check(data.frame(key=keys(r,6)),data.frame(key=sort(direct,method="radix")),paste(name,"bedtools"))
  expected <- grep(paste0("^SEACR_MATCH\t",name),logs,value=TRUE)
  full <- grep(paste0("^FULLLINE\t",name),second,value=TRUE)
  stopifnot(grepl(paste0("all_frag_minus_blacklist=",nrow(r)),expected),grepl("identical_first3cols=True",expected),
     grepl(paste0("rebuilt=",nrow(r)),full),grepl("identical_all_columns=yes",full))
}
evidence("developmental")
