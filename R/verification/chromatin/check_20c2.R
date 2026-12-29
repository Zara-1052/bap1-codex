# Rscript verification/chromatin/check_20c2.R from research/R
# No external requests. Check each old accession gate against the
# recorded byte counts, mate identities and local logs. No tolerance.
source("verification/chromatin/compare_tables.R")
out <- "20_fragments/tables/input_checks"
files <- fread(file.path(out,"files.tsv"))
runs <- fread(file.path(out,"runs.tsv"))
bams <- fread(file.path(out,"local_bams.tsv"))
history <- "verification/chromatin/history"
saved <- file.path(history,"check_inputs")
dir.create(saved,showWarnings=FALSE)
programs <- fread(file.path(history,"programs.tsv"))
source <- programs[source=="investigations/fragments/align.py"]
local <- programs[source=="investigations/fragments/local.py"]
hosts <- readLines(file.path(history,source$diff))
old <- grep("^-[ ]+assert url",hosts,value=TRUE)
prefix <- regmatches(old,gregexpr("https://[A-Za-z0-9.-]+/",old))[[1L]]
stopifnot(length(prefix)==2L,nrow(files)==200L,nrow(runs)==105L)
accepted <- Reduce("|",lapply(prefix,function(p)startsWith(files$url,p)))
stopifnot(all(files$initial==accepted))
decisions <- files[,.(initial=all(initial),revised=all(additional_host),
                      mirror=any(!additional_host & accepted),final=all(accepted)),by=run]
stopifnot(all(decisions$final),sum(decisions$mirror)==1L)
fwrite(decisions,file.path(saved,"host_checks.tsv"),sep="\t")

# 1. Find the three actual failures. A printed traceback may include
# a line of the edited program even if the process loaded an older hash.
failed <- c("me1_progress_part1.log","k4_progress_part1.log","me1_resume_part3.log")
errors <- rbindlist(lapply(failed,function(name) {
  lines <- readLines(file.path("../logs",name))
  version <- strsplit(lines[4]," ",fixed=TRUE)[[1]][1]
  stopifnot(version %in% c(source$old_sha256,source$current_sha256),
            any(grepl("AssertionError",lines)),startsWith(tail(lines,1L),"exit 1 "))
  last <- tail(grep(" processing SRR",lines),1L)
  job <- strsplit(lines[last]," ",fixed=TRUE)[[1L]]
  stopifnot(!any(grepl(" curl ",lines[last:length(lines)])))
  data.table(file=name,run=job[3],sample=job[4],line=last,version=version,
             old_hash=version==source$old_sha256,
             edited_traceback=any(grepl("assert url.*sra-pub-src-2",lines)))
}))
errors <- merge(errors,runs,by=c("run","sample"),all.x=TRUE)
stopifnot(nrow(errors)==3L,all(errors$realigned),all(!errors$initial),
          all(errors$old_hash==errors$additional_host),all(errors$accepted))
print(errors[,.(run,old_hash,edited_traceback,initial,additional_host,accepted)])
fwrite(errors,file.path(saved,"first_failures.tsv"),sep="\t")

# 2. The original public pair logs sometimes include the same verified
# file more than once after an interrupted run. Keep all occurrences.
paths <- list.files("../logs",pattern="^(ac_|ub_|k4_|me1_|fragments_).*[.]log$",full.names=TRUE)
receipts <- rbindlist(lapply(paths,function(path) {
  text <- readLines(path,warn=FALSE)
  hits <- grep(" verified [0-9]+ [0-9a-f]{32}$",text)
  if (!length(hits)) return(NULL)
  rbindlist(lapply(hits,function(i) {
    tokens <- strsplit(text[i]," +")[[1]]
    data.table(log=basename(path),line=i,filename=tokens[length(tokens)-3L],
               size=as.numeric(tokens[length(tokens)-1L]),md5=tail(tokens,1L))
  }))
}))
targets <- files[realigned==TRUE]
stopifnot(!anyDuplicated(targets$md5))
log <- merge(targets,receipts,by=c("md5","size"),all.x=TRUE)
frequency <- log[,.N,by=.(run,part,md5)]
stopifnot(nrow(frequency)==nrow(targets),!anyNA(log$filename))
log[,expected:=ifelse(part=="archive",paste0(run,".sra"),
                       paste0("in",sub("^R","",part),".fq.gz"))]
if (any(log$expected!=log$filename)) {
  print(log[expected!=filename,.(log,line,run,part,expected,filename)])
  stop("Check logged filenames")
}
fwrite(log[,.(run,part,md5,size,filename,log,line)],file.path(saved,"file_receipts.tsv"),sep="\t")
print(frequency[,.N,by=part])
cat(nrow(targets),"input files from",uniqueN(targets$run),"libraries and",nrow(log),"receipts\n")

# 3. The local route had a different denominator before H2A.Z was added.
# Compare the observed counts in each terminal line, including sex
# chromosomes and TLEN disagreement, and preserve both study branches.
local_logs <- c("original_ac.log","original_atac.log","variant_pilot.log","variant_original.log")
completed <- rbindlist(lapply(local_logs,function(name) {
  text <- readLines(file.path("../logs",name))
  if (startsWith(name,"original")) stopifnot(startsWith(text[4],local$old_sha256))
  hits <- grep(" completed ",text)
  rbindlist(lapply(hits,function(i) {
    sample <- strsplit(text[i]," +")[[1]][3]
    raw <- sub("^[^{]*","",text[i])
    counts <- as.data.table(jsonlite::fromJSON(gsub("'",'"',raw,fixed=TRUE)))
    cbind(sample=sample,counts)
  }))
}))
measured <- bams[original_group==TRUE | variant==TRUE,names(completed),with=FALSE]
compare_tables("bam_logs",measured,completed,"sample",directory=saved)
stopifnot(all(bams[variant==TRUE,records==2*all_pairs]),
          all(bams[original_group==TRUE,all_pairs>=.4*public_pairs & all_pairs<=public_pairs]))
cat("Both original rules and all",nrow(completed),"local sample counts agree\n")
