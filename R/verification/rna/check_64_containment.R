# From research/R in mariner_env   Rscript verification/rna/check_64_containment.R
source("verification/rna/atac_checks.R")
source("64_atac/peak_intervals.R")
root <- "64_atac/consensus"
bt <- "/data2/codex/work/environments/mariner_env/bin/bedtools"
trials <- readRDS(file.path(root,"trials.rds"))
old <- read64("consensus_rules.tsv",audit64)
extent <- read64("extent.tsv.gz",root)
reported <- read64("containment_rows.tsv.gz",root)
new <- read64("complete_membership.tsv.gz",root)
sets <- list(extent=trials$candidates$extent,any=extent,
    concatenated=rbind(trials$by_condition$ctrl,trials$by_condition$mut),
    shared=trials$candidates$all_twelve,merged=trials$candidates$by_group_six,eleven=trials$candidates$eleven)
temporary <- tempdir()
as_bed <- function(d,path) {
  sorted <- d[order(d$chr,d$start,d$end,method="radix"),]
  data.table::fwrite(sorted[bed_fields],path,sep="\t",col.names=FALSE,nThread=1L)
}
# Run bedtools with a checked exit and a separate stderr stream.
# The original shell piped into wc -l, masking the failed command.
matches <- function(a,b,policy,type,name) {
  file <- file.path(temporary,"matches.bed")
  errors <- file.path(temporary,"status.log")
  status <- system2(bt,c("intersect","-f","1.0","-u","-a",a,"-b",b),stdout=file,stderr=errors)
  diagnostic <- readLines(errors)
  if (status!=0L) {
    cat(type,policy,name,"exit",status,paste(diagnostic,collapse=" "),"\n")
    stopifnot(type=="summit",policy=="historical",any(grepl("Invalid record",diagnostic)))
  } else stopifnot(policy!="historical" || type!="summit")
  present <- read_bed(file)
  list(result=present,code=status)
}
logs <- changed <- list()
for (name in names(sets)) {
  target <- file.path(temporary,paste0(name,".bed"))
  as_bed(sets[[name]],target)
  for (type in c("full","summit")) {
    query <- file.path(temporary,"query.bed")
    rows <- reported[reported$type==type,]
    as_bed(rows,query)
    original <- matches(query,target,"historical",type,name)
    for (policy in c("clip","omit","coordinates")) {
      d <- new[new$type==type & new$policy==policy,]
      trial <- data.frame(chr=d$chr,start=d$bed_start,end=d$bed_end)
      as_bed(trial,query)
      checked <- matches(query,target,policy,type,name)
      flag <- bed_key(trial) %in% bed_key(checked$result)
      if (!identical(flag,d[[name]])) {
        print(head(d[flag!=d[[name]],]))
        stop("Containment discrepancy in ",type," ",name," ",policy)
      }
      previous <- bed_key(d) %in% bed_key(original$result)
      key <- paste(name,type,policy)
      logs[[key]] <- data.frame(type,definition=name,policy,original_exit=original$code,
          original=nrow(original$result),tested=nrow(d),fresh=sum(flag),gain=sum(!previous & flag),
          lost=sum(previous & !flag))
      if (any(flag!=previous)) {
        m <- flag!=previous
        changed[[key]] <- data.frame(type,definition=name,policy,d[m,c("chr","start","end")],
                                    original=previous[m],current=flag[m])
      }
    }
  }
}
counts <- do.call(rbind,logs)
print(counts)
# The reported order is full, summit and within each the four
# definitions in sets[1:4]. Identify each original integer separately.
published <- old[9:16,]
match <- counts[counts$policy=="clip" & counts$definition %in% names(sets)[1:4],]
match <- match[order(match$type,base::match(match$definition,names(sets))),]
stopifnot(identical(as.integer(match$original),as.integer(published$n_rule)))
write_precise(counts,"verification/rna/64_containment.tsv")
write_precise(do.call(rbind,changed),"verification/rna/64_containment_records.tsv.gz")
cat("Every corrected row checked. The initial failed-run counts agree with the eight historical measurements.\n")
