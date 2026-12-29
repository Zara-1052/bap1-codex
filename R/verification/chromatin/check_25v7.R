# Rscript verification/chromatin/check_25v7.R from research/R
# Compare the original snapshots by accession and data product. Read
# existing logs and source as text only. No transfer or archived launch.
source("verification/chromatin/compare_tables.R")
root <- "../investigations/ub_composition"
assays <- file.path(root,"other_assays")
editions <- "verification/chromatin/history"
saved <- file.path(editions,"check_assays")
out <- "25_assays/tables/revisions/first_reports"
reads <- fread(file.path(out,"me3_inputs.tsv"))
files <- fread(file.path(out,"me3_files.tsv"))

# 1. Recover the original input checks, the additional two-thread call
# for Mut4 and the main process's recognition of that completed sample.
logs <- file.path(assays,"logs",c("align_me3.log","align_me3_mut4.log"))
input <- summary <- list()
for (log in logs) {
  lines <- readLines(log)
  trim <- grep("^2026-.*bin/fastp -i ",lines)
  for (index in trim) {
    ids <- regmatches(lines[index],gregexpr("SRR[0-9]+",lines[index]))[[1L]]
    id <- unique(ids)
    stopifnot(length(id)==1L)
    confirmed <- tail(grep("in[12][.]fq[.]gz verified ",lines[seq_len(index)]),2L)
    values <- do.call(rbind,strsplit(lines[confirmed]," +"))
    input[[id]] <- data.table(accession=id,read=as.numeric(substr(values[,2],3L,3L)),
                              bytes=as.numeric(values[,4]),md5=values[,5],log=basename(log),line=confirmed)
    aligned <- grep("bin/bowtie2 -p ",lines)
    position <- aligned[aligned>index][1L]
    stopifnot(grepl(id,lines[position]),grepl("--dovetail --phred33 --seed 1",lines[position],fixed=TRUE))
    threads <- as.integer(sub(" .*","",sub(".*bin/bowtie2 -p ","",lines[position])))
    complete <- grep(paste(" complete",id),lines)
    stopifnot(length(complete)==1L,complete>position)
    reported <- jsonlite::fromJSON(gsub("'",'"',sub("^[^{]*","",lines[complete]),fixed=TRUE))
    summary[[id]] <- cbind(data.table(accession=id,threads=threads,log=basename(log),line=complete),
                           as.data.table(reported))
  }
}
expected <- rbindlist(input)
compare_tables("reads",reads[,.(accession,read,bytes,md5)],expected[,.(accession,read,bytes,md5)],
               c("accession","read"),directory=saved)
fwrite(expected,file.path(saved,"me3_input_receipts.tsv"),sep="\t")
finished <- rbindlist(summary)
fwrite(finished,file.path(saved,"me3_completed.tsv"),sep="\t")
stopifnot(nrow(finished)==8L,all(finished[accession=="SRR37101543",threads==2L]),
          all(finished[accession!="SRR37101543",threads==6L]),
          any(grepl("verified previous output SRR37101543",readLines(logs[1]),fixed=TRUE)))
compare_tables("measured_depths",files[,.(accession,all_pairs,proper,autosomes,mapq30,other)],
               finished[,.(accession,all_pairs,proper,autosomes,mapq30,other=proper-autosomes)],
               "accession",directory=saved)
records <- rbindlist(lapply(files$accession,function(id) {
  rec <- jsonlite::fromJSON(file.path(assays,"results/align_records",paste0(id,"_complete.json")))
  as.data.table(rec[setdiff(names(rec),"bowtie2_log")])
}))
cols <- setdiff(names(finished),c("threads","log","line"))
compare_tables("finish_receipts",finished[,..cols],records[,..cols],"accession",directory=saved)
cols <- intersect(names(files),names(records))
compare_tables("stored_products",files[,..cols],records[,..cols],"accession",directory=saved)
stopifnot(all(files$done),all(files$marker),!any(files$transient),!any(files$bam),
          all(files$same),all(files$polycomb_hash==files$sha256),all(files$opus_hash==files$sha256))
print(files[,.N,by=.(first,revised,copies)])
cat("Sex-specific and TLEN rows agree between historical records only. Unsorted BAMs missing.\n")

# 2. Verify the two added calculations in the summary list without
# invoking the old shell scripts. Count each entry once, not once per
# input file. All six original summary calculations were retained.
Sys.setenv(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_TERMINAL_PROMPT="0")
git_text <- function(object) system2("git",c("--no-pager","--no-optional-locks","-C","..","cat-file","blob",object),
                                    stdout=TRUE)
index <- fread(file.path(editions,"programs.tsv"))
driver <- index[endsWith(source,"/other_assays/code/run_all.sh"),object]
commands <- function(lines) {
  selected <- grep("^[$]PY code/",lines,value=TRUE)
  sub(" .*","",sub("^[$]PY code/","",selected))
}
earlier <- commands(git_text(driver))
later <- commands(readLines(file.path(assays,"code/run_all.sh")))
added <- c("class_overlay.py","class_overlay_snr.py")
stopifnot(identical(setdiff(later,earlier),added),identical(earlier,later[!later %in% added]))
steps <- data.table(source=paste0("investigations/ub_composition/other_assays/code/",later),
                   earlier=match(later,earlier),later=seq_along(later))
map <- fread("verification/chromatin/coverage.tsv")
links <- merge(steps,map[,.(source,section,evidence,status)],by="source",all.x=TRUE)
stopifnot(!anyNA(links$section),all(file.exists(links$section)),all(file.exists(links$evidence)))
fwrite(links,file.path(saved,"summary_programs.tsv"),sep="\t",na="NA")
for (name in c("25b_overlay","25g_joint","25g_cell_snr")) {
  checks <- fread(file.path("verification/chromatin/fields",paste0(name,".tsv")))
  stopifnot(all(checks$beyond==0),all(checks$crossings==0))
}
cat(length(earlier),"initial and",length(later),"current summary commands traced to R\n")
