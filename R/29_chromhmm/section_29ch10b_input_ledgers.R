# 29_chromhmm/section_29ch10b_input_ledgers.R
# Do the training inputs identify the same ages in every model?
# Unit    one mark and source BED or one historical sequencing receipt
# Inputs  29ch05 records, Hi-C model run logs and source BEDs, archived XML and lab alignment logs
# Outputs nine-mark input reconstruction, H3K9 consensus pairs and attribution evidence
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch10b_input_ledgers.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("shared/intervals.R")
lab <- "/data2/rs_256/hic/cool/mariner_hi-c"
reports <- "/data/rs_256/workdir/logs"
paper <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/literature/PMC12500107.xml")
draft <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"astra-sources/research/bap1-paper.md")
dest <- file.path(out,"models")
peaks <- fread(file.path(out,"peaks/source_rows.tsv.gz"))
standard <- c(paste0("chr",1:19),"chrX","chrY")
coordinates <- c("chrom","start","end")

# 29ch10b.1  Identify the age contrast behind each H3K9 training mark ----
# The intersection selects whole peaks from replicate 1 if a
# replicate 2 peak overlaps. The union merges touching or overlapping
# spans in both replicates. H3K9ac is late, H3K9me3 is early.
k9 <- list()
for (mark in c("H3K9ac","H3K9me3")) {
  ids <- if (mark=="H3K9ac") paste0("WT_P94_H3K9ac(Late",1:2,")") else
                              paste0("WT_P12_H3K9me3(Early",1:2,")")
  a <- peaks[peakset==ids[1L],..coordinates]
  b <- peaks[peakset==ids[2L],..coordinates]
  shared <- suppressWarnings(overlaps_bed(a,b))
  joint <- GenomicRanges::reduce(as_bed_ranges(rbind(a,b)))
  all <- data.table(chrom=as.character(GenomicRanges::seqnames(joint)),start=IRanges::start(joint)-1L,
                    end=IRanges::end(joint))
  setorder(all,chrom,start,end)
  k9[[paste0(mark,"_intersect")]] <- a[shared]
  k9[[paste0(mark,"_union")]] <- all
  cat(mark,nrow(a),nrow(b),"source peaks,",sum(shared),"supported and",nrow(all),"merged\n")
}
saveRDS(k9,file.path(dest,"h3k9_sources.rds"))

# 29ch10b.2  Trace the separate Hi-C project's actual training table ----
# Each logged source record reports raw and chromosome-filtered
# counts. Keep raw intervals before the filter, including chrY.
logs <- file.path(lab,"cluster/logs",paste0("chromhmm_9mark_4873172",3:4,".out"))
runs <- list()
input_beds <- list()
for (log in logs) {
  text <- readLines(log,warn=FALSE)
  method <- sub("^Method: +","",grep("^Method:",text,value=TRUE))
  stage <- grep("^ +[^ ]+ +peaks/[^ ]+[.]bed +[(] *[0-9]+ ->",text,value=TRUE)
  fields <- strsplit(trimws(gsub("[()]","",stage))," +")
  table <- rbindlist(lapply(fields,function(x) {
    data.table(mark=x[1L],relative=x[2L],raw_logged=as.integer(x[3L]),kept_logged=as.integer(x[5L]))
  }))
  stopifnot(nrow(table)==9L)
  for (j in seq_len(nrow(table))) {
    name <- table$mark[j]
    file <- file.path(lab,table$relative[j])
    source_bed <- if (grepl("^H3K9",name)) k9[[paste0(name,"_",method)]] else
                   fread(file,header=FALSE,select=1:3,col.names=coordinates)
    # The training script used a stable C-locale sort and unique
    # chromosome/start keys before writing each BED.
    eligible <- source_bed[chrom %in% standard]
    setorder(eligible,chrom,start)
    eligible <- unique(eligible,by=c("chrom","start"))
    table[j,c("n_raw","n_standard"):=list(nrow(source_bed),nrow(eligible))]
    input_beds[[paste(method,name)]] <- eligible
  }
  runs[[method]] <- table
}
inputs <- rbindlist(runs,idcol="method")
print(inputs)
saveRDS(input_beds,file.path(dest,"hic_training_beds.rds"))
write_precise(inputs,file.path(dest,"hic_inputs.tsv"))

# 29ch10b.3  Which earlier libraries can the run records identify? ----
# Alternating SUZ12 labels motivate, but cannot prove, a proposed
# assignment of index 12. Index 9 itself differs in read count
# from the similarly named reanalysis. Avoid joining by age alone.
paths <- list.files(reports,pattern="^(220405_index_[0-9]+_P1[03]|1[03](ctrl|Cdh1)H3K9ac_).*bowtie2$",full.names=TRUE)
pairs <- vapply(paths,function(p) as.numeric(sub(" .*","",readLines(p,n=1L))),0)
receipts <- data.table(file=basename(paths),modified=as.character(as.Date(file.mtime(paths),tz="UTC")),pairs=pairs)
receipts[startsWith(file,"220405"),index:=as.integer(sub("^220405_index_([0-9]+)_.*","\\1",file))]
receipts[,control:=grepl("ctrl",file)]
print(receipts)
write_precise(receipts,file.path(dest,"historical_inputs.tsv"))

# 29ch10b.4  Separate documentary claims from the model assignments ----
# The cited paper describes two age-specific 15-state models. These
# statements do not identify the actual segmentation behind the four
# exported BEDs. Store references to the text and short presence tests.
xml <- paste(readLines(paper,warn=FALSE),collapse="\n")
plain <- gsub("\\s+"," ",gsub("<[^>]+>"," ",xml,perl=TRUE),perl=TRUE)
terms <- c("Chromatin hidden Markov model For each","Next, we employed Hidden Markov Modeling",
      "(E) 15-state Chromatin Hidden Markov","Separate models were generated",
      "ChromHMM v.1.18","BinarizeBed","or just the late cerebellum",
      "two biological replicates at each timepoint")
found <- data.table(phrase=terms)
found[,position:=vapply(terms,function(x) as.integer(regexpr(x,plain,fixed=TRUE)),1L)]
print(found)
write_precise(found,file.path(dest,"model_terms.tsv"))
manuscript <- readLines(draft,warn=FALSE)
references <- data.table(panel=c("1I","1L","2C","4E","4F","4J","1H","4D","S6B","Methods"),
     line=c(247L,250L,276L,300L,301L,305L,246L,299L,421L,489L))
passages <- vapply(references$line,function(i) paste(manuscript[if(i==250L)c(i,254L) else i],collapse=" "),character(1L))
references[,uses_chromhmm:=grepl("ChromHMM",passages,fixed=TRUE)]
references[,uses_macs2:=grepl("MACS2",passages,fixed=TRUE)]
references[,ref39:=grepl("39",passages,fixed=TRUE)]
references[,ref40:=grepl("40",passages,fixed=TRUE)]
print(references)
write_precise(references,file.path(dest,"panel_references.tsv"))
write_precise(data.table(input=c(paper,draft,logs),md5=unname(tools::md5sum(c(paper,draft,logs)))),
              file.path(dest,"source_files.tsv"))
cat("Saved the model and document evidence in",dest,"\n")
