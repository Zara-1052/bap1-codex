# 28_prc2/section_28ac_sequencing.R
# Could the quality gate be explained simply by a missing library?
# Unit: one sequencing file, then one paired library.
# Inputs: 28aa identities, corresponding Bowtie2 logs, original
# FastQC ZIP archives and the lab's MultiQC report.
# Outputs: tables/fastqc.tsv, alignments.tsv and sequencing_ranges.tsv.
# Working directory: research/R
# Rscript 28_prc2/section_28ac_sequencing.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "28_prc2/tables"
labs <- Sys.getenv("LAB_RS","/data2/rs_256")
fastq <- Sys.getenv("BAP1_FASTQ_DIR","/data/fastq")
run <- fread(file.path(out,"libraries.tsv"),colClasses=list(character="preparation"))[preparation=="260522"]
run[,stem:=sub("_aligned_reads.bam_norm.bw$","",sub("^sorted_","",basename(file)))]
report <- xml2::read_html(file.path(fastq,"260522_report.html"))
rows <- xml2::xml_find_all(report,"//th[@data-original-sn]")
table <- data.table(label=xml2::xml_attr(rows,"data-original-sn"),
              duplicate=as.numeric(xml2::xml_attr(xml2::xml_find_first(rows,
                      "../td[contains(@class,'fastqc_percent_duplicates')]"),"val")))
panel <- table[grepl("^260522_index_([23][0-9]|4[0-4])_",label)]
stopifnot(!anyDuplicated(panel$label))

# 28ac.1  Separate raw sequencing depth and post-trim input depth ----
# FastQC reports each mate separately. Bowtie2's first count is the
# number of input pairs. Its final percentage is over individual mates,
# including discordant and single alignments.
get_field <- function(lines,name) {
  record <- lines[startsWith(lines,paste0(name,"\t"))]
  if(length(record)!=1L) stop("Missing or repeated FastQC row ",name)
  as.numeric(strsplit(record,"\t")[[1L]][2L])
}
read_fastqc <- function(path) {
  files <- unzip(path,list=TRUE)$Name
  target <- grep("/fastqc_data.txt$",files,value=TRUE)
  stopifnot(length(target)==1L)
  text <- unz(path,target)
  on.exit(close(text))
  lines <- readLines(text)
  data.table(raw_sequences=get_field(lines,"Total Sequences"),
          duplicate=100-get_field(lines,"#Total Deduplicated Percentage"))
}
libraries <- reports <- list()
for (i in seq_len(nrow(run))) {
  stem <- run$stem[i]
  lib <- run$library[i]
  for (mate in 1:2) {
    name <- paste0(stem,"_R",mate,"_001")
    path <- file.path(fastq,"kelly_fastQC_reports",paste0(name,"_fastqc.zip"))
    match <- panel[label==name]
    if (nrow(match)!=1L) stop("MultiQC sample missing ",name)
    reports[[name]] <- cbind(library=lib,mate,label=name,read_fastqc(path),reported=match$duplicate)
  }
  log <- readLines(file.path(labs,"workdir/logs",paste0(stem,".bowtie2")))
  value <- function(pattern) {
    chosen <- grep(pattern,trimws(log),value=TRUE)
    stopifnot(length(chosen)==1L)
    as.numeric(sub(" .*","",chosen))
  }
  total <- value(" reads; of these:")
  none <- value(" aligned concordantly 0 times$")
  once <- value(" aligned concordantly exactly 1 time$")
  multiple <- value(" aligned concordantly >1 times$")
  discordant <- value(" aligned discordantly 1 time$")
  single <- value(" aligned exactly 1 time$")+value(" aligned >1 times$")
  stopifnot(total==none+once+multiple)
  aligned <- 2*(once+multiple+discordant)+single
  ratio <- 100*aligned/(2*total)
  printed <- as.numeric(sub("%.*","",grep("overall alignment rate",log,value=TRUE)))
  if(round(ratio,2L)!=printed) stop("Check alignment denominator for ",lib)
  libraries[[lib]] <- data.table(library=lib,total,none,once,multiple,discordant,single,aligned,
                 concordant_fraction=(once+multiple)/total,percent_aligned=ratio,printed)
}
qc <- rbindlist(reports)
align <- rbindlist(libraries)
stopifnot(max(abs(qc$duplicate-qc$reported))<1e-10)
summary <- qc[,.(min_reads=min(raw_sequences),max_reads=max(raw_sequences)),by=library]
stopifnot(all(summary$min_reads==summary$max_reads))
align[summary,on="library",raw_pairs:=i.min_reads]
align[,pairs_lost:=raw_pairs-total]
stopifnot(all(align$pairs_lost>=0L))

# 28ac.2  Recover the ranges quoted before interpreting enrichment ----
# Depth and duplicate percentages characterize the preparation. A high
# read count alone cannot supply the missing domain enrichment.
measures <- list(raw_pairs=align$raw_pairs,bowtie_input_pairs=align$total,
         percent_aligned=align$percent_aligned,percent_fastqc_duplicates=qc$duplicate)
ranges <- rbindlist(lapply(names(measures),function(x)
     data.table(measure=x,n=length(measures[[x]]),min=min(measures[[x]]),max=max(measures[[x]]))))
print(ranges)
write_precise(qc,file.path(out,"fastqc.tsv"))
write_precise(align,file.path(out,"alignments.tsv"))
write_precise(ranges,file.path(out,"sequencing_ranges.tsv"))
cat("Saved paired sequencing support in",out,"\n")
