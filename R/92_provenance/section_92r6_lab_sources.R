# 92_provenance/section_92r6_lab_sources.R
# Could the short-read spike be a consequence of the fixed laboratory trimming rule?
# Unit  one input sequence length, rule and observed read-1 length fraction
# Inputs  laboratory scripts, recorded target length, complete and sampled 92r1 histograms
# Outputs  92_provenance/tables/read_scope/{lab_scripts,pipeline_lines,
#          trimming_lines,trim_rule,trim_counts}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92r6_lab_sources.R
# Read-only source inspection. The scripts are never sourced or submitted.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
lab <- "/data2/rs_256/workdir"
dpa <- file.path(lab,"DPA")
out <- "92_provenance/tables/read_scope"
files <- c(length=file.path(lab,"length"),integrated.sh=file.path(lab,"integrated.sh"),
      step2=file.path(lab,"aligned.aug10/integrated.step2.sh"),
      step2_seacronly_ap=file.path(lab,"aligned.aug10/ap_integrated.step2.seacronly.sh"),
      filter_below.awk="/home/ubuntu/cutruntools/filter_below.awk",
      diffbind.R=file.path(dpa,"diffbind.R"),diffbind_summits_false.R=file.path(dpa,"diffbind_summits_false.R"),
      diffbind_peaklist_summits_false.R=file.path(dpa,"diffbind_peaklist_summits_false.R"),
      blacklist_subtract="/data/rs_256/workdir/blklist_subtract/subtract_blacklist.sh")
program <- "/home/ubuntu/cutruntools/kseq_test.c"
hash <- function(path) digest::digest(file=path,algo="sha256")

# 92r6.1  Which options are present in the source versions? ----------------
# Locate only the lines selected by the old check. A setting in source
# text does not prove that a particular sample was run with that setting.
scripts <- data.table(label=names(files),path=files,sha256=vapply(files,hash,character(1)))
pattern <- paste(c("bowtie2 ","samtools view -bh -f","SIZE=","bam_file=",
          "SEACR_1.1.sh .*stringent","dba\\.count","dba\\.normalize","minMembers",
          "bedtools subtract","^[0-9]+$"),collapse="|")
line_records <- rbindlist(lapply(names(files),function(label) {
    lines <- readLines(files[[label]],warn=FALSE)
    ix <- which(grepl(pattern,lines) & !startsWith(trimws(lines),"#"))
    data.table(label,line=ix,setting=substr(trimws(lines[ix]),1,220))
}))
code <- readLines(program,warn=FALSE)
index <- grep("rd_len|default_cut_index =|strlen\\(seq->seq.s\\)==",code)
trimming <- data.table(path=program,sha256=hash(program),line=index,setting=trimws(code[index]))
print(trimming[,.(line,setting)])
write_precise(scripts,file.path(out,"lab_scripts.tsv"))
write_precise(line_records,file.path(out,"pipeline_lines.tsv"))
write_precise(trimming,file.path(out,"trimming_lines.tsv"))

# 92r6.2  Convert the C conditional into a table of predicted read lengths
# kseq_test shortens only records exactly as long as the length argument.
# It leaves longer and shorter inputs intact. The six- to one-base adapter
# matching loop is commented out in this version.
configured <- scan(files[["length"]],what=integer(),quiet=TRUE)
stopifnot(length(configured)==1L)
cut_length <- function(input,setting) {
    removed <- if (setting %in% 149:151) 100L else if (setting %in% 74:76) 35L else 6L
    ifelse(input==setting,input-removed,input)
}
rule <- data.table(input=1:151)
rule[,`:=`(setting=configured,output=cut_length(input,configured))]
print(rule[output!=input])
write_precise(rule,file.path(out,"trim_rule.tsv"))

# 92r6.3  The alignment length alone does not identify preprocessing -------
# A background of short reads could also come from earlier trimming.
# Keep the two neighboring lengths for comparison within the same sample.
target <- rule[input==configured,output]
hist <- fread(file.path(out,"lengths.tsv"))[sample=="random"]
counts <- hist[,.(n=sum(n),previous=sum(n[qwidth==target-1L]),at_length=sum(n[qwidth==target]),
              following=sum(n[qwidth==target+1L]),unchanged=sum(n[qwidth==configured])),by=file]
counts[,fraction:=at_length/n]
print(counts)
write_precise(counts,file.path(out,"trim_counts.tsv"))
cat("Saved observed and predicted lengths in",out,"\n")
