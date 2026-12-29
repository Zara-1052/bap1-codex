source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

reference <- file.path("verification/chromatin/54b_reference",Sys.getenv("BAP1_BIOCHECK","second"))
replayed <- function(name,...) read_tsv(reference,name,...)
historical_log <- function(name) readLines(file.path(study,name))

log <- historical_log("hairpin_sensitivity.log")
flank <- fresh("flank_bases.tsv")
expected <- rbindlist(lapply(seq(2L,8L,3L),function(i) {
  ids <- strsplit(log[i]," ")[[1]]
  strand <- strsplit(log[i+1L]," ")[[1]]
  words <- strsplit(log[i+2L]," ")[[1]]
  data.table(file=strand[1],reads=as.integer(strand[3]),unique_22mers=as.integer(strand[6]),
    A=as.integer(gsub("[,}]","",strand[12])),C=as.integer(gsub("[,}]","",strand[14])),
    G=as.integer(gsub("[,}]","",strand[16])),T=as.integer(gsub("[,}]","",strand[18])),
    nominal_left=as.integer(ids[5]),nominal_right=as.integer(ids[9]),
    missing=as.integer(words[6]),unmatched=as.integer(words[4]))
}))
compare_tables("54b09b_flanks",flank[,names(expected),with=FALSE],expected,"file")
agree <- function(i) {
  x <- read.table(text=log[i+3:5],header=FALSE)
  names(x) <- c("first","dukatz_control","dukatz_r1","dukatz_r2")
  melt(as.data.table(x),id.vars="first",variable.name="second",variable.factor=FALSE)
}
trial <- fresh("trial_agreement.tsv")
for (k in c("level","difference")) {
  i <- grep(if (k=="level") "^6-mer probabilities" else "^6-mer gap",log)
  visible <- agree(i)
  compare_tables(paste0("54b09b_trial_",k),trial[,.(first,second,value=round(get(k),6))],
                 visible,c("first","second"))
}
d <- fresh("octamer_support.tsv.gz")
measured <- prior("balanced/profiles.tsv")[bases==8]
fields <- c("file","word","n","left","right","rc","n_rc","right_rc","probability")
compare_tables("54b09b_observed",d[!is.na(n),..fields],measured[,..fields],
   c("file","word"),"probability",5.1e-12)
stopifnot(nrow(d)==3L*4096L,all(is.na(d$probability)==(is.na(d$n)|is.na(d$n_rc))),
          all(d$n>0,na.rm=TRUE))
for (i in seq_len(nrow(flank))) {
  trial <- d[file==flank$file[i]]
  stopifnot(sum(is.na(trial$n))==flank$missing[i],
            sum(trial$status=="partner absent")==flank$unmatched[i])
}
published <- fresh("published_counts.tsv")
stopifnot(!any(published$left_matches|published$right_matches))
before <- prior("balanced/flank_qc.tsv")
compare_tables("54b09b_published",published[,names(before),with=FALSE],before,c("file","flank"))
models <- fresh("assay_models.tsv")
old_models <- prior("balanced/fits.tsv")
compare_tables("54b09b_models",models[,names(old_models),with=FALSE],old_models,c("file","scope"),
        setdiff(names(old_models),c("file","scope","rows","n_design_rows")),1e-9)
unique22 <- models[scope=="no_repeated_22mer"]
stopifnot(all(unique22$removed==flank$repeated[match(unique22$file,flank$file)]))
# Check seven displayed reaction groups and the three model rows in the text.
text <- historical_log("enzymes.md")
shown <- grep("^\\| (WT [12]|Control), ",text,value=TRUE)
z <- fresh("linked_pairs.tsv")
files <- c("WT 1"="dukatz_r1","WT 2"="dukatz_r2","Control"="dukatz_control","No enzyme"="dukatz_control")
groups <- c(strong="strong_A",same="aligned",opposite="opposed")
stopifnot(length(shown)==7L)
for (row in shown) {
  fields <- trimws(strsplit(row,"|",fixed=TRUE)[[1]])
  split <- strsplit(fields[2],", ",fixed=TRUE)[[1]]
  found <- z[file==files[[split[1]]] & group==groups[[split[2]]] & n_match==10L]
  stopifnot(nrow(found)==1L,all(as.numeric(gsub(",","",fields[3:7]))==
                   unlist(found[,.(n,first_only,other_only,both,neither)])),
            fields[8]==sprintf("%+.2f",found$gap))
}
for (row in grep("^\\| (WT [12]|No enzyme) \\|",text,value=TRUE)) {
  fields <- trimws(strsplit(row,"|",fixed=TRUE)[[1]])
  y <- models[file==files[[fields[2]]] & scope=="all"]
  values <- unlist(y[,.(A,B,TM,D1)])
  formatted <- sprintf(ifelse(abs(values)<.01,"%+.3f","%+.2f"),values)
  stopifnot(y$rows==as.integer(gsub(",","",fields[3])),all(chartr("−","-",fields[4:7])==formatted))
}
print(flank)
print(table(d$file,d$status))
print(unique22[,.(file,removed,gap_change_pp)])
cat("All displayed linked counts and paired coefficients agree.\n")
