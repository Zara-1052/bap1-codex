# From research/R   Rscript verification/rna/check_65ga05_07_logs.R
# Recover values surviving only as lines in the original logs.
source("verification/rna/gst_checks.R")
checks <- list()
loglines <- function(stem,verify=TRUE) {
  subdir <- if(verify) "verify/logs" else "logs"
  readLines(file.path(old_runs,subdir,paste0(stem,".log")))
}
numbers <- function(x) as.numeric(unlist(regmatches(x,gregexpr("[-+]?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?",x))))
printed <- function(x,places) as.numeric(sprintf(paste0("%.",places,"f"),x))
lib <- gst_libraries()
i <- grep("^[0-9]",loglines("v_libsize"),value=TRUE)
fields <- read.table(text=i,sep="\t",header=FALSE,col.names=c("bam","mapped","unmapped"))
observed <- data.frame(bam=sub("_GST.*","",basename(lib$bam)),mapped=lib$bam_mapped,unmapped=lib$bam_unmapped)
j <- match(fields$bam,observed$bam)
stopifnot(!anyNA(j),!anyDuplicated(j),nrow(observed)==nrow(fields))
checks$depth <- part4("independent idxstats",as.matrix(observed[j,2:3]),as.matrix(fields[2:3]))
rules <- read_gst("read_rule_summary.tsv")
for (line in grep("^\\[",loglines("v_bam_counts"),value=TRUE)) {
  label <- sub("^\\[([^]]+)\\].*","\\1",line)
  bam <- sub("^.* vs ([^:]+):.*","\\1",line)
  rows <- rules[rules$label==label & rules$bam==bam,]
  stopifnot(nrow(rows)==3)
  for (rule in rows$rule) {
    d <- rows[rows$rule==rule,]
    text <- strsplit(sub(paste0("^.*",rule,": exact "),"",line)," | ",fixed=TRUE)[[1]][1]
    expected <- numbers(sub("log2","log",text,fixed=TRUE))
    id <- paste(label,bam,rule)
    checks[[id]] <- part4(id,c(printed(d$exact,3),d$median_difference,printed(d$sd_log2,3)),expected)
  }
}
log <- loglines("v_s48_rules")
steps <- read_gst("normalized_factors.tsv")
for (line in log) {
  if (startsWith(line,"[")) {
    label <- sub("^\\[([^]]+)\\].*","\\1",line)
    column <- sub("^.*\\] ([^ ]+) factor.*","\\1",line)
    checks[[label]] <- part4(label,printed(steps$factor[steps$column==column],6),
                               as.numeric(sub(".*factor ","",line)))
  } else if (grepl(" exact ",line)) {
    rule <- sub(" .*","",trimws(line))
    if(rule=="proper") rule <- "pairs_proper"
    d <- rules[rules$seed==11L & rules$label==label & rules$rule==rule,]
    id <- paste(label,rule)
    expected <- numbers(sub("within1","within",sub("^.*exact ","",line)))
    checks[[id]] <- part4(id,c(printed(d$exact,3),printed(d$within1,3),d$median_difference,printed(d$ratio,3)),
                            expected)
  }
}
minima <- grep("^   S.*: [0-9]",log,value=TRUE)
stopifnot(length(minima)==14L)
checks$min <- part4("initial August implied step",printed(steps$min_positive[steps$table=="aug"],6),
                    as.numeric(sub("^.*: ","",minima)))
a <- read_gst("initial_scale_failures.tsv")
checks$age_error <- part4("age mapped error",max(a$max_deviation[a$version=="agectrl" & a$rule=="mapped"]),
                          numbers(loglines("age_raw_counts_attempt1_failed",FALSE)[2])[2],1e-12)
stopifnot(sum(a$version=="aug" & a$rule=="minimum" & a$not_integral>0)==3L)
limits <- read_gst("aug_filter_limits.tsv")
expected <- numbers(sub(".*quantiles ","",loglines("aug_count_floor",FALSE)))
checks$floor <- part4("observed August limits",printed(limits$value,2),expected)

# Product and concentration checks at their recorded decimal places.
s <- read_gst("scale_summary.tsv")
p <- read_gst("scale_products.tsv")
h <- read_gst("s48_candidates.tsv")
idx <- match(p$track,lib$track)
lines <- loglines("v_libsize_product")
records <- grep(" k=",lines,value=TRUE)
stopifnot(length(records)==44L)
for (i in seq_along(records)) {
  r <- records[i]
  column <- sub(" .*","",trimws(r))
  bam <- strsplit(trimws(r)," +")[[1]][2]
  row <- p[i,]
  stopifnot(row$column==column,observed$bam[idx[i]]==bam)
  id <- paste(row$table,column,"product")
  k <- steps$k[steps$column==column]
  delta <- 100*(row$mapped/s$others_mean[s$table==row$table]-1)
  checks[[id]] <- part4(id,c(k,printed(row$diffbind_factor,6),printed(row$mapped,0),printed(delta,2)),
                        numbers(sub(".* k=","",r)))
}
expected <- grep("S48 product",lines,value=TRUE)
checks$s48 <- part4("six candidate scales",as.numeric(t(cbind(h$n,printed(h$product,0),printed(h$percent_difference,2)))),
                     numbers(sub(".*with [^ ]+ ","",expected)))
for (i in seq_len(nrow(s))) {
  d <- s[i,]
  pattern <- paste0("^",sub("^age","",d$table),":")
  x <- sub(".*mean ","",grep(pattern,lines,value=TRUE))
  checks[[d$table]] <- part4(paste(d$table,"other products"),c(printed(d$others_mean,0),printed(100*d$others_cv,3),
     printed(d$others_min,0),printed(d$others_max,0)),numbers(x))
}
identity <- loglines("identity",FALSE)
previous <- grep("CV of factor",identity,value=TRUE)
checks$identity <- part4("all products including S48",
     as.numeric(t(cbind(printed(s$observed_cv,4),s$mapped_mean_depth,s$observed_mean))),numbers(previous),1e-12)
conc <- read_gst("concentration_checks.tsv")
previous <- grep("^Aug Conc check",identity,value=TRUE)
checks$conc <- part4("three concentration models per genotype",conc$max_abs[c(1,4,2,5,3,6)],
                     numbers(sub("^.*ctrl maxabs ","",previous)),1e-12)
finish_arrays(checks,"a05_07_logs")
