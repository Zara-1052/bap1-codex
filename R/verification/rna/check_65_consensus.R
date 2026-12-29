# Rscript verification/rna/check_65_consensus.R from research/R in mariner_env
source("verification/rna/histone_checks.R")
source("64_atac/peak_intervals.R")
folder <- file.path(runs65,"consensus")
root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/mariner_env/bin")
bt <- file.path(root,"bedtools")
checks <- list()
for (name in c("consensus_identity","window_sheet_identity","lab_consensus_origin","lab_consensus_subsets")) {
  x <- read65(paste0(name,".tsv"),folder)
  y <- read65(paste0(name,".tsv"),original65)
  keys <- switch(name,lab_consensus_origin=c("candidate","mark","minsize","lab_file"),
                      lab_consensus_subsets=c("condition","subset"),NULL)
  x <- round65(x,intersect(names(x),c("frac_table_matched","frac_windows_inside","frac","jaccard")),4L)
  checks[[name]] <- compare_sheet(x[names(y)],y,name,key=keys,atol=0,rtol=0)
}
d <- read65("me3_extras.tsv",folder)
y <- subset(read65("developmental_control.tsv",folder),width==150L)
stopifnot(nrow(d)==251L,sum(d$merged)==236L,sum(d$encode)==236L,sum(d$lab)==2L)
record <- with(y,sprintf("%s rebuilt %d matched_to_K119ub_ctrl.bed %d of %d",age,n,identical,lab))
checks$development <- compare_sheet(data.frame(line=record),
         data.frame(line=readLines(file.path(dpa65,"logs/lab_ctrl_consensus_dev_test.log"))),
         "developmental controls")
d <- subset(read65("epi_coverage.tsv",folder),subtracted==1L)
record <- with(d,sprintf("%s: %d/%d full-peak regions overlap Epi/K119ub_consensus.bed (no overlap: %d)",
       export,covered,n,outside))
checks$coverage <- compare_sheet(data.frame(line=sort(record)),
       data.frame(line=sort(readLines(file.path(dpa65,"logs/epi_consensus_coverage.log"))[-1])),
                          "Epi adult H2Aub coverage")

# Use GNU sort and bedtools to recover every coordinate, even
# among sets with numerically similar aggregate overlaps.
sets <- readRDS(file.path(folder,"by_sheet.rds"))
paths <- read65("source_key.tsv",folder)$path
temporary <- setNames(file.path(tempdir(),paste0(seq_along(paths),".bed")),paths)
run_cmd <- function(cmd,out) {
  status <- system2("bash",c("-c",shQuote(paste("set -o pipefail;",cmd))),stdout=out)
  if (status!=0L) stop("Failed on ",cmd)
}
for (path in paths) run_cmd(paste("cut -f1-3",shQuote(path),"| LC_ALL=C sort --parallel=1 -k1,1 -k2,2n"),
                                      temporary[[path]])
shared <- function(paths) {
  file <- tempfile(fileext=".bed")
  cmd <- paste(bt,"multiinter -i",paste(shQuote(temporary[paths]),collapse=" "),
         "| awk '$4>=2' | cut -f1-3 |",bt,"merge -i -")
  run_cmd(cmd,file)
  read_bed(file)
}
combine <- function(x,y) {
  bed <- tempfile(fileext=".bed")
  path <- tempfile(fileext=".bed")
  data.table::fwrite(rbind(x,y)[bed_fields],bed,sep="\t",col.names=FALSE)
  run_cmd(paste("LC_ALL=C sort --parallel=1 -k1,1 -k2,2n",bed,"|",bt,"merge -i -"),path)
  read_bed(path)
}
extent <- function(paths,strict=FALSE) {
  file <- tempfile(fileext=".bed")
  source <- temporary[paths]
  lines <- paste(sprintf("awk 'BEGIN{OFS=\"\\t\"}{print $1,$2,$3,%d}' %s",seq_along(paths),shQuote(source)),
                 collapse="; ")
  extra <- if (strict) "-d -1" else ""
  skip <- if (strict) " && $1!=\"chrM\"" else ""
  cmd <- paste0("(",lines,") | LC_ALL=C sort --parallel=1 -k1,1 -k2,2n | ",bt,
        " merge -i - -c 4 -o count_distinct ",extra," | awk '$4>=2",skip,"' | cut -f1-3")
  run_cmd(cmd,file)
  read_bed(file)
}
match_regions <- function(a,b,label) {
  x <- sort65(a,bed_fields)
  y <- sort65(b,bed_fields)
  compare_sheet(x[bed_fields],y[bed_fields],label,atol=0,rtol=0)
}
for (label in names(sets)) {
  d <- sets[[label]]
  files <- d$files
  groups <- unique(files$group)
  eligible <- list()
  for (g in groups) {
    b <- shared(files$window_path[files$group==g])
    key <- paste(label,g)
    checks[[key]] <- match_regions(d$groups[[g]],b,key)
    eligible[[g]] <- b
  }
  for (minimum in c(0,150)) {
    y <- lapply(eligible,function(z) subset(z,end-start>=minimum))
    union <- combine(y[[1]],y[[2]])
    key <- paste(label,"both",minimum)
    checks[[key]] <- match_regions(if (minimum==0) d$shared else d$filtered,union,key)
  }
  for (strict in c(FALSE,TRUE)) {
    key <- paste(label,"extent",strict)
    checks[[key]] <- match_regions(if (strict) d$native else d$extent,extent(files$window_path,strict),key)
  }
  cat("Matched all candidate intervals for",label,"\n")
}
tiny <- readRDS(file.path(folder,"lab_subset_members.rds"))
lab <- readRDS(file.path(folder,"lab_consensus_members.rds"))$lab
d <- sets$ub$files
for (label in names(tiny)) {
  group <- sub(" .*","",label)
  ids <- strsplit(sub("^[^ ]+ ","",label),"+",fixed=TRUE)[[1L]]
  b <- shared(d$window_path[match(ids,d$id)])
  eligible <- b[b$end-b$start>=150,]
  k <- unique(bed_key(lab[[paste0("K119ub_",group,".bed")]]))
  checks[[label]] <- compare_sheet(data.frame(hit=tiny[[label]]),
         data.frame(hit=k %in% bed_key(eligible)),paste("subset",label),atol=0,rtol=0)
}
write_checks(do.call(rbind,checks),"verification/rna/65_consensus.tsv")
