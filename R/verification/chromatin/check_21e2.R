# Rscript verification/chromatin/check_21e2.R from research/R
# The failed number-split program printed effective sizes to six places
# and effects to three. Preserve those units and compare every printed
# result exactly. Later, unrounded successful tables were tested in 21e.
# Grid displays print means of four increments to five decimal places.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
base <- "21_variant/tables"
old <- file.path(base,"historical")
attempt <- file.path(old,"first_attempt")
history <- "verification/chromatin/history"
saved <- file.path(history,"check_arms")
dir.create(saved,showWarnings=FALSE)
hashes <- fread(file.path(history,"programs.tsv"))
read_version <- function(path,program) {
  lines <- readLines(path)
  expected <- hashes[source==paste0("investigations/asymmetry/",program,".py"),old_sha256]
  stopifnot(length(expected)==1L,startsWith(lines[4L],expected))
  lines
}
tokens <- function(x) strsplit(trimws(x)," +")[[1L]]

# 1. Earlier support failure, checked from all logged values ----
text <- read_version(file.path(history,"support/asymmetry_balance.log"),"balance")
starts <- grep("^[0-5] (atac|ac|ub|z) [AB] ",text)
seen <- rbindlist(lapply(seq_along(starts),function(panel) {
  i <- starts[panel]
  label <- tokens(text[i])
  stopifnot(identical(tokens(text[i+1L]),c("outcome","hmc","mc","sum")))
  model <- NA_character_
  rows <- list()
  for (j in 1:5) {
    x <- tokens(text[i+2L+j])
    if (length(x)==6L) model <- x[1L] else x <- c(model,x)
    stopifnot(length(x)==6L)
    rows[[j]] <- data.table(panel=panel,band=as.integer(label[1]),selector=label[2],chip_split=label[3],
      maximum=as.numeric(label[4]),model=x[1],dna_test=x[2],ESS=as.numeric(x[3]),
      hmc=as.numeric(x[4]),mc=as.numeric(x[5]),sum=as.numeric(x[6]))
  }
  rbindlist(rows)
}))
models <- fread(file.path(attempt,"models.tsv"))
results <- fread(file.path(attempt,"outcomes.tsv"))
keys <- c("panel","band","selector","chip_split","model","dna_test")
printed <- models[printed==TRUE,c(keys,"ESS","imbalance"),with=FALSE]
# Compare the displayed decimals themselves. At 31763.384591 the
# binary result of round(...,6) is one double below the parsed text.
written <- function(x,digits) as.numeric(sprintf(paste0("%.",digits,"f"),x))
printed[,maximum:=written(max(imbalance),6L),by=panel]
printed[,ESS:=written(ESS,6L)]
printed[,imbalance:=NULL]
observed <- dcast(results[printed==TRUE],panel+band+selector+chip_split+model+dna_test~outcome,
                  value.var="effect")
observed[,c("hmc","mc","sum"):=lapply(.SD,written,digits=3L),.SDcols=c("hmc","mc","sum")]
computed <- merge(printed,observed,by=keys)
compare_tables("console",computed,seen,keys,directory=saved)
write_precise(computed,file.path(saved,"printed_values.tsv"))
failure <- models[stage=="first failure"]
stopifnot(uniqueN(seen$panel)+1L==failure$panel,any(grepl("AssertionError",text,fixed=TRUE)),
          any(grepl("assert abs(orient@w)<.0001 and abs(after).max()<.005",text,fixed=TRUE)),
          startsWith(tail(text,1L),"exit 1"))
# The successful rerun retains a diagnostic for every attempt. Its
# values establish which model in the unfinished panel failed first.
ref <- "../investigations/asymmetry/results/number_splits"
full <- fread(file.path(ref,"balanced.tsv"))
previous <- unique(full[,.(band,selector,chip_split,model,dna_test,imbalance,intercept,ESS,supported)])
previous[,first_rule:=intercept<.0001 & imbalance<.005]
setnames(previous,"supported","later_rule")
compare_tables("model_support",models[,names(previous),with=FALSE],previous,keys[-1L],
               c("ESS","intercept","imbalance"),atol=2e-8,rtol=1e-8,
               thresholds=list(intercept=.0001,imbalance=.005,ESS=500),directory=saved)
print(failure[,.(step,band,selector,chip_split,model,dna_test,worst,imbalance,ESS)])

# 2. Number-based effects and original scale runs ----
text <- read_version("../logs/asymmetry_sides.log","effects")
version <- fread(file.path(ref,"contrasts_manifest.tsv"))
n <- rbindlist(lapply(grep("^chr",text,value=TRUE),function(line) {
  f <- tokens(line)
  data.table(chrom=f[1],rows=as.numeric(f[2]),measurements=as.numeric(f[3]),bytes=as.numeric(f[4]))
}))
original <- merge(version[,.(chrom,rows,size)],n,by="chrom",all=TRUE)
recovered <- fread("verification/chromatin/restored_arms/run1/release_manifest.tsv")[stage=="effects"]
record <- merge(original,recovered[,.(chrom,n,fields)],by="chrom",all=TRUE)
stopifnot(nrow(record)==19L,all(record$rows.x==record$rows.y),all(record$n==record$rows.x),
          all(record$size==record$bytes),all(record$measurements==record$fields))
write_precise(record,file.path(saved,"number_split_sizes.tsv"))

logs <- c(pilot="asymmetry_scale_pilot.log",number="asymmetry_scale.log",run="flowcell_scale.log")
comparisons <- list()
for (series in names(logs)) {
  lines <- read_version(file.path("../logs",logs[series]),"scale")
  block <- grep("^width ",lines)
  archived <- rbindlist(lapply(block,function(i) {
    key <- tokens(lines[i])
    stopifnot(identical(tokens(lines[i+1L]),c("target","hmc","mc","share","sum")))
    rows <- t(vapply(lines[i+3:12],tokens,character(5)))
    data.table(arm_kb=as.numeric(key[2]),n=as.numeric(key[3]),mark=rows[,1],hmc=as.numeric(rows[,2]),
               mc=as.numeric(rows[,3]),share=as.numeric(rows[,4]),sum=as.numeric(rows[,5]))
  }))
  dir <- if (series=="run") base else old
  table <- fread(file.path(dir,"grid_prediction.tsv.gz"))[model=="adjusted"]
  if (series=="pilot") table <- table[arm_kb==25L]
  means <- table[,.(estimate=written(mean(last),5L),splits=.N),by=.(arm_kb,n,mark,target)]
  stopifnot(all(means$splits==4L))
  values <- dcast(means,arm_kb+n+mark~target,value.var="estimate")
  compare_tables(paste0("scale_",series),values,archived,c("arm_kb","mark"),directory=saved)
  comparisons[[series]] <- cbind(series,means)
}
fwrite(rbindlist(comparisons),file.path(saved,"printed_increments.tsv"),sep="\t")
cat("All",nrow(seen)*3L,"old effects and",sum(vapply(comparisons,nrow,1L)),"Q² displays agree\n")
