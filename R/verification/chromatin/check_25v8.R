# Rscript verification/chromatin/check_25v8.R from research/R
# Read the printed class, overlay and Hox numbers directly. Require
# exact agreement at two or three displayed decimals. For Hox values
# printed in full, allow 1e-12 absolute for the log and ratio operations.
source("verification/chromatin/compare_tables.R")
input <- "../investigations/ub_composition/other_assays/logs"
root <- "25_assays/tables"
totals <- file.path(root,"revisions/class_means")
saved <- "verification/chromatin/history/check_means"
dir.create(saved,showWarnings=FALSE)
read <- function(table) fread(file.path(totals,paste0(table,".tsv")),na.strings=c("","NA"))
compare <- function(label,x,y,keys) compare_tables(label,x,y,keys,directory=saved)
# Match the displayed decimal output of NumPy's nearest-even scaling.
as_printed <- function(x,places=3L) round(x*10^places)/10^places
split_fields <- function(lines) strsplit(trimws(lines)," +")
rows <- function(lines) {
  x <- do.call(rbind,split_fields(lines))
  stopifnot(!anyNA(x))
  tab <- as.data.table(x[-1,,drop=FALSE])
  setnames(tab,x[1,])
  tab
}
read_dictionary <- function(line) {
  raw <- paste0("{",sub("^[^{]*\\{","",line))
  raw <- gsub("np[.]float64[(]([-+.0-9eE]+)[)]","\\1",raw)
  raw <- gsub("nan","null",raw,fixed=TRUE)
  raw <- chartr("()'","[]\"",raw)
  jsonlite::fromJSON(raw)
}

# 1. One row per class, overlay and assay, with separate denominators ----
lines <- readLines(file.path(input,"class_overlay_snr.log"))
source_rows <- lapply(grep("^===",lines),function(i) {
  assay <- sub("^=== ","",lines[i])
  raw <- read_dictionary(lines[i+1L])
  adj <- read_dictionary(lines[i+2L])
  ranges <- read_dictionary(lines[i+3L])
  stopifnot(setequal(names(adj),names(ranges)),setequal(paste0("raw__",names(adj)),names(raw)))
  rbindlist(lapply(names(adj),function(key) {
    data.table(assay=assay,quantity=key,raw_mean=raw[[paste0("raw__",key)]],
               adjusted_mean=adj[[key]][1L],n_adjusted=adj[[key]][2L],
               min_enrichment=ranges[[key]][1L],max_enrichment=ranges[[key]][2L])
  }))
})
intended <- rbindlist(source_rows)
initial <- read("adjusted")[cohort=="all" & start_rule=="as_read"]
x <- initial[,names(intended),with=FALSE]
x[,c("raw_mean","adjusted_mean"):=lapply(.SD,as_printed),.SDcols=c("raw_mean","adjusted_mean")]
x[,c("min_enrichment","max_enrichment"):=lapply(.SD,as_printed,places=2L),
  .SDcols=c("min_enrichment","max_enrichment")]
compare("signal_means",x,intended,c("assay","quantity"))
print(initial[,.(n=.N,no_pairs=sum(n_adjusted==0),partial=sum(n_adjusted>0L & n_adjusted<pairs)),by=assay])

# 2. Every displayed overlap count, pair, group mean and area ----
lines <- readLines(file.path(input,"class_overlay.log"))
starts <- grep("^===",lines)
observed <- fread(text=paste(lines[seq_len(starts[1]-2L)],collapse="\n"),header=FALSE,
                  col.names=c("sample","readable_total"))
raw <- fread(file.path(root,"share/library_shares.tsv"))[
  definition=="historical" & route=="pairs" & dedup=="unique",.(sample,readable_total)]
compare("readable",raw,observed,"sample")
measured <- read("pair_values")[start_rule=="as_read",.(assay,pair,quantity,raw=as_printed(raw))]
groups <- read("raw")[start_rule=="as_read" & cohort=="all",.(assay,quantity,value=as_printed(value))]
pairs <- means <- list()
for (i in starts) {
  assay <- sub("^=== ","",lines[i])
  last <- min(which(seq_along(lines)>i & startsWith(lines,"mean ")))
  tab <- rows(lines[(i+1L):(last-1L)])
  tab[,assay:=assay]
  d <- melt(tab,id.vars=c("assay","pair"),variable.name="quantity",variable.factor=FALSE,
            value.name="raw")
  d[,raw:=as.numeric(raw)]
  pairs[[assay]] <- d
  group <- read_dictionary(lines[last])
  means[[assay]] <- data.table(assay=assay,quantity=names(group),value=unlist(group,use.names=FALSE))
}
compare("raw_pairs",measured,rbindlist(pairs),c("assay","pair","quantity"))
compare("raw_averages",groups,rbindlist(means),c("assay","quantity"))
i <- grep("^territory ",lines)
area <- rows(lines[c(i+1L,(i+3L):length(lines))])
setnames(area,1L,"class")
area <- melt(area,id.vars="class",variable.name="overlay",variable.factor=FALSE,value.name="percent")
area[,percent:=as.numeric(percent)]
compare("territory",read("readable_area")[,.(class,overlay,percent=as_printed(percent))],
        area,c("class","overlay"))

# 3. Hox library, pair and assay comparisons ----
lines <- readLines(file.path(input,"hox.log"))
library_values <- rbindlist(lapply(grep("^[{]",lines,value=TRUE),function(line) as.data.table(read_dictionary(line))))
hox <- fread(file.path(root,"excess/hox_library_shares.tsv"))
compare_tables("hox_libraries",hox,library_values,c("assay","sample"),c("s_hox","e_hox"),
               atol=1e-12,directory=saved)
span <- fread(file.path(root,"territory.tsv"))[chrom=="autosomes"]
printed <- grep("^Hox territory",lines,value=TRUE)
target <- sprintf("Hox territory share %.6g (%d readable bp)",span$hox_span_bins/span$readable_bins,
                  span$hox_span_bins*50)
stopifnot(identical(printed,target))
i <- grep("^Hox territory",lines)
j <- grep("^assay[ ]*$",lines)
individual <- rows(lines[(i+1L):(j-2L)])
fields <- c("e_ctrl","e_mut","log2_share_ratio","R_hox")
individual[,(fields):=lapply(.SD,as.numeric),.SDcols=fields]
h <- fread(file.path(root,"excess/hox_pair_effects.tsv"))
h[,(fields):=lapply(.SD,as_printed),.SDcols=fields]
compare("hox_pairs",h,individual,c("assay","pair"))
assays <- rows(c(paste("assay",trimws(lines[j-1L])),lines[(j+1L):length(lines)]))
fields <- c("log2_share_ratio","R_hox")
assays[,(fields):=lapply(.SD,as.numeric),.SDcols=fields]
calculated <- read("hox")
calculated[,(fields):=lapply(.SD,as_printed),.SDcols=fields]
compare("hox_means",calculated,assays,"assay")

# 4. Test the full-precision comparison separately using row-level counts ----
d <- read("coordinate_changes")
a <- read("adjusted")
for (label in c("as_read","workbook")) {
  folder <- if (label=="as_read") root else "92_provenance/tables/overlay/assays"
  data <- fread(file.path(folder,"excess/cell_diagnostic_reported.tsv"))
  for (panel in c("all","primary")) {
    subset <- if (panel=="primary") data[assay!="RING1B_adult" | startsWith(pair,"260810")] else data
    grouped <- subset[,.(n=sum(is.finite(adj)),adjusted=mean(adj,na.rm=TRUE),raw=mean(raw)),by=.(assay,quantity)]
    compared <- a[start_rule==label & cohort==panel,.(assay,quantity,n=n_adjusted,adjusted=adjusted_mean,raw=raw_mean)]
    compare_tables(paste0("support_",label,"_",panel),compared,grouped,c("assay","quantity"),
                   c("raw","adjusted"),atol=1e-12,thresholds=list(raw=0,adjusted=0),directory=saved)
  }
}
stopifnot(nrow(d)==140L,all(!d$count_changed),!any(d$adjusted_sign_change,na.rm=TRUE))
cat("All class means, denominators, Hox rows and territory percentages agree\n")
