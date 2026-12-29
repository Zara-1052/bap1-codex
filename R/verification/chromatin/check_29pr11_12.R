# Rscript verification/chromatin/check_29pr11_12.R
# Check historical inline calculations against their actual log rows.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
logs <- "../investigations/polycomb/logs"
results <- "../investigations/polycomb/results"
out <- "29_protocol/tables"
read <- function(name) fread(file.path(out,paste0(name,".tsv")))
lines <- function(file) readLines(file.path(logs,file),warn=FALSE)

# 1. Recover the old search results, including sex and mitochondrial counts.
search <- lines("me1_consensus_search.txt")
start <- grep("^[^ ]+[.]bed [0-9]+ [0-9]+$",search)
stopifnot(length(start)==4)
stop_at <- c(start[-1L],match("Source names grouped by marker",search))
record <- rbindlist(lapply(seq_along(start),function(i) {
  head <- strsplit(search[start[i]]," ")[[1]]
  rest <- strsplit(search[(start[i]+1L):(stop_at[i]-1L)]," ")
  counts <- setNames(c(0,0,0),c("chrX","chrY","chrM"))
  for (r in rest) counts[[r[1]]] <- as.numeric(r[2])
  data.table(file=head[1],rows=as.numeric(head[2]),autosomal=as.numeric(head[3]),
            chrX=counts[1],chrY=counts[2],chrM=counts[3])
}))
actual <- read("control_assemblies")
stopifnot(all(actual$other==0))
compare_tables("29pr11_components",actual[,names(record),with=FALSE],record,"file")
paths <- search[(match("Source names grouped by marker",search)+1L):(match("Related local scripts",search)-1L)]
stopifnot(setequal(paths,read("control_files")$path),length(paths)==12,
    any(grepl("$4 >= 2",search,fixed=TRUE)))
old <- fread(file.path(results,"marker_consensus_recovery.tsv"))
new <- read("control_recovery")
compare_tables("29pr11_support",new[,names(old),with=FALSE],
    old[group=="ctrl" & chromosomes=="autosomes" & mark %in% new$mark],"mark")
# Verify full keys independently by reading BED columns line by line.
key <- function(file) {
  x <- read.table(file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/subtracted_bedfiles",
       "consensus/Epi",file),header=FALSE,sep="\t",stringsAsFactors=FALSE)
  i <- x[[1]] %in% paste0("chr",1:19)
  paste(x[[1]][i],x[[2]][i],x[[3]][i])
}
a <- key("K119ub_ctrl.bed")
b <- key("K119ub_ctrl_v3.bed")
both <- fread(file.path(out,"control_versions.tsv.gz"))
ids <- with(both,paste(chrom,start,end))
stopifnot(identical(both$ub,ids %in% a),identical(both$ub4,ids %in% b),setequal(ids,union(a,b)))
cat(length(ids),"distinct autosomal BED keys,",length(intersect(a,b)),"shared\n")

# 2. Recover the seven grouped rows and the 4,752 + 6 × 4,437 assertion.
prior <- lines("closeout_windows_check.log")
stamp <- tail(prior,8)[1:7]
contents <- lapply(trimws(stamp),function(s) strsplit(s," +")[[1]])
panel <- ""
sizes <- rbindlist(lapply(contents,function(f) {
  if (length(f)==5L) panel <<- f[1L]
  x <- tail(f,4)
  data.table(panel=panel,region=x[1],size=as.integer(x[2]),minimum=as.integer(x[3]),maximum=as.integer(x[4]))
}))
compare_tables("29pr12_groups",read("mask_comparison_sizes"),sizes,c("panel","region"))
windows <- fread(file.path(out,"mask_comparison_windows.tsv.gz"))
pool <- fread(file.path(results,"mask_windows.tsv.gz"))
central <- fread(file.path(results,"methyl_keys_main.tsv"))$landmark
sides <- fread(file.path(results,"side_measures.tsv.gz"),select="landmark")$landmark
old <- pool[(panel=="summit" & key %in% central) | (panel %in% c("left","right") & key %in% sides)]
setnames(old,"key","landmark")
compare_tables("29pr12_windows",windows,old,c("panel","region","landmark"))
stopifnot(nrow(windows)==4752L+6L*4437L)
cat("All four BED populations, 12 sources and 31,374 window coordinates verified\n")

