source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_coding/tables"
source("29_coding/gene_regions.R")
# Every count and support decision must agree exactly. The printed
# source checksum names the original input product, including for
# regenerated BAMs. Check the measured 20b counts as a separate path.
regions <- readRDS(file.path(out,"count_regions.rds"))
compare_tables("29c10_locations",new("gene_fragment_intervals.tsv.gz"),
  old("gene_fragment_intervals.tsv.gz"),c("ensembl","area","start","end"))
flanks <- unique(regions$flanks[,.(landmark,chrom,center,held)])
z <- old("side_measures.tsv.gz")
stopifnot(identical(flanks$landmark,z$landmark))
compare_tables("29c10_flank_sites",flanks,z[,names(flanks),with=FALSE],"landmark")
sources <- new("libraries.tsv")[extension==FALSE]
checks <- list()
for (i in seq_len(nrow(sources))) {
  id <- sources$key[i]
  r <- readRDS(file.path(out,"counts",paste0(id,".rds")))
  original <- file.path(retained,"raw_counts",paste0(id,".parquet"))
  proof <- jsonlite::fromJSON(file.path(retained,"raw_counts",paste0(id,".json")))
  stopifnot(fingerprint(original)==proof$sha256,proof$source==sources$sha256[i],
            all(r$depths==unlist(proof[names(r$depths)])),r$checks["sites"]==proof$checked)
  q <- as.data.table(read_parquet(original))
  stopifnot(identical(q$landmark,regions$sites$landmark),
            setequal(setdiff(names(q),"landmark"),colnames(r$values$sites)))
  obs <- r$values$sites
  for (field in colnames(obs)) {
    if (!all(obs[,field]==q[[field]])) {
      k <- which(obs[,field]!=q[[field]])[1L]
      stop(id," ",field," ",q$landmark[k]," ",obs[k,field]," vs ",q[[field]][k])
    }
  }
  checks[[i]] <- data.table(assay=sources$assay[i],library=id,source=sources$source[i],
       n=nrow(q),fields=ncol(obs),values=length(obs),differences=0L,raw_sha256=proof$sha256)
  cat(id,length(obs),"counts checked\n")
}
checks <- rbindlist(checks)
fwrite(checks,"verification/chromatin/29c11_regions.tsv",sep="\t")
print(checks[,.(n=.N,values=sum(values)),by=assay])
for (mark in unique(sources$assay)) {
  depth <- new(paste0("fragment_depth_",mark,".tsv"))
  original <- old(paste0("fragment_depth_",mark,if (mark=="k4") "_partial" else "",".tsv"))
  depth[,source:=sha256]
  fields <- setdiff(names(original),c("sha256","code"))
  compare_tables(paste0("29c11_depth_",mark),depth[,..fields],original[,..fields],"key")
  if (mark=="ring") next
  files <- list(coding_counts=c("scope","mode","id"),coding_libraries="key")
  if (mark!="normal") files <- c(files,list(gene_fragment_counts=c("area","ensembl","mode"),gene_fragment_depth="key"))
  if (mark!="k4") files <- c(files,list(me1_blocks_counts=c("block","mode"),
    me1_blocks_validation="key",side_counts="landmark",side_depth="key"))
  for (name in names(files)) {
    suffix <- sub(".*_","",name)
    prefix <- sub("_[^_]+$","",name)
    filename <- paste0(prefix,"_",mark,"_",suffix,".tsv",if(suffix=="counts") ".gz" else "")
    a <- new(filename)
    b <- old(filename)
    rows <- files[[name]]
    stopifnot(all(vapply(rows,function(k)all(a[[k]]==b[[k]]),TRUE)))
    compare_tables(paste0("29c12_",name,"_",mark),a,b,rows)
  }
}
cat("Checked all",sum(checks$values),"site-count fields and every retained gene/side/block count table.\n")
