source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/chromhmm/results"
out <- "29_chromhmm/tables"
verify <- file.path(dirname(reference),"verify/results")
# Check the reconstructed 50 bp midpoint counts without using
# those bins. Assign exact public fragment centers to the BED rows.
samples <- new("fragments/fragment_counts.tsv")
d <- new("state_segments.tsv.gz")[autosomal==TRUE]
source_root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/fragments")
cre <- fread(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/tads/cre_artifact_blacklist.bed"),
       header=FALSE,select=1:3,col.names=c("chrom","start","end"))
states <- unique(d$id)
recount <- totals <- list()
within <- function(position,start,end) {
  sum(findInterval(end,position,left.open=TRUE)-findInterval(start,position,left.open=TRUE))
}
for (srr in samples$srr) {
  rows <- as.data.table(read_parquet(file.path(source_root,paste0(srr,".parquet")),c("ch","left","span","mapq")))
  stopifnot(nrow(rows)==samples$n_all[match(srr,samples$srr)])
  fragments <- unique(rows[mapq>=30L,.(ch,left,span)])
  stopifnot(nrow(fragments)==samples$n_q30u[match(srr,samples$srr)])
  fragments[,mid:=left+span%/%2L]
  setorder(fragments,ch,mid)
  positions <- split(fragments$mid,fragments$ch)
  for (j in 1:19) {
    chr <- paste0("chr",j)
    mids <- positions[[as.character(j)]]
    excluded <- cre[chrom==chr]
    clean <- rep(TRUE,length(mids))
    for (k in seq_len(nrow(excluded))) clean[mids>=excluded$start[k] & mids<excluded$end[k]] <- FALSE
    lab <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
    readable <- lab[pmin(mids%/%50L+1L,length(lab))]<7L
    totals[[paste(srr,chr)]] <- data.table(srr=srr,chrom=chr,tot_auto=length(mids),tot_nocre=sum(clean),tot_readable=sum(readable))
    sets <- list(auto=mids,nocre=mids[clean],readable=mids[readable])
    for (state_name in states) {
      seg <- d[chrom==chr & id==state_name]
      seg_total <- vapply(sets,within,0,start=seg$start,end=seg$end)
      win_total <- vapply(sets,within,0,start=seg$mid-5000L,end=seg$mid+5000L)
      recount[[paste(srr,chr,state_name)]] <- data.table(srr=srr,chrom=chr,state=state_name,
            seg=seg_total[1L],win=win_total[1L],seg_nocre=seg_total[2L],win_nocre=win_total[2L],
            seg_readable=seg_total[3L],win_readable=win_total[3L])
    }
  }
  cat(format(Sys.time()),srr,"raw",nrow(rows),"unique filtered",nrow(fragments),"\n")
  rm(rows,fragments,positions)
  gc()
}
compare_tables("29ch14_all_masses",new("fragments/counts_by_chromosome.tsv"),rbindlist(recount),c("srr","chrom","state"))
compare_tables("29ch14_all_depths",new("fragments/denominators_by_chromosome.tsv"),rbindlist(totals),c("srr","chrom"))
cat("All segment and window counts, including matched numerator masks, independently recovered\n")
