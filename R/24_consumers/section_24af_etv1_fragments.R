# 24_consumers/section_24af_etv1_fragments.R
# Do independently counted fragments support the equal-total comparison?
# Unit is a usable autosomal fragment, then an ETV1-sensitive interval.
# Inputs are the 37k loci, 20a registrations and retained public fragments.
# Outputs include tables/q1_fragment_counts.rds and v7_* totals and effects.
# Working directory is research/R
# Rscript 24_consumers/section_24af_etv1_fragments.R

library(data.table)
setDTthreads(1L)
source("24_consumers/interval_signals.R")
out <- "24_consumers/tables"
fragments <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/fragments")
sites <- fread("37_nuclear/tables/etv_ac_loci.tsv.gz")[clean==TRUE & autosomal==TRUE]
sites[,ch:=as.integer(sub("^chr","",chrom))]
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
candidates <- public[grepl("^(H2AK119ubLate|H3K27acLate)(Ctrl|Mut)[0-9]$",public_name),
                       .(run_accession,public_name,collection_date)]
candidates[,path:=file.path(fragments,paste0(run_accession,".parquet"))]
excluded <- candidates[!file.exists(path)]
samples <- candidates[file.exists(path)]
samples[,mark:=ifelse(startsWith(public_name,"H2AK119ub"),"ub","ac")]
samples[,condition:=ifelse(grepl("Ctrl",public_name),"ctrl","mut")]
print(samples[, .N,by=.(mark,condition)])
stopifnot(nrow(samples)==22L,!anyDuplicated(samples$public_name))

# 24af.1  Count a midpoint once per interval it enters ----
# MAPQ >= 30 is the only additional read filter here. The original
# fragment file has already restricted the count to autosomes. A site
# includes its zero-based left boundary and excludes the right boundary.
counts <- matrix(0L,nrow(sites),nrow(samples),dimnames=list(NULL,samples$public_name))
samples[,mapq30_autosomal_fragments:=0L]
for (i in seq_len(nrow(samples))) {
  x <- as.data.table(read_parquet(samples$path[i],c("ch","left","span","mapq")))
  x <- x[mapq>=30]
  stopifnot(all(x$ch %in% 1:19))
  x[,midpoint:=as.integer(left)+as.integer(span)%/%2L]
  samples$mapq30_autosomal_fragments[i] <- nrow(x)
  for (chr in unique(sites$ch)) {
    rows <- which(sites$ch==chr)
    positions <- sort(x[ch==chr,midpoint],method="radix")
    counts[rows,i] <- site_bounds(positions,sites$start[rows],sites$end[rows])$n
  }
  cat(samples$public_name[i],samples$collection_date[i],nrow(x),sum(counts[,i]),"\n")
}
width_kb <- (sites$end-sites$start)/1000
cpm <- sweep(counts,2L,samples$mapq30_autosomal_fragments,"/")*1e6/width_kb
saveRDS(list(sites=sites,counts=counts,cpm_per_kb=cpm),file.path(out,"q1_fragment_counts.rds"))
write_precise(samples[,.(public_name,mapq30_autosomal_fragments)],file.path(out,"v7_fragment_totals.tsv"))

# 24af.2  Equal library weights and equal collection weights ----
# A count uses one midpoint per fragment.
# The 0.01 pseudocount has units of CPM per kb and applies only to sites.
summaries <- list()
for (assay in c("ac","ub")) {
  panel <- samples[mark==assay]
  ctrl <- panel[condition=="ctrl",public_name]
  mut <- panel[condition=="mut",public_name]
  for (response in c("loss","gain")) {
    y <- cpm[sites$direction==response,c(ctrl,mut),drop=FALSE]
    result <- etv_effect(y,ctrl,mut,.01)
    intervals <- panel[,{
      treated <- public_name[condition=="mut"]
      controls <- public_name[condition=="ctrl"]
      if (length(treated) && length(controls))
        list(effect=mean(result$level[treated])-mean(result$level[controls]))
    },by=collection_date][order(collection_date)]
    summaries[[paste(assay,response)]] <- data.table(mark=assay,direction=response,n=nrow(y),
             n_negative=sum(result$site<0),n_positive=sum(result$site>0),signal_effect=result$effect)
    summaries[[paste(assay,response,"paired")]] <- data.table(mark=assay,
             direction=paste0(response,"_date_paired_mean"),n=nrow(y),
             signal_effect=mean(intervals$effect),n_pairs=nrow(intervals),
             pair_values=paste(sprintf("%.3f",intervals$effect),collapse=";"))
  }
}
result <- rbindlist(summaries,fill=TRUE)
print(result)
write_precise(result,file.path(out,"v7_q1_fragments.tsv"))
cat("Saved midpoint counts and contrasts in",out,"\n")

