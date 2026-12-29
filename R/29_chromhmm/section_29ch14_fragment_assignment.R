# 29_chromhmm/section_29ch14_fragment_assignment.R
# Do independent H2AK119ub fragments enter the same genomic states?
# Unit    one unique high-quality fragment midpoint in a 50 bp genomic bin
# Inputs  22d public midpoint counts, 24c2 depths, 29ch11 weights and the Cre exclusion BED
# Outputs all midpoint counts by chromosome, state, compatibility mask and library
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch14_fragment_assignment.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
dest <- file.path(out,"fragments")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
midpoints <- "22_ubiquitin/tables/midpoints"
labels <- "22_ubiquitin/tables/labels"
weight_dir <- file.path(out,"tracks/weights")
file <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/tads/cre_artifact_blacklist.bed")
cre <- fread(file,header=FALSE,col.names=c("chrom","start","end","label"))
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
depth <- fread("24_scale/tables/trace/library_stats.tsv")
libraries <- public[grepl("^H2AK119ubLate(Ctrl|Mut)[1-6]$",public_name),
            .(public_name,srr=run_accession,date=collection_date,genotype=fifelse(grepl("Mut",public_name),"mut","ctrl"))]
setorder(libraries,public_name)
stopifnot(nrow(libraries)==12L,!anyDuplicated(libraries$srr),all(cre$start%%50L==0L & cre$end%%50L==0L))
print(libraries)
print(cre)

# 29ch14.1  Why do binned midpoint counts suffice for an exact test? ----
# The genomic boundaries of all segments, ±5 kb windows, and the
# three Cre regions are multiples of 50 bp. No midpoint bin straddles
# an edge. Section 22d collapsed records after the MAPQ ≥ 30 filter.
# Each covered segment counts a midpoint once, but overlapping
# heatmap windows can count the same midpoint more than once.
read_midpoints <- function(srr,chr) readRDS(file.path(midpoints,paste0(srr,"_",chr,".rds")))
bivalent <- readRDS(file.path(weight_dir,"chr10.rds"))$S3
example <- read_midpoints(libraries$srr[1],"chr10")
bivalent[,count:=example[index]]
bivalent[,in_heatmap:=count*window]
print(head(bivalent[segment==1L & window>1L]))
write_precise(head(bivalent,250L),file.path(dest,"first_bivalent_bins.tsv"))

# 29ch14.2  Change the genome-wide denominator one exclusion at a time ----
# The earlier reviewer varied the denominator alone. Preserve the
# numerators after applying the corresponding exclusion too, so that
# effects with matching numerator territory can be compared separately.
totals <- hits <- list()
for (k in 1:19) {
  chr <- paste0("chr",k)
  weights <- readRDS(file.path(weight_dir,paste0(chr,".rds")))
  lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  drop <- cre[chrom==chr]
  nocre <- rep(TRUE,length(lab))
  if (nrow(drop)) for (r in seq_len(nrow(drop)))
     nocre[(drop$start[r]%/%50L+1L):(drop$end[r]%/%50L)] <- FALSE
  readable <- lab<7L
  for (i in seq_len(nrow(libraries))) {
    srr <- libraries$srr[i]
    counts <- read_midpoints(srr,chr)
    stopifnot(length(lab)==length(counts))
    key <- paste(srr,chr)
    totals[[key]] <- data.table(srr=srr,chrom=chr,tot_auto=sum(counts),
           tot_nocre=sum(counts[nocre]),tot_readable=sum(counts[readable]))
    hits[[key]] <- rbindlist(lapply(weights,function(w) {
      mass <- counts[w$index]
      keep <- nocre[w$index]
      stopifnot(all(readable[w$index]==w$readable))
      data.table(srr=srr,chrom=chr,seg=sum(mass*w$segment),win=sum(mass*w$window),
       seg_nocre=sum(mass*w$segment*keep),win_nocre=sum(mass*w$window*keep),
       seg_readable=sum(mass*w$segment*w$readable),win_readable=sum(mass*w$window*w$readable))
    }),idcol="state")
  }
  cat("Checked",chr,"in",nrow(libraries),"libraries\n")
}
denominators <- rbindlist(totals)
counts <- rbindlist(hits)
write_precise(denominators,file.path(dest,"denominators_by_chromosome.tsv"))
write_precise(counts,file.path(dest,"counts_by_chromosome.tsv"))

# 29ch14.3  Reconcile the fragment totals before division ----
library_depth <- denominators[,lapply(.SD,sum),by=srr,.SDcols=c("tot_auto","tot_nocre","tot_readable")]
totals <- merge(libraries,library_depth,by="srr")
totals[depth,on="srr",c("n_all","n_q30u"):=list(i.n_all,i.n_unique)]
stopifnot(all(totals$n_q30u==totals$tot_auto))
fields <- c("seg","win","seg_nocre","win_nocre","seg_readable","win_readable")
by_state <- counts[,lapply(.SD,sum),by=.(srr,state),.SDcols=fields]
wide <- dcast(by_state,srr~state,value.var=fields)
setnames(wide,sub("^(.*)_(S[0-9]+)$","\\2_\\1",names(wide)))
merged <- merge(totals,wide,by="srr")
setorder(merged,public_name)
print(merged[,.(public_name,n_all,tot_auto,tot_nocre,tot_readable,S3_seg,S3_win)])
write_precise(merged,file.path(dest,"fragment_counts.tsv"))
cat("Saved all fragment counts in",dest,"\n")
