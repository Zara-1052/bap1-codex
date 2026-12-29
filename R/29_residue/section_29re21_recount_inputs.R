# 29_residue/section_29re21_recount_inputs.R
# Can raw midpoints, continuous tracks and the original sequence context recover the comparison inputs?
# Unit    one selected window in each of 68 distinct sources
# Inputs  29re18–20 independent counts and track values, 29l3 signal arrays, both mouse FASTAs and 29re08 registry
# Outputs 29_residue/tables/ residue_recount_values.tsv.gz, residue_recount_sources.tsv and residue_recount_errors.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re21_recount_inputs.R

library(data.table)
setDTthreads(1L)
source("29_residue/recount_windows.R")
out <- recount_root
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
genome <- file.path(work,"reference_data/mm10.fa")
hard <- paste0(Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),".fa")
tracks <- fread(file.path(out,"recount_tracks.tsv.gz"))
pairs <- fread(file.path(out,"recount_pairs.tsv.gz"))
prior <- fread(file.path(out,"residue_genes_initial_locations.tsv"))
panel <- readRDS("29_polycomb/tables/rebalance/arrays.rds")
roster <- c("recount_ac_sources.tsv","recount_other_sources.tsv","recount_pair_sources.tsv")
sources <- rbindlist(lapply(roster,function(f)fread(file.path(out,f))),use.names=TRUE)
stopifnot(nrow(sources)==68L,!anyDuplicated(sources$key),!anyDuplicated(sources$field),
         identical(tracks$landmark,pairs$landmark),identical(tracks$landmark,prior$landmark))
d <- cbind(tracks,pairs[,!"landmark"])

# 29re21.1  Distinguish reference coverage from the GC covariate ----
# Visibility covers all 4,001 bases. The earlier location model
# used a narrower GC fraction over the center and 500 bp to
# either side. Keep the original storage width for this fraction.
span <- GenomicRanges::GRanges(d$chrom,IRanges::IRanges(d$start+1L,d$end))
sequence <- Rsamtools::scanFa(genome,param=span)
hidden <- Rsamtools::scanFa(hard,param=span)
stopifnot(all(Biostrings::width(sequence)==4001L),!any(Biostrings::letterFrequency(sequence,"N")>0L))
near <- Biostrings::subseq(sequence,start=1501L,end=2501L)
d[,hidden:=as.numeric(Biostrings::letterFrequency(hidden,"N"))/4001]
d[,gc:=float32(as.numeric(Biostrings::letterFrequency(near,"GC"))/1001)]
d[,ln_length:=log(length)]
print(d[1:3,.(landmark,gc,hidden,ln_length)])

# 29re21.2  Check each genotype, library, array and count before aggregating ----
# The K36me2 arrays include the historical sensitivity pair.
# Me1 and adult me3 counts must agree exactly, even when
# log transformations are numerically indistinguishable.
i <- match(d$landmark,panel$landmark)
stopifnot(!anyNA(i),all(panel$center[i]==d$center))
terms <- c(k36me2="k",k36me3="k36me3",me1="m",adult="adult_log")
errors <- list()
for (mark in names(terms)) {
  field <- terms[[mark]]
  reference <- panel[[field]]
  for (group in 1:2) for (replicate in seq_len(dim(reference)[3L])) {
    name <- paste(mark,c("ctrl","mut")[group],replicate,sep="_")
    delta <- abs(d[[name]]-reference[i,group,replicate])
    if (max(delta)>=2e-6) stop(name," differs at ",d$landmark[which.max(delta)])
    if (mark %in% c("me1","adult"))
       stopifnot(all(d[[paste0(name,"_N")]]==panel[[paste0(mark,"_counts")]][i,group,replicate]))
    errors[[name]] <- data.table(source=field,field=name,n=nrow(d),maximum=max(delta))
  }
}

# 29re21.3  Reconstruct the control level and genotype change of each matched track ----
# The original profile table retained single-precision summary
# columns, including the difference after averaging on the log scale.
for (mark in c("ac","ub","atac")) {
  keys <- function(group) paste(mark,group,seq_len(track_sizes[[mark]]),sep="_")
  ctrl <- rowMeans(d[,keys("ctrl"),with=FALSE])
  d[,(paste0(mark,"_c")):=float32(ctrl)]
  if (mark!="atac") {
    mut <- rowMeans(d[,keys("mut"),with=FALSE])
    d[,(paste0(mark,"_d")):=float32(mut-ctrl)]
  }
}
for (name in c("gc","hidden","ub_c","ac_c","ub_d","ac_d","atac_c","ln_length")) {
  error <- max(abs(d[[name]]-prior[[name]]))
  if (error>=2e-6) stop("Mismatched measurement ",name)
  errors[[name]] <- data.table(source="gene_covariate",field=name,n=nrow(d),maximum=error)
}
checks <- rbindlist(errors)
print(checks[,.(measurements=sum(n),largest=max(maximum)),by=source])
write_precise(sources,file.path(out,"residue_recount_sources.tsv"))
write_precise(checks,file.path(out,"residue_recount_errors.tsv"))
write_precise(d,file.path(out,"residue_recount_values.tsv.gz"))
cat("Saved",nrow(d),"gene measurements and",nrow(sources),"source records in",out,"\n")
