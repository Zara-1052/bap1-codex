# 65_histones/01_runs/section_65d3_replicate_subsets.R
# Which files supplied the control and mutant Epi backgrounds?
# Unit    A distinct region of shared peak support across three to six candidate replicates.
# Inputs  65d BEDs and replicate combinations, 65c4 adult downloads and Epi references.
# Outputs 65_histones/01_runs/consensus/{lab_consensus_origin,lab_consensus_subsets,
#         developmental_control,epi_coverage}.tsv and member identities.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65d3_replicate_subsets.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/consensus"
epi <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
input <- "65_histones/01_runs/tables"
sets <- readRDS(file.path(folder,"by_sheet.rds"))
peaks <- readRDS(file.path(folder,"peaks.rds"))
download <- read.delim(file.path(input,"download_membership.tsv.gz"))
data.table::setDTthreads(1L)
files <- list.files(epi,pattern="^(K119ub|K27ac|K27me3)_")
lab <- setNames(lapply(file.path(epi,files),read_bed),files)

# 1. Compare both genotypes and their merged union with each
# laboratory file. Preserve each score and retain the lexically
# later label in a tie, as in the original (count, label) ranking.
tests <- data.frame(sheet=c("ub","ub_without_P56","ub_51_60","ub_without_P60","ac","me3"),
      mark=c(rep("K119ub",4),"K27ac","K27me3"),
      candidate=c("all 6v6","5v5 without P56 pair","4v4 P51+P60","4v4 first8","all 5v5","all 4v4"))
summaries <- matched <- list()
for (i in seq_len(nrow(tests))) for (threshold in c(0L,150L)) {
  t <- tests[i,]
  y <- sets[[t$sheet]]
  components <- if (threshold==0L) c(y$groups,list(union=y$shared)) else
                                    c(y$wide,list(union=y$filtered))
  keys <- lapply(components,bed_key)
  for (name in files[startsWith(files,paste0(t$mark,"_"))]) {
    target <- unique(bed_key(lab[[name]]))
    rows <- as.data.frame(lapply(keys,function(x) target %in% x))
    n <- colSums(rows)
    winner <- tail(order(n,names(n),method="radix"),1L)
    id <- paste(t$candidate,threshold,name)
    summaries[[id]] <- data.frame(mark=t$mark,candidate=t$candidate,minsize=threshold,
       lab_file=name,lab_rows=length(target),best_match_set=names(n)[winner],
       matched=n[winner],frac=n[winner]/length(target),ctrl=n["ctrl"],mut=n["mut"],union=n["union"])
    matched[[id]] <- rows
  }
}
origin <- do.call(rbind,summaries)
print(subset(origin,frac>.95)[1:8])
write_precise(origin,file.path(folder,"lab_consensus_origin.tsv"))
saveRDS(list(lab=lab,matched=matched),file.path(folder,"lab_consensus_members.rds"))

# 2. The control H2AK119ub file remained unexplained. Enumerate
# every subset with at least three libraries on each side. Keep
# the match vector in lab BED order before reporting Jaccard.
subsets <- membership <- list()
for (g in c("ctrl","mut")) {
  target_file <- paste0("K119ub_",g,".bed")
  target <- unique(bed_key(lab[[target_file]]))
  samples <- sets$ub$files
  samples <- samples[samples$group==g,]
  stopifnot(nrow(samples)==6L)
  for (k in 6:3) {
    combinations <- combn(seq_len(nrow(samples)),k,simplify=FALSE)
    for (j in combinations) {
      subset_name <- paste(samples$id[j],collapse="+")
      shared <- shared_bases(peaks[samples$window_path[j]],minimum=2L)
      eligible <- shared$end-shared$start>=150L
      reference <- unique(bed_key(shared[eligible,]))
      hit <- target %in% reference
      key <- paste(g,subset_name)
      membership[[key]] <- hit
      subsets[[key]] <- data.frame(condition=g,lab_file=target_file,lab_rows=length(target),
        subset=subset_name,n=k,rebuilt_rows=length(reference),matched=sum(hit),
        jaccard=sum(hit)/length(union(reference,target)))
    }
    cat(g,k,"libraries,",length(combinations),"subsets\n")
  }
}
scores <- do.call(rbind,subsets)
scores <- scores[order(-scores$jaccard),]
print(do.call(rbind,lapply(split(scores,scores$condition),head,3)))
write_precise(scores,file.path(folder,"lab_consensus_subsets.tsv"))
saveRDS(membership,file.path(folder,"lab_subset_members.rds"))

# 3. A separate proposal used developmental control files. The
# first note retained the counts only. Check the width rule and
# both ages without pooling those controls into the genotype test.
target <- unique(bed_key(lab$K119ub_ctrl.bed))
dev <- list()
for (age in c("late","early")) for (width in c(0L,150L,200L)) {
  d <- sets$development$groups[[age]]
  keys <- bed_key(d[d$end-d$start>=width,])
  dev[[paste(age,width)]] <- data.frame(age,width,n=length(keys),
       identical=length(intersect(keys,target)),lab=length(target))
}
development <- do.call(rbind,dev)
print(development)
write_precise(development,file.path(folder,"developmental_control.tsv"))

# 4. Fig. 4M considered the Epi union as background. How many
# exported adult H2AK119ub test intervals would lie outside it?
# The original inline check subtracted one from starts. The next
# calculation honors the numerical BED starts.
download <- subset(download,!is.na(export))
regions <- bed_ranges(lab$K119ub_consensus.bed)
assignments <- contrasts <- list()
for (shift in c(1L,0L)) {
  d <- transform(download,start=pmax(0L,start-shift))
  query <- bed_ranges(d)
  chromosomes <- union(GenomeInfoDb::seqlevels(query),GenomeInfoDb::seqlevels(regions))
  GenomeInfoDb::seqlevels(query) <- chromosomes
  GenomeInfoDb::seqlevels(regions) <- chromosomes
  d$in_epi <- GenomicRanges::countOverlaps(query,regions)>0
  d$subtracted <- shift
  assignments[[as.character(shift)]] <- d
  contrasts[[as.character(shift)]] <- aggregate(
     data.frame(n=rep(1L,nrow(d)),covered=d$in_epi,outside=!d$in_epi),
     d[c("export","subtracted")],sum)
}
coverage <- do.call(rbind,contrasts)
print(coverage)
write_precise(coverage,file.path(folder,"epi_coverage.tsv"))
write_precise(do.call(rbind,assignments),file.path(folder,"epi_intervals.tsv.gz"))
cat("Saved control-source candidates and the background comparison in",folder,"\n")
