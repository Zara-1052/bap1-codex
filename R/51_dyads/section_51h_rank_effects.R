# 51_dyads/section_51h_rank_effects.R
# Do held-out contrasts concentrate in certain baseline intervals?
# Unit: a within-locus quarter contrast or a baseline-matched dyad.
# Inputs: 51g ranks and baseline summaries for the 19 autosomes.
# Outputs: 51_dyads/tables/rank_by_chr.tsv.gz, rank_summary.tsv and
# baseline_summary.tsv. Working directory: research/R
# Rscript 51_dyads/section_51h_rank_effects.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("51_dyads/positions.R")
source("51_dyads/contrasts.R")
tables <- "51_dyads/tables"
folder <- "51_dyads/ranking"
manifest <- read.delim(file.path(tables,"rank_inputs.tsv"))
rank_fields <- c("train","M","H","S","M_F","M_M","H_F","H_M","within_M","within_H")
base_fields <- c("base","M","H","S","M2","H2","MH","S2")
data.table::setDTthreads(2L)

# 1. Each locus yields one held-out difference per training batch
# and ranking mark. Report the frequency of near ties separately.
by_chr <- lapply(seq_len(nrow(manifest)),function(i) {
  file <- file.path(folder,paste0(manifest$chrom[i],".rds"))
  stopifnot(digest::digest(file=file,algo="sha256")==manifest$sha256[i])
  x <- readRDS(file)
  stopifnot(nrow(x)==manifest$n[i])
  x %>% mutate(S=M+H,sites=n,posM=M>1e-8,negM=M< -1e-8,posH=H>1e-8,negH=H< -1e-8,tied=train<1e-8) %>%
    group_by(panel,window,train_batch,sort,chrom) %>%
    summarise(n=n(),across(all_of(c(rank_fields,"sites","posM","negM","posH","negH","tied")),sum),.groups="drop")
})
sums <- bind_rows(by_chr)
write_precise(sums,file.path(tables,"rank_by_chr.tsv.gz"),11)

# 2. Pool sums, then divide by the represented number of loci.
# Keep the two sex-specific evaluations as separate quantities.
rank_groups <- group_split(group_by(sums,panel,window,train_batch,sort))
result <- lapply(rank_groups,function(x) {
  x <- x[match(autosomes,x$chrom),]
  stopifnot(identical(x$chrom,autosomes))
  totals <- colSums(x[c("n","sites","posM","negM","posH","negH","tied")])
  estimate <- omit_sum(as.matrix(x[rank_fields]))/omit_sum(x$n)
  data.frame(x[1,c("panel","window","train_batch","sort")],as.list(totals),interval_row(estimate))
})
scores <- bind_rows(result)
print(filter(scores,panel %in% c("grid","genes","atac_loss","ub_gain"),sort=="M") %>%
        dplyr::select(panel,window,train_batch,n,train,M,H,H_lo,H_hi,within_H,tied))
write_precise(scores,file.path(tables,"rank_summary.tsv"),10)

# 3. The reference used its 13-digit exchange as the starting point
# for baseline summaries. Combine the four related split assignments
# before omitting chromosomes. The reported weight divides the total
# mass by four. The occurrence count includes all four assignments.
bins <- data.table::fread(file.path(tables,"baseline_by_chr.tsv.gz"),data.table=FALSE)
base_groups <- group_split(group_by(bins,panel,window,weighting,low,high))
summarize_bin <- function(x) {
  chromosome <- factor(x$chrom,levels=autosomes)
  pair <- interaction(x$pair1,x$pair2,drop=TRUE)
  y <- as.matrix(x[c("length",base_fields)])
  by_chr <- rowsum(y,chromosome)
  by_pair <- rowsum(y,pair)
  stopifnot(identical(rownames(by_chr),autosomes),nrow(by_pair)==4L)
  n <- omit_sum(by_chr[,"length"])
  stopifnot(all(n>0))
  values <- omit_sum(by_chr[,base_fields])/n
  pair_values <- by_pair[,base_fields]/by_pair[,"length"]
  low <- apply(pair_values,2,min)
  high <- apply(pair_values,2,max)
  names(low) <- paste0(names(low),"_min_pair")
  names(high) <- paste0(names(high),"_max_pair")
  data.frame(x[1,c("panel","window","weighting","low","high")],
       occurrences=sum(x$n),weight=n[1]/4,interval_row(values),as.list(low),as.list(high))
}
baseline <- bind_rows(lapply(base_groups,summarize_bin))
stopifnot(max(abs(baseline$M2+baseline$H2+2*baseline$MH-baseline$S2))<1e-6)
print(filter(baseline,panel=="grid",weighting=="dyad") %>%
      dplyr::select(low,high,occurrences,weight,M,H,MH,MH_lo,MH_hi))
write_precise(baseline,file.path(tables,"baseline_summary.tsv"),10)
cat("Saved",nrow(scores),"rank effects and",nrow(baseline),"baseline groups in",tables,"\n")
