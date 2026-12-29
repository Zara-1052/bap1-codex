# 65_histones/03_adult/section_65p3_peak_disagreements.R
# Which files differ from the realignment and in which direction?
# Unit    One sampled laboratory peak paired with the assigned realignment.
# Inputs  65p sampled heights and file assignment, 65n2 eligibility and 65o maxima.
# Outputs 65_histones/03_adult/tables/{mismatch_direction,rederived_auditor_ranges,
#         replicate_summary}.tsv and replicate_peaks.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65p3_peak_disagreements.R

source("shared/precision.R")
out <- "65_histones/03_adult/tables"
assignment <- read.delim(file.path(out,"class_summary.tsv"))
peaks <- read.delim(file.path(out,"sampled_heights.tsv.gz"))
variants <- c("all_dup","all_dedup","lt120_dup","lt120_dedup","all_dup_q30")
focused <- c("H2AK119ub_P56ctrl","H2AK119ub_P51ctrl1","H3K27ac_P60ctrl1","H3K27me3_P60mut2")
data.table::setDTthreads(1L)

# 1. A cross-run bias should move heights consistently in one
# direction. Keep positive, negative and zero discrepancies separate.
key <- function(x) paste(x$mark,x$sid,sep="_")
chosen <- assignment$assigned_run[match(key(peaks),key(assignment))]
paired <- peaks[peaks$run==chosen,]
stopifnot(all(table(key(paired))==500L))
measure <- function(i) {
  a <- assignment[i,]
  d <- paired[key(paired)==key(a),]
  direction <- function(field) {
    delta <- d[[field]]-d$maxsig
    data.frame(mark=a$mark,sid=a$sid,date=a$lab_date,public=a$assigned_public,
        variant=field,n=nrow(d),equal=sum(delta==0),pileup_higher=sum(delta>0),
        pileup_lower=sum(delta<0),median_rel_diff=median(delta/d$maxsig),
        mean_rel_diff=mean(delta/d$maxsig),open_end=sum(d$open_end))
  }
  by_sign <- rbind(direction("all_dup_reg"),direction("all_dup_q30_reg"),direction("all_dedup_reg"))

  # 2. Re-derive every displayed range directly from the chosen
  # per-peak records. The selection used none of these rounded summaries.
  check <- data.frame(mark=a$mark,sid=a$sid,n=nrow(d))
  for (variant in variants) {
    value <- d[[paste0(variant,"_reg")]]
    ok <- value>0
    check[[paste0(variant,"_exact")]] <- sum(d$maxsig==value)
    check[[paste0(variant,"_within10")]] <- sum(abs(value-d$maxsig)<=.1*d$maxsig)
    check[[paste0(variant,"_median")]] <- median(d$maxsig[ok]/value[ok])
  }
  check$mean_rel_diff <- mean((d$all_dup_reg-d$maxsig)/d$maxsig)
  list(direction=by_sign,checked=check)
}
scores <- lapply(seq_len(nrow(assignment)),measure)
direction <- do.call(rbind,lapply(scores,"[[","direction"))
checked <- do.call(rbind,lapply(scores,"[[","checked"))
print(subset(direction,date=="2025-04-01" & variant=="all_dup_reg",
             c(mark,sid,pileup_higher,pileup_lower,mean_rel_diff)))
print(table(april=assignment$lab_date=="2025-04-01",fewer=checked$all_dup_q30_exact<checked$all_dup_exact))
write_precise(direction,file.path(out,"mismatch_direction.tsv"))
write_precise(checked,file.path(out,"rederived_auditor_ranges.tsv"))

# 3. These four examples were chosen after examining the original
# scores. Match sampled and all-site maximum windows by input line
# and verify the chromosome and interval before comparing heights.
compare <- function(name) {
  d <- paired[key(paired)==name,]
  run <- unique(d$run)
  stopifnot(length(run)==1L)
  y <- readRDS(file.path(out,"pileups",paste0(run,".rds")))$maxima
  stopifnot(!anyDuplicated(y$line))
  y <- y[match(d$line,y$line),]
  stopifnot(!anyNA(y$line),all(y$chrom==d$chrom),all(y$rs==d$rs),all(y$re==d$re))
  rows <- d[c("chrom","line","rs","re","maxsig",paste0(variants,"_reg"),"mark","sid","run")]
  exact <- list()
  for (v in variants) {
    alias <- if (v=="all_dup_q30") "q30" else v
    sampled <- d[[paste0(v,"_reg")]]
    point <- y[[v]]
    rows[[paste0("mine_",alias)]] <- point
    exact[[alias]] <- data.frame(mark=d$mark[1],sid=d$sid[1],run,variant=alias,n=nrow(d),
       identical_to_auditor=sum(point==sampled),exact_c5_mine=sum(point==d$maxsig),
       exact_c5_auditor=sum(sampled==d$maxsig))
  }
  list(rows=rows,total=do.call(rbind,exact))
}
replicates <- lapply(focused,compare)
records <- do.call(rbind,lapply(replicates,"[[","rows"))
summary <- do.call(rbind,lapply(replicates,"[[","total"))
print(aggregate(cbind(n,identical_to_auditor)~variant,summary,sum))
write_precise(summary,file.path(out,"replicate_summary.tsv"))
write_precise(records,file.path(out,"replicate_peaks.tsv.gz"))
cat("Saved paired observations and direction diagnostics in",out,"\n")
