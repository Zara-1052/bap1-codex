# 53_sequence/section_53l_lambda.R
# How much sequence dependence does a positive 5mCG control show?
# Unit: a lambda CpG or strand in one adult evoC library.
# Inputs: 01a library metadata, control genome, raw CG BEDs and 53d preferences.
# Outputs: 53_sequence/tables/lambda*.tsv*, lambda_counts.rds
# Working directory: research/R
# Rscript 53_sequence/section_53l_lambda.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/within_window.R")
tables <- "53_sequence/tables"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
base <- file.path(repos,"mariner_hi-c/biomodal")
ref <- file.path(base,"emseq/EM-seq/assets/methylation_controls.fa")
upstream <- file.path(base,"upstream/duet-1.5.0_evoC_Bap1_run_6bp")
reports <- Sys.glob(file.path(upstream,"reports/*Summary.csv"))
directory <- file.path(upstream,"controls/modc_quantification")
libraries <- read.delim("01_measurements/tables/evoc_samples.tsv")[9:16, ]
scores <- read_preferences()
fields <- c("M","H","total","untyped","depth")
data.table::setDTthreads(1L)
stopifnot(length(reports)==1L,all(libraries$stage=="adult"))

# 1. Inspect every CG and verify both strand positions before interpreting
# a read count. One unique BED file per sample and channel is required.
lambda <- Biostrings::readDNAStringSet(ref)[["phage_lambda"]]
pos <- BiocGenerics::start(Biostrings::matchPattern("CG",lambda))-1L
pair <- as.vector(rbind(pos,pos+1L))
code <- word_code(charToRaw(as.character(lambda)),pos)
stopifnot(length(lambda)==48502L,length(pos)==3114L)
sources <- c(ref,reports)
counts <- array(0,c(length(pos),2,8,5),dimnames=list(NULL,c("plus","minus"),libraries$sample_id,fields))
qc <- list()
for (j in 1:8) {
  meta <- libraries[j, ]
  sample_id <- meta$sample_id
  measured <- list()
  for (mark in c("mc","hmc","modc")) {
    path <- Sys.glob(file.path(directory,paste0(sample_id,".*CG.",mark,"_bismark.bed.gz")))
    if (length(path)!=1) stop(sample_id," has ",length(path)," ",mark," files")
    sources <- c(sources,path)
    bed <- data.table::fread(path,header=FALSE,data.table=FALSE)
    rows <- filter(bed,V1=="Enterobacteriophage_lambda_NCBI_1993-04-28.genome")
    stopifnot(nrow(rows)==length(pair),all(rows$V2==pair),all(rows$V3==pair+1L))
    calls <- rows$V5+rows$V6
    if (mark=="mc") n <- calls else stopifnot(all(n==calls))
    measured[[mark]] <- rows$V5
  }
  m <- measured$mc
  h <- measured$hmc
  total <- measured$modc
  untyped <- total-m-h
  stopifnot(min(n)>0,min(untyped)>=0,all(total<=n))
  raw <- cbind(m,h,total,untyped,n)
  counts[,1,j, ] <- raw[seq(1,length(pair),2), ]
  counts[,2,j, ] <- raw[seq(2,length(pair),2), ]

  # 2. These empirical denominators reproduce the displayed vendor
  # summaries. Two positions near the terminus drop from the sensitivity
  # checks. All positions contribute to the 5hmC specificity check.
  keep <- !pair %in% c(4L,7L)
  stopifnot(sum(!keep)==2L)
  qc[[j]] <- data.frame(sample_id,raw_calls=sum(n),at4_and_7=sum(n[!keep]),mod_at4_and_7=sum(total[!keep]),
           raw_M=sum(m)/sum(n),raw_H=sum(h)/sum(n),raw_total=sum(total)/sum(n),
           m_check=sum(m[keep])/sum((n-untyped)[keep]),h_specificity=1-sum(h)/sum(n-untyped),
           total_check=sum(total[keep])/sum(n[keep]),m_report=meta$dqs_lambda_mc_sensitivity,
           h_report=meta$dqs_lambda_hmc_specificity,total_report=meta$dqs_lambda_modc_sensitivity)
}
metrics <- bind_rows(qc)
print(metrics)
stopifnot(max(abs(as.matrix(metrics[8:10])-as.matrix(metrics[11:13])))<=5.01e-7)
write_precise(metrics,file.path(tables,"lambda_metrics.tsv"))
inventory <- data.frame(path_under_repos=substring(sources,nchar(repos)+2),
              sha256=unname(vapply(sources,function(p) digest::digest(file=p,algo="sha256"),"")))
write_precise(inventory,file.path(tables,"lambda_sources.tsv"))

# 3. Exclude 12 bases at both edges for the within-window regression.
# For dyads combine raw depth before dividing. On a single strand use
# only that orientation's score and that strand's calls.
keep <- pos>=12L & pos+1L<length(lambda)-12L
stopifnot(all(code[keep]>=0))
start <- pos[keep]%/%500L*500L
saveRDS(list(counts=counts,pos=pos,code=code,keep=keep),file.path(tables,"lambda_counts.rds"))
data <- list()
for (strand in c("dyad","plus","minus")) {
  method <- switch(strand,dyad="primary",plus="forward",minus="reverse")
  signal <- switch(strand,dyad=counts[keep,1, , ]+counts[keep,2, , ],
                   plus=counts[keep,1, , ],minus=counts[keep,2, , ])
  for (k in 1:4) signal[, ,k] <- signal[, ,k]*(100/signal[, ,5])
  stopifnot(max(abs(signal[, ,1]+signal[, ,2]+signal[, ,4]-signal[, ,3]))<1e-9)
  x <- scores$profiles[method,code[keep]+1L, ]
  y <- matrix(aperm(signal,c(1,3,2)),nrow=nrow(x))
  if (strand=="dyad") {
    direct <- check_intercepts(x[1:225, ],y[1:225,1:5],start[1:225])
    print(direct)
    write_precise(direct,file.path(tables,"lambda_intercepts.tsv"))
  }
  coef <- fit_moments(within_moments(x,y,start))
  labels <- do.call(rbind,strsplit(rownames(coef)," ",fixed=TRUE))
  for (j in 1:8) {
    id <- (j-1L)*5+1:5
    data[[length(data)+1L]] <- data.frame(model=rep(labels[,1],each=5),feature=rep(labels[,2],each=5),
        n=sum(keep),strand,sample_id=libraries$sample_id[j],offset=7L+j,batch=libraries$batch[j],
        condition=libraries$condition[j],sex=libraries$sex[j],response=fields,value=as.vector(t(coef[,id])))
  }
}
by_pool <- bind_rows(data)
write_precise(by_pool,file.path(tables,"lambda_by_pool.tsv.gz"))

# 4. Pair the mutant with the same sex and batch. The interval here
# uses n=4 paired library differences, with three degrees of freedom.
summarize_pairs <- function(x) {
  x <- x[order(x$offset), ]
  stopifnot(all(x$offset==8:15),all(x$sex[1:4]==x$sex[5:8]),all(x$batch[1:4]==x$batch[5:8]))
  difference <- x$value[5:8]-x$value[1:4]
  width <- qt(.975,3)*sd(difference)/2
  data.frame(control=mean(x$value[1:4]),mutant=mean(x$value[5:8]),all8=mean(x$value),delta=mean(difference),
             lo=mean(difference)-width,hi=mean(difference)+width,min_pair=min(difference),
             max_pair=max(difference),n_dyad=x$n[1])
}
summary <- by_pool %>% group_by(strand,model,feature,response) %>% group_modify(~summarize_pairs(.x)) %>% ungroup()
print(filter(summary,strand=="dyad",model %in% c("level","common"),response %in% c("H","total")))
write_precise(summary,file.path(tables,"lambda.tsv"))
cat("Saved",nrow(summary),"lambda estimates in",tables,"\n")
