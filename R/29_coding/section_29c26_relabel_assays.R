# 29_coding/section_29c26_relabel_assays.R
# Could the within-gene association result from the assignment of genotype labels?
# Unit    a sex- and date-preserving genotype assignment with new H3K36me2 nominations or a relabelled me3 readout
# Inputs  29c15 measured block profiles, 29c17 weights and verified metadata
# Outputs 29_coding/tables/within_labels_k36.tsv, within_labels_me3.tsv, rankings and earlier failures
# From research/R in mariner_env run
# Rscript 29_coding/section_29c26_relabel_assays.R

library(data.table)
setDTthreads(1L)
source("29_coding/weighted_orientation.R")
source("29_coding/balanced_labels.R")
out <- study_tables
data <- load_blocks("map30")
d <- copy(data$blocks)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
original <- block_assignments(d,orientation_weights())

# 29c26.1  Preserve the two failed eligibility attempts ----
# An expressed gene with one internal block cannot nominate two
# distinct positions. After this filter is fixed, the design must
# still know which blocks are at the transcript ends.
counts <- d[expressed & internal,.(n=.N),by=id]
failed <- counts[n<2L]
print(counts[,.(genes=.N),by=.(has_pair=n>=2L)])
fwrite(failed,file.path(out,"single_internal_block.tsv"),sep="\t")
original_fields <- names(fread(file.path(out,"me1_blocks_positions.tsv.gz"),nrows=0))
missing_flags <- setdiff(c("first","last"),original_fields)
first_change <- data$logs$k36[,7:12]-data$logs$k36[,1:6]
first_score <- rowMeans(first_change[,c(1,5)])
attempt <- d[expressed & internal,.(high=max(first_score[.I]),low=min(first_score[.I])),by=id]
stopifnot(setequal(attempt[high==low,id],failed$id),length(missing_flags)==2L)
cat(nrow(attempt),"candidate genes before the paired-block check,",nrow(failed),"without two distinct positions\n")
cat("Earlier nominal input omitted",paste(missing_flags,collapse=", "),"\n")
d[,first:=ordinal==1L]
d[,last:=ordinal==n_full]

# 29c26.2  Hold the K36 sites fixed and permute the readout libraries ----
# Keep each collection-by-sex group balanced. Evaluate the pair of
# selection arms identically on both the ratio and mean-log scales.
measures <- contrasts_by_age(data,original)
outcome_labels <- list()
for (field in names(measures)) {
  age <- sub("_.*$","",field)
  measure <- sub("^[^_]+_","",field)
  choices <- alternative_labels(data$samples[[age]],c("collection","sex"))
  change <- as.vector(choices$coefficients%*%measures[[field]])
  labels <- choices$labels
  stopifnot(nrow(labels)==24L,abs(change[labels$original]-group_change(matrix(measures[[field]],nrow=1L)))<1e-8)
  labels[,c("stage","measure","effect"):=list(age,measure,change)]
  outcome_labels[[field]] <- labels
}
me3 <- rbindlist(outcome_labels)
write_precise(me3,file.path(out,"within_labels_me3.tsv"))

# 29c26.3  Select anew under each H3K36me2 labelling ----
# The pooled starting level cannot change when labels move. In each
# assignment choose the two block extremes again and refit orientation
# weights. The original and reversed assignments must have opposite signs.
assignments <- alternative_labels(data$samples$k36,c("sex","birth_YYMMDD"))
logs <- data$logs$k36
steady <- rowMeans(logs)
print(assignments$labels[original==TRUE])
one_assignment <- function(i) {
  score <- as.vector(logs%*%assignments$coefficients[i,])
  match <- choose_internal(d,score,steady)
  if (assignments$labels$original[i]) stopifnot(max(abs(score-d$k36_effect))<1e-8)
  y <- contrasts_by_age(data,match$weights)
  effects <- as.data.table(lapply(y,function(v) group_change(matrix(v,nrow=1L))))
  effects[,interaction_ratio:=adult_ratio-early_ratio]
  effects[,interaction_meanlog:=adult_meanlog-early_meanlog]
  cbind(match$info,effects,assignments$labels[i])
}
all <- parallel::mclapply(seq_len(nrow(assignments$labels)),one_assignment,mc.cores=workers)
bad <- which(!vapply(all,is.data.frame,TRUE))
if (length(bad)) stop("Failed assignment ",bad[1L]," ",all[[bad[1L]]])
k36 <- rbindlist(all)
fields <- grep("_(ratio|meanlog)$",names(k36),value=TRUE)
for (field in fields) stopifnot(max(abs(k36[[field]]+rev(k36[[field]])))<2e-8)
summary <- rbindlist(lapply(fields,function(k) label_extremes("K36",k,k36$original,k36[[k]])))
other <- rbindlist(lapply(names(outcome_labels),function(k)
    label_extremes("K27me3",k,outcome_labels[[k]]$original,outcome_labels[[k]]$effect)))
ranks <- rbind(summary,other)
print(ranks)
write_precise(k36,file.path(out,"within_labels_k36.tsv"))
write_precise(ranks,file.path(out,"within_labels_ranks.tsv"))
cat("Saved",nrow(k36),"mark assignments and",nrow(me3),"readout assignments in",out,"\n")
