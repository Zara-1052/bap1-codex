# 94_chipseeker/section_94c07_feature_contrasts.R
# How often are promoter peaks lost compared with peaks elsewhere?
# Unit    A feature-by-DiffBind-direction table, preserving the tested background.
# Inputs  94c06 classes and features within each chromosome.
# Outputs 94_chipseeker/tables/{contrasts.tsv.gz,contrast_omissions.tsv.gz,
#         unsupported.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c07_feature_contrasts.R

source("94_chipseeker/population.R")
counts <- readRDS(file.path(table_dir,"chromosome_counts.rds"))
example <- subset(specifications,label=="adult_H2AK119ub" &
         geometry=="lab_summit" & tss==1000 & filter=="primary")
x <- counts[[comparison_id(example)]]$coarse

# 1. The share of losses at promoters and the chance of a loss among
# promoters use the same numerator and different denominators. For the
# odds comparison, every other tested peak remains eligible.
t <- apply(x,1:2,sum)
print(t)
a <- t["down","Promoter"]
print(c(promoter_given_down=a/sum(t["down",]),down_given_promoter=a/sum(t[,"Promoter"])))
# Only the log odds use a 0.5 correction in each of the four cells.
# The workbook-only statistical check uses the observed counts directly.
odds <- function(t,category,direction) {
  positive <- rownames(t)==direction
  feature <- colnames(t)==category
  a <- sum(t[positive,feature])+.5
  b <- sum(t[!positive,feature])+.5
  c <- sum(t[positive,!feature])+.5
  d <- sum(t[!positive,!feature])+.5
  log(a/b)-log(c/d)
}
print(odds(t,"Promoter","down"))

# 2. A difference is estimated on the fraction scale. For each
# deletion, recalculate both proportions on the remaining chromosomes.
# A zero denominator, including a missing direction, has no estimate.
ratio <- function(k,n) if (n>0) as.numeric(k/n) else NA_real_
statistics <- function(t,category) {
  y <- t[,category]
  up <- ratio(y["up"],sum(t["up",]))
  down <- ratio(y["down"],sum(t["down",]))
  other <- ratio(y["invariant"],sum(t["invariant",]))
  overall <- ratio(sum(y),sum(t))
  c(share_up=up,share_down=down,share_inv=other,share_all=overall,
    down_minus_up=down-up,down_minus_inv=down-other,up_minus_inv=up-other,
    down_minus_all=down-overall,up_minus_all=up-overall,
    p_down_given_cat=ratio(y["down"],sum(y)),p_up_given_cat=ratio(y["up"],sum(y)),
    logOR_down_in_cat=odds(t,category,"down"),logOR_up_in_cat=odds(t,category,"up"))
}
compare <- function(x,category) {
  t <- apply(x,1:2,sum)
  original <- statistics(t,category)
  chromosomes <- dimnames(x)$chr
  omitted <- vapply(chromosomes,function(ch) statistics(t-x[,,ch],category),original)
  # Unname each estimate before attaching the shared interval labels.
  intervals <- vapply(seq_along(original),function(j)
      chrom_interval(unname(original[j]),omitted[j,]),numeric(3))
  names_all <- unlist(lapply(names(original),function(field) paste0(field,c("","_lo","_hi"))))
  measures <- as.data.frame(as.list(setNames(as.numeric(intervals),names_all)))
  totals <- rowSums(t)
  rows <- data.frame(n_up=totals["up"],n_down=totals["down"],n_inv=totals["invariant"],
    k_up=t["up",category],k_down=t["down",category],k_inv=t["invariant",category],row.names=NULL)
  list(summary=cbind(rows,measures),omitted=data.frame(statistic=names(original),omitted,
                                                    row.names=NULL,check.names=FALSE))
}
loss <- compare(x,"Promoter")
print(loss$summary)
print(head(loss$omitted[,1:5]))

# 3. Apply the same arithmetic to all four broad and nine detailed
# categories. The older P12 H2AK119ub report contains no loss calls.
effects <- draws <- list()
for (k in seq_len(nrow(specifications))) {
  meta <- specifications[k,]
  id <- comparison_id(meta)
  for (bins in c("coarse","fine")) {
    y <- counts[[id]][[bins]]
    for (category in colnames(y[,,1L])) {
      tag <- paste(id,bins,category)
      comparison <- compare(y,category)
      effects[[tag]] <- data.frame(meta[comparison_fields],category,bins,comparison$summary,row.names=NULL)
      draws[[tag]] <- data.frame(meta[comparison_fields],bins,category,comparison$omitted,row.names=NULL)
    }
  }
}
results <- data.table::rbindlist(effects)
all_deletions <- data.table::rbindlist(draws,use.names=TRUE,fill=TRUE)
missing <- results[!is.finite(share_down) | !is.finite(share_up) | !is.finite(p_down_given_cat)]
print(missing[,.N,by=.(gen,label,n_up,n_down)])
write_precise(results,file.path(table_dir,"contrasts.tsv.gz"))
write_precise(all_deletions,file.path(table_dir,"contrast_omissions.tsv.gz"))
write_precise(missing,file.path(table_dir,"unsupported.tsv"))
cat("Saved",nrow(results),"comparisons and all",nrow(all_deletions),"deletion series in",table_dir,"\n")
